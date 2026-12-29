import numpy as np
import pytest
from scipy.integrate import solve_ivp

from breakup import atmosphere
from breakup.fragments import CASES, EVERY_PIECE, SMALL_DEBRIS, draw
from breakup.propagate import advance, track
from breakup.scenario import (
    DAY,
    DRAG_COEFFICIENT,
    EARTH_RADIUS,
    EARTH_ROTATION,
    J2,
    MU,
    PERIOD,
    REENTRY_RADIUS,
    orbit_axes,
    station_state,
)

ALTITUDES, LOG_DENSITY = atmosphere.load()


@pytest.fixture(scope="module")
def cloud():
    return draw(np.random.default_rng(31))


def fly(state, area_to_mass, seconds, max_step=60.0):
    state = np.array([state], dtype=float)
    alive, reentry = np.ones(1, dtype=np.bool_), np.full(1, np.inf)
    ratio = np.array([area_to_mass], dtype=float)
    advance(state, alive, reentry, 0.0, seconds, ratio, ALTITUDES, LOG_DENSITY, max_step)
    return state[0], reentry[0]


def parent(kick=0.0):
    state = station_state()
    state[3:] += kick * orbit_axes()[:, 1]
    return state


def independent_derivative(t, y, area_to_mass):
    """The same physics in vector form, sharing no code with propagate.py."""
    r, v = y[:3], y[3:]
    distance = np.linalg.norm(r)
    s = 5 * (r[2] / distance) ** 2
    gravity = -MU * r / distance**3
    gravity += 1.5 * J2 * MU * EARTH_RADIUS**2 / distance**5 * r * np.array([s - 1, s - 1, s - 3])
    day = (t + atmosphere.TABLE_OFFSET) / DAY
    altitude = (distance - EARTH_RADIUS) / 1000
    today, tomorrow = (np.interp(altitude, ALTITUDES, LOG_DENSITY[int(day) + i]) for i in (0, 1))
    rho = np.exp(today + (tomorrow - today) * (day % 1))
    wind = v - np.cross([0, 0, EARTH_ROTATION], r)
    drag = -0.5 * DRAG_COEFFICIENT * area_to_mass * rho * np.linalg.norm(wind) * wind
    return np.r_[v, gravity + drag]


@pytest.mark.parametrize("area_to_mass", [0.01, 0.1, 0.5])
def test_agrees_with_scipy_over_six_hours(area_to_mass):
    ours, _ = fly(parent(), area_to_mass, 6 * 3600)
    reference = solve_ivp(
        independent_derivative,
        (0, 6 * 3600),
        parent(),
        method="DOP853",
        args=(area_to_mass,),
        rtol=2e-12,
        atol=1e-7,
        max_step=60,
    )
    assert np.linalg.norm(ours[:3] - reference.y[:3, -1]) < 5  # m


def test_energy_is_conserved_without_drag():
    def energy(y):
        r = np.linalg.norm(y[:3])
        oblate = J2 * MU * EARTH_RADIUS**2 / r**3 * (3 * (y[2] / r) ** 2 - 1) / 2
        return y[3:] @ y[3:] / 2 - MU / r + oblate

    end, _ = fly(parent(), 0.0, 30 * DAY)
    assert energy(end) == pytest.approx(energy(parent()), rel=1e-9)


def test_forward_kick_makes_a_fragment_fall_behind():
    """A higher orbit takes longer, so speeding up means arriving late."""
    axes = orbit_axes()

    def angle(y):
        return np.arctan2(y[:3] @ axes[:, 1], y[:3] @ axes[:, 0])

    station, _ = fly(parent(), 0.0, 4 * PERIOD)
    kicked, _ = fly(parent(100.0), 0.0, 4 * PERIOD)
    lag = np.rad2deg((angle(kicked) - angle(station) + np.pi) % (2 * np.pi) - np.pi)
    assert lag == pytest.approx(-58.7, abs=2)


def test_backward_kick_reenters_on_the_first_orbit():
    end, time = fly(parent(-100.0), 0.0, PERIOD)
    assert time < PERIOD
    assert np.linalg.norm(end[:3]) == pytest.approx(REENTRY_RADIUS, abs=1)


def test_light_fragments_fall_first():
    _, light = fly(parent(), 0.5, 180 * DAY)
    _, heavy = fly(parent(), 0.05, 180 * DAY)
    assert light < heavy


@pytest.mark.parametrize("max_step", [300.0, 60.0, 5.0])
@pytest.mark.parametrize(
    ("index", "expected"),
    [(3656, 29.79), (370, 3734.33), (1358, 17348.49)],
)
def test_steep_dives_are_caught(cloud, index, expected, max_step):
    """With fixed steps, the first of these passes through the atmosphere without being noticed."""
    end, time = fly(cloud.state[index], cloud.area_to_mass[index], DAY, max_step)
    assert time == pytest.approx(expected, abs=1)
    assert np.linalg.norm(end[:3]) == pytest.approx(REENTRY_RADIUS, abs=1)
    assert end[:3] @ end[3:] < 0


def test_first_day_does_not_depend_on_the_step(cloud):
    results = []
    for max_step in (60.0, 5.0):
        state, n = cloud.state.copy(), len(cloud.state)
        alive, reentry = np.ones(n, dtype=np.bool_), np.full(n, np.inf)
        ratio = cloud.area_to_mass
        advance(state, alive, reentry, 0.0, DAY, ratio, ALTITUDES, LOG_DENSITY, max_step)
        assert np.isfinite(state).all()
        results.append(alive)
    np.testing.assert_array_equal(*results)


@pytest.mark.parametrize("drag", [np.nan, np.inf, -1.0])
def test_impossible_drag_is_rejected(cloud, drag):
    with pytest.raises(ValueError):
        track(cloud, days=1, drag=drag)


def test_step_size_does_not_change_the_reentry_time():
    _, coarse = fly(parent(), 0.2, 180 * DAY, max_step=60.0)
    _, fine = fly(parent(), 0.2, 180 * DAY, max_step=30.0)
    assert coarse == pytest.approx(fine, abs=5)


def test_density_table_matches_the_atmosphere_model():
    pytest.importorskip("pymsis")
    np.testing.assert_allclose(atmosphere.daily_profile(100), LOG_DENSITY[100], rtol=1e-6)


@pytest.mark.slow
@pytest.mark.parametrize("coarse", [False, True])
@pytest.mark.parametrize("case", CASES)
def test_published_result(case, coarse):
    tracks = track(draw(np.random.default_rng(31), case=case), coarse=coarse)
    expected = {EVERY_PIECE: (842, 7732, 3), SMALL_DEBRIS: (1231, 7343, 3)}[case]
    assert (tracks.in_orbit[-1], tracks.reentered, tracks.escaped) == expected
