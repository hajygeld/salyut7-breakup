import numpy as np
import pytest

from breakup import sbm
from breakup.fragments import CASES, FRAGMENTS, SMALL_DEBRIS, draw
from breakup.scenario import (
    CLOSING_SPEED,
    IMPACT_DIRECTION,
    IMPACT_ENERGY,
    IMPACTOR_MASS,
    MU,
    TOTAL_MASS,
    station_state,
)

BROUGHT_IN = IMPACTOR_MASS * CLOSING_SPEED * IMPACT_DIRECTION


@pytest.fixture(scope="module", params=CASES)
def cloud(request):
    return draw(np.random.default_rng(31), case=request.param)


@pytest.fixture(scope="module")
def small_debris():
    return draw(np.random.default_rng(31), case=SMALL_DEBRIS)


def test_fragment_count():
    assert FRAGMENTS == 8577


def test_sampled_sizes_follow_the_power_law():
    size = sbm.sample_sizes(np.random.default_rng(0), 200_000, 0.1, 16.0)
    for limit in (0.2, 0.5, 1.0):
        expected = (limit**-1.71 - 16**-1.71) / (0.1**-1.71 - 16**-1.71)
        assert np.mean(size > limit) == pytest.approx(expected, rel=0.03)


def test_mass_and_momentum_are_conserved(cloud):
    assert cloud.total_mass == pytest.approx(TOTAL_MASS, rel=1e-12)
    np.testing.assert_allclose(cloud.momentum, BROUGHT_IN, atol=1e-6)


def test_small_debris_can_take_all_of_the_momentum(small_debris):
    """Recalculated from the final velocities instead of the stored totals."""
    push = small_debris.state[:, 3:] - station_state()[3:]
    np.testing.assert_allclose(small_debris.mass @ push, 0, atol=1e-6)
    np.testing.assert_allclose(small_debris.tracked_momentum, 0, atol=1e-6)


def test_the_cases_differ_only_in_a_common_push(small_debris):
    every_piece = draw(np.random.default_rng(31))
    np.testing.assert_array_equal(every_piece.mass, small_debris.mass)
    difference = every_piece.state[:, 3:] - small_debris.state[:, 3:]
    np.testing.assert_allclose(difference, difference[:1].repeat(FRAGMENTS, axis=0), atol=1e-9)


def test_unknown_case_is_rejected():
    with pytest.raises(ValueError):
        draw(np.random.default_rng(0), case="nothing")


def test_station_starts_on_its_tracked_orbit():
    """The elements for June 6th, 1985 give 357 x 359 km. The two differ slightly under J2."""
    state = station_state()
    r, v = np.linalg.norm(state[:3]), state[3:]
    assert r == pytest.approx(6735.785e3, abs=1)
    assert state[:3] @ v / r == pytest.approx(-6.13)
    assert v @ v == pytest.approx(7696.48**2 + 6.13**2)
    assert 1 / (2 / r - v @ v / MU) == pytest.approx(6742.4e3, abs=1e3)


def test_ejecta_carry_less_energy_than_the_impact(cloud):
    assert 0 < cloud.ejecta_energy < IMPACT_ENERGY


def test_corrections_are_small(cloud):
    assert abs(cloud.mass_factor - 1) <= 0.02
    assert np.linalg.norm(cloud.shift) < 2


def test_same_seed_gives_the_same_cloud(small_debris):
    again = draw(np.random.default_rng(31), case=SMALL_DEBRIS)
    np.testing.assert_array_equal(again.state, small_debris.state)
