"""Orbit propagation: gravity, J2 and drag, one fragment at a time."""

from dataclasses import dataclass

import numpy as np
from numba import njit, prange
from scipy.integrate import DOP853

from . import atmosphere
from .scenario import (
    DAY,
    DRAG_COEFFICIENT,
    EARTH_RADIUS,
    EARTH_ROTATION,
    J2,
    MU,
    PERIOD,
    REENTRY_RADIUS,
)

# Coefficients of the 8th-order Dormand-Prince method. SciPy's own solver is too slow
# for thousands of fragments over 180 days, so the step is written out for numba.
STAGES = 12
A = np.ascontiguousarray(DOP853.A)
B = np.ascontiguousarray(DOP853.B)
C = np.ascontiguousarray(DOP853.C)

LOW_ALTITUDE = EARTH_RADIUS + 200e3
LOW_ALTITUDE_STEP = 10.0  # s
SHORTEST_STEP = 1.0  # s
SURFACE_GRAVITY = MU / EARTH_RADIUS**2
TABLE_OFFSET = atmosphere.TABLE_OFFSET


@njit(cache=True)
def air_density(t, altitude_km, altitudes, log_density):
    """Log-linear interpolation in altitude and time."""
    day = min(max((t + TABLE_OFFSET) / DAY, 0.0), len(log_density) - 1.000001)
    d = int(day)
    k = min(max(np.searchsorted(altitudes, altitude_km) - 1, 0), len(altitudes) - 2)
    u = (altitude_km - altitudes[k]) / (altitudes[k + 1] - altitudes[k])
    today = log_density[d, k] * (1 - u) + log_density[d, k + 1] * u
    tomorrow = log_density[d + 1, k] * (1 - u) + log_density[d + 1, k + 1] * u
    f = day - d
    return np.exp(today * (1 - f) + tomorrow * f)


@njit(cache=True)
def derivative(t, y, area_to_mass, altitudes, log_density):
    px, py, pz, vx, vy, vz = y
    r2 = px * px + py * py + pz * pz
    r = np.sqrt(r2)
    central = -MU / (r2 * r)
    oblate = 1.5 * J2 * MU * EARTH_RADIUS**2 / (r2 * r2 * r)
    s = 5 * pz * pz / r2

    # The atmosphere turns with the Earth.
    wx, wy, wz = vx + EARTH_ROTATION * py, vy - EARTH_ROTATION * px, vz
    airspeed = np.sqrt(wx * wx + wy * wy + wz * wz)
    rho = air_density(t, (r - EARTH_RADIUS) / 1000, altitudes, log_density)
    drag = -0.5 * DRAG_COEFFICIENT * area_to_mass * rho * airspeed

    return np.array(
        [
            vx,
            vy,
            vz,
            central * px + oblate * px * (s - 1) + drag * wx,
            central * py + oblate * py * (s - 1) + drag * wy,
            central * pz + oblate * pz * (s - 3) + drag * wz,
        ]
    )


@njit(cache=True)
def step(t, y, dt, area_to_mass, altitudes, log_density):
    k = np.empty((STAGES, 6))
    k[0] = derivative(t, y, area_to_mass, altitudes, log_density)
    for s in range(1, STAGES):
        inner = y.copy()
        for j in range(s):
            for v in range(6):
                inner[v] += dt * A[s, j] * k[j, v]
        k[s] = derivative(t + C[s] * dt, inner, area_to_mass, altitudes, log_density)
    out = y.copy()
    for j in range(STAGES):
        for v in range(6):
            out[v] += dt * B[j] * k[j, v]
    return out


@njit(cache=True)
def step_size(y, longest):
    """Shorten the step near the atmosphere, and never step past the reentry altitude.

    A fragment diving steeply can cross the whole atmosphere in a few seconds. The time to
    fall to 100 km is estimated with full gravity and no centrifugal support, so it is
    always an underestimate.
    """
    r = np.sqrt(y[0] * y[0] + y[1] * y[1] + y[2] * y[2])
    climb = (y[0] * y[3] + y[1] * y[4] + y[2] * y[5]) / r
    if r < LOW_ALTITUDE:
        longest = min(longest, LOW_ALTITUDE_STEP)
    height = max(r - REENTRY_RADIUS, 0.0)
    fall = (climb + np.sqrt(climb * climb + 2 * SURFACE_GRAVITY * height)) / SURFACE_GRAVITY
    return min(longest, max(fall, SHORTEST_STEP))


@njit(cache=True, parallel=True)
def advance(state, alive, reentry_time, t0, t1, area_to_mass, altitudes, log_density, max_step):
    """Move every living fragment from t0 to t1, in place."""
    for n in prange(len(state)):
        if not alive[n]:
            continue
        t = t0
        y = state[n].copy()
        while t < t1 - 1e-6:
            dt = min(step_size(y, max_step), t1 - t)
            new = step(t, y, dt, area_to_mass[n], altitudes, log_density)
            if np.sqrt(np.sum(new[:3] ** 2)) <= REENTRY_RADIUS:
                # Bisect for the crossing, so it does not depend on the step size.
                low, high = 0.0, dt
                for _ in range(18):
                    mid = (low + high) / 2
                    trial = step(t, y, mid, area_to_mass[n], altitudes, log_density)
                    if np.sqrt(np.sum(trial[:3] ** 2)) > REENTRY_RADIUS:
                        low = mid
                    else:
                        high = mid
                reentry_time[n] = t + high
                y = step(t, y, high, area_to_mass[n], altitudes, log_density)
                alive[n] = False
                break
            y = new
            t += dt
        state[n] = y


@dataclass
class Tracks:
    state: np.ndarray  # final states, or the state at reentry
    reentry_time: np.ndarray  # seconds after the breakup, inf if still up
    in_orbit: np.ndarray  # number of bound fragments at the end of each day, from day 0

    @property
    def reentered(self):
        return int(np.isfinite(self.reentry_time).sum())

    @property
    def escaped(self):
        return len(self.state) - self.reentered - int(self.in_orbit[-1])

    @property
    def first_orbit_share(self):
        """Reentries within one orbital period of the intact station."""
        return float(np.mean(self.reentry_time <= PERIOD))


def track(cloud, days=180, coarse=False, drag=1.0):
    """Follow a cloud and count what is left every day.

    `coarse` uses 300 s steps after the first day, which is about three times faster.
    """
    if not (np.isfinite(drag) and drag >= 0):
        raise ValueError("drag must be a finite number, zero or larger")
    altitudes, log_density = atmosphere.load()
    state = cloud.state.copy()
    alive = np.ones(len(state), dtype=np.bool_)
    reentry_time = np.full(len(state), np.inf)
    counts = [_count_bound(state, alive)]
    for day in range(days):
        max_step = 300.0 if coarse and day > 0 else 60.0
        advance(
            state,
            alive,
            reentry_time,
            day * DAY,
            (day + 1) * DAY,
            cloud.area_to_mass * drag,
            altitudes,
            log_density,
            max_step,
        )
        if not np.isfinite(state).all():
            raise FloatingPointError(f"a trajectory diverged on day {day + 1}")
        counts.append(_count_bound(state, alive))
    return Tracks(state, reentry_time, np.array(counts))


def _count_bound(state, alive):
    """Fragments above escape speed are neither in orbit nor reentered."""
    escape = np.sqrt(2 * MU / np.linalg.norm(state[:, :3], axis=1))
    return int(np.sum(alive & (np.linalg.norm(state[:, 3:], axis=1) < escape)))
