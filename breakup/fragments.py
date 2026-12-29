"""Draw a debris cloud that conserves mass and momentum.

This is a modified breakup model. NASA's uses the size law for fragments up to about 1 m
and accounts for the rest of the mass with a few large remnants. Here the size law runs up
to the length of the station, and the masses are scaled to add up exactly.
"""

from dataclasses import dataclass

import numpy as np

from . import sbm
from .scenario import (
    IMPACT_DIRECTION,
    IMPACT_ENERGY,
    IMPACT_KICK,
    STATION_MASS,
    TOTAL_MASS,
    orbit_axes,
    station_state,
)

SMALLEST_TRACKED = 0.1  # m
LARGEST = 16.0  # m, the length of the station
FRAGMENTS = round(sbm.count_larger_than(SMALLEST_TRACKED, TOTAL_MASS))

# Debris from 1 mm to 10 cm is not tracked, but it carries mass and momentum. It is
# represented by a weighted sample. About a third of it is thrown forward.
SMALL_SAMPLE = 200_000
FORWARD_SHARE = 0.35

MASS_TOLERANCE = 0.02  # how far the mass scaling factor may be from 1
MOMENTUM_TOLERANCE = 2.0  # m/s, as a shift of the whole cloud

# Part of the impact energy goes into moving the wreck as a whole.
AVAILABLE_ENERGY = IMPACT_ENERGY * STATION_MASS / TOTAL_MASS
DIRECTION_ATTEMPTS = 4000

# Which pieces take the momentum of the interceptor. It is not known how a real breakup
# shares it, so both cases are calculated.
EVERY_PIECE = "every piece"  # all pieces are pushed by the same velocity
SMALL_DEBRIS = "small debris"  # the untracked debris takes all of it
CASES = (EVERY_PIECE, SMALL_DEBRIS)


@dataclass
class Cloud:
    size: np.ndarray
    area_to_mass: np.ndarray
    mass: np.ndarray
    state: np.ndarray  # inertial position and velocity, one row per fragment
    mass_factor: float  # applied to every mass so that the total is exact
    shift: np.ndarray  # m/s, applied to every fragment so that the ejecta balance
    ejecta_energy: float  # J, relative to the center of mass, including the untracked debris
    total_mass: float
    momentum: np.ndarray  # relative to the station, as (radial, along-track, cross-track)
    tracked_momentum: np.ndarray  # the part carried by the tracked fragments


def draw(rng, balanced=True, case=EVERY_PIECE):
    """One random cloud.

    Independent draws never conserve mass or momentum on their own, and the misfit is
    set by a handful of heavy pieces. Correcting it afterwards pushes every fragment by
    the same few m/s, which changes how long the light ones stay up. A balanced draw is
    only accepted if it needs little correction. `balanced=False` skips that test.
    """
    if case not in CASES:
        raise ValueError(f"case must be one of {CASES}")
    while True:
        cloud = _attempt(rng, balanced, case)
        if cloud is not None and cloud.ejecta_energy < AVAILABLE_ENERGY:
            return cloud


def _attempt(rng, balanced, case):
    size = sbm.sample_sizes(rng, FRAGMENTS, SMALLEST_TRACKED, LARGEST)
    area_to_mass = sbm.sample_area_to_mass(rng, size)
    small = sbm.sample_sizes(rng, SMALL_SAMPLE, 0.001, SMALLEST_TRACKED)
    small_area_to_mass = sbm.sample_area_to_mass(rng, small)

    untracked = sbm.count_larger_than(0.001, TOTAL_MASS)
    untracked -= sbm.count_larger_than(SMALLEST_TRACKED, TOTAL_MASS)
    weight = np.r_[np.ones(FRAGMENTS), np.full(SMALL_SAMPLE, untracked / SMALL_SAMPLE)]

    area = sbm.cross_section(np.r_[size, small])
    mass = area / np.r_[area_to_mass, small_area_to_mass]
    factor = TOTAL_MASS / (mass @ weight)
    if balanced and abs(factor - 1) > MASS_TOLERANCE:
        return None
    mass *= factor
    area_to_mass = area / mass
    speed = sbm.sample_speed(rng, area_to_mass)

    for _ in range(DIRECTION_ATTEMPTS if balanced else 1):
        direction = _directions(rng, len(mass))
        drift = (mass * weight * speed) @ direction / TOTAL_MASS
        if not balanced or np.linalg.norm(drift) < MOMENTUM_TOLERANCE:
            break
    else:
        return None

    ejecta = direction * speed[:, None] - drift
    weighted = mass * weight
    if case == EVERY_PIECE:
        kick = ejecta + IMPACT_KICK
    else:
        kick = _push_small_debris(ejecta, weighted)
    state = np.tile(station_state(), (FRAGMENTS, 1))
    state[:, 3:] += kick[:FRAGMENTS] @ orbit_axes().T
    return Cloud(
        size=size,
        area_to_mass=area_to_mass[:FRAGMENTS],
        mass=mass[:FRAGMENTS],
        state=state,
        mass_factor=float(factor),
        shift=-drift,
        ejecta_energy=float(0.5 * weighted @ np.sum((kick - IMPACT_KICK) ** 2, axis=1)),
        total_mass=float(weighted.sum()),
        momentum=weighted @ kick,
        tracked_momentum=weighted[:FRAGMENTS] @ kick[:FRAGMENTS],
    )


def _push_small_debris(ejecta, mass):
    """Shift the two groups so that the tracked one has no net momentum and the total is exact."""
    kick = ejecta.copy()
    tracked, small = slice(None, FRAGMENTS), slice(FRAGMENTS, None)
    kick[tracked] -= mass[tracked] @ ejecta[tracked] / mass[tracked].sum()
    missing = TOTAL_MASS * IMPACT_KICK - mass[small] @ ejecta[small]
    kick[small] += missing / mass[small].sum()
    return kick


def _directions(rng, n):
    """Isotropic, except for the forward-thrown share of the small debris."""
    d = rng.normal(size=(n, 3))
    d /= np.linalg.norm(d, axis=1)[:, None]
    forward = (np.arange(n) >= FRAGMENTS) & (rng.random(n) < FORWARD_SHARE)
    d[forward] += 2 * IMPACT_DIRECTION
    d[forward] /= np.linalg.norm(d[forward], axis=1)[:, None]
    return d
