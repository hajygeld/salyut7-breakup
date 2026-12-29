"""Constants and the scenario: a 50 kg interceptor hits Salyut 7 on June 6th, 1985."""

import numpy as np

MU = 3.986004418e14  # m^3/s^2
EARTH_RADIUS = 6378137.0  # m, WGS84 equatorial
J2 = 1.08262668e-3
EARTH_ROTATION = 7.2921150e-5  # rad/s
DAY = 86400.0

EPOCH = np.datetime64("1985-06-06T10:30:00")
STATION_MASS = 19800.0  # kg
IMPACTOR_MASS = 50.0  # kg
CLOSING_SPEED = 7500.0  # m/s
TOTAL_MASS = STATION_MASS + IMPACTOR_MASS

# A circular orbit close to the real one (356 x 359 km when Soyuz T-13 docked).
# The breakup happens as the station crosses the equator northbound at 60 deg E.
ORBIT_RADIUS = EARTH_RADIUS + 357e3
INCLINATION = np.deg2rad(51.6)
LONGITUDE = np.deg2rad(60.0)
ORBITAL_SPEED = np.sqrt(MU / ORBIT_RADIUS)
PERIOD = 2 * np.pi * np.sqrt(ORBIT_RADIUS**3 / MU)

# A sphere 100 km above the equatorial radius. Because the Earth is flattened, that is
# about 113 km above the ground at the orbit's highest latitude.
REENTRY_RADIUS = EARTH_RADIUS + 100e3
DRAG_COEFFICIENT = 2.2

# Direction the interceptor moves relative to the station, as (radial, along-track,
# cross-track): nearly head-on, still climbing slightly.
IMPACT_DIRECTION = np.array([0.1, -np.sqrt(0.99), 0.0])

IMPACT_ENERGY = 0.5 * IMPACTOR_MASS * CLOSING_SPEED**2  # J
IMPACT_KICK = IMPACT_DIRECTION * IMPACTOR_MASS * CLOSING_SPEED / TOTAL_MASS  # m/s


def sidereal_angle(epoch=EPOCH):
    """Greenwich mean sidereal time in radians."""
    days = float((epoch - np.datetime64("2000-01-01T12:00:00")) / np.timedelta64(1, "D"))
    century = days / 36525
    degrees = (
        280.46061837 + 360.98564736629 * days + 0.000387933 * century**2 - century**3 / 38710000
    )
    return np.deg2rad(degrees % 360)


def orbit_axes():
    """Radial, along-track and cross-track unit vectors at the breakup, as columns."""
    node = sidereal_angle() + LONGITUDE
    radial = np.array([np.cos(node), np.sin(node), 0.0])
    along = np.array(
        [
            -np.sin(node) * np.cos(INCLINATION),
            np.cos(node) * np.cos(INCLINATION),
            np.sin(INCLINATION),
        ]
    )
    return np.stack([radial, along, np.cross(radial, along)], axis=1)
