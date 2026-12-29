"""Air density along the orbit, from NRLMSISE-00 and the solar activity of 1985."""

from pathlib import Path

import numpy as np

from .scenario import EPOCH, INCLINATION

DATA = Path(__file__).parent / "data"
WEATHER = DATA / "space_weather_1985.csv"
TABLE = DATA / "density.npz"

DAYS = 182
FIRST_DAY = EPOCH.astype("datetime64[D]")
# Each profile stands for a whole day of measured activity. It is placed at the start of
# that day and interpolated to the next, so the timing is uncertain by about half a day.
TABLE_OFFSET = float((EPOCH - FIRST_DAY) / np.timedelta64(1, "s"))
# Above 2,000 km the density is extrapolated. It is far too thin there to matter.
ALTITUDES = np.r_[np.arange(80.0, 1001.0, 5), np.arange(1025.0, 2001.0, 25)]  # km


def load():
    """Altitudes in km and log density in kg/m^3, one row per day."""
    with np.load(TABLE) as table:
        return table["altitude_km"], table["log_density"]


def daily_profile(day, weather=None):
    """Log density by altitude, averaged over the orbit's latitudes and local times."""
    import pymsis

    weather = _read_weather() if weather is None else weather
    date = FIRST_DAY + np.timedelta64(day, "D")
    today = int(np.flatnonzero(weather["date"] == date)[0])
    flux = weather["f107"]
    yesterday = flux[today - 1]
    mean_81_days = flux[today - 40 : today + 41].mean()

    # Equal steps along the orbit weight each latitude by the time spent there.
    along = np.arange(16) * 2 * np.pi / 16
    latitude = np.arcsin(np.sin(INCLINATION) * np.sin(along))
    longitude = np.arange(8) * 45.0 - 180
    alt, lat, lon = np.meshgrid(ALTITUDES, latitude, longitude, indexing="ij")
    geodetic, height = _geodetic(alt, lat)

    points = alt.size
    result = pymsis.calculate(
        np.full(points, date + np.timedelta64(12, "h")),
        lon.ravel(),
        np.rad2deg(geodetic).ravel(),
        height.ravel(),
        f107s=np.full(points, yesterday),
        f107as=np.full(points, mean_81_days),
        aps=np.full((points, 7), weather["ap"][today]),
        version=0,
        geomagnetic_activity=1,
    )
    return np.log(result[:, 0].reshape(alt.shape).mean(axis=(1, 2)))


def build(path):
    """Recompute the density table, which takes about a minute. Fails if the file exists."""
    weather = _read_weather()
    profiles = np.array([daily_profile(day, weather) for day in range(DAYS)])
    # Given a name instead of an open file, NumPy may add .npz to it.
    with open(path, "xb") as f:
        np.savez_compressed(f, altitude_km=ALTITUDES, log_density=profiles)


def _read_weather():
    return np.genfromtxt(
        WEATHER, delimiter=",", names=True, dtype=["datetime64[D]", float, float], encoding="utf-8"
    )


def _geodetic(altitude_km, latitude):
    """Geocentric altitude and latitude to WGS84 geodetic, which NRLMSISE-00 expects."""
    equatorial = 6378.137
    e2 = 6.69437999014e-3
    radius = equatorial + altitude_km
    x, z = radius * np.cos(latitude), radius * np.sin(latitude)
    geodetic = latitude.copy()
    for _ in range(7):
        normal = equatorial / np.sqrt(1 - e2 * np.sin(geodetic) ** 2)
        geodetic = np.arctan2(z + normal * e2 * np.sin(geodetic), x)
    return geodetic, x / np.cos(geodetic) - normal
