"""Fragment distributions of the NASA Standard Breakup Model, for a catastrophic collision.

Johnson et al., "NASA's new breakup model of EVOLVE 4.0", Adv. Space Res. 28(9), 2001.
Sizes are characteristic lengths in metres, area-to-mass ratios are in m^2/kg.
"""

import numpy as np

EXPONENT = -1.71


def count_larger_than(size, mass):
    """Expected number of fragments at least `size` across."""
    return 0.1 * mass**0.75 * size**EXPONENT


def sample_sizes(rng, n, low, high):
    u = rng.random(n)
    return (low**EXPONENT - u * (low**EXPONENT - high**EXPONENT)) ** (1 / EXPONENT)


def cross_section(size):
    """Mean cross-sectional area."""
    return np.where(size < 0.00167, 0.540424 * size**2, 0.556945 * size**2.0047077)


def sample_area_to_mass(rng, size):
    """Area-to-mass ratio for spacecraft fragments.

    Below 8 cm the model is one normal distribution in log10(A/m), above 11 cm it is
    a mixture of two. In between, each fragment picks one of the two regimes.
    """
    x = np.log10(size)

    small = rng.normal(
        np.interp(x, [-1.75, -1.25], [-0.3, -1.0]),
        np.where(x <= -3.5, 0.2, 0.2 + 0.1333 * (x + 3.5)),
    )

    light = np.where(x <= -1.95, 0.0, np.where(x < 0.55, 0.3 + 0.4 * (x + 1.2), 1.0))
    mean_1 = np.where(x <= -1.1, -0.6, np.where(x < 0, -0.6 - 0.318 * (x + 1.1), -0.95))
    std_1 = np.interp(x, [-1.3, -0.3], [0.1, 0.3])
    mean_2 = np.where(x <= -0.7, -1.2, np.where(x < -0.1, -1.2 - 1.333 * (x + 0.7), -2.0))
    std_2 = np.interp(x, [-0.5, -0.3], [0.5, 0.3])
    first = rng.random(len(x)) < np.clip(light, 0, 1)
    large = rng.normal(np.where(first, mean_1, mean_2), np.where(first, std_1, std_2))

    # Linear ramp from 8 to 11 cm, as given in the LUCA2 description (SDC7, paper 354).
    use_large = rng.random(len(x)) < np.clip(10 * (x + 1.05), 0, 1)
    middle = np.where(use_large, large, small)
    return 10 ** np.where(size <= 0.08, small, np.where(size >= 0.11, large, middle))


def sample_speed(rng, area_to_mass):
    """Ejection speed in m/s. Lighter fragments leave faster."""
    return 10 ** (0.9 * np.log10(area_to_mass) + 2.9 + rng.normal(0, 0.4, len(area_to_mass)))
