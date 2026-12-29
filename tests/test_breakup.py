import numpy as np
import pytest

from breakup import sbm
from breakup.fragments import FRAGMENTS, draw
from breakup.scenario import (
    CLOSING_SPEED,
    IMPACT_DIRECTION,
    IMPACT_ENERGY,
    IMPACTOR_MASS,
    TOTAL_MASS,
)


@pytest.fixture(scope="module")
def cloud():
    return draw(np.random.default_rng(7))


def test_fragment_count():
    assert FRAGMENTS == 8577


def test_sampled_sizes_follow_the_power_law():
    size = sbm.sample_sizes(np.random.default_rng(0), 200_000, 0.1, 16.0)
    for limit in (0.2, 0.5, 1.0):
        expected = (limit**-1.71 - 16**-1.71) / (0.1**-1.71 - 16**-1.71)
        assert np.mean(size > limit) == pytest.approx(expected, rel=0.03)


def test_mass_and_momentum_are_conserved(cloud):
    assert cloud.total_mass == pytest.approx(TOTAL_MASS, rel=1e-12)
    brought_in = IMPACTOR_MASS * CLOSING_SPEED * IMPACT_DIRECTION
    np.testing.assert_allclose(cloud.momentum, brought_in, atol=1e-6)


def test_ejecta_carry_less_energy_than_the_impact(cloud):
    assert 0 < cloud.ejecta_energy < IMPACT_ENERGY


def test_corrections_are_small(cloud):
    assert abs(cloud.mass_factor - 1) <= 0.02
    assert np.linalg.norm(cloud.shift) < 2


def test_same_seed_gives_the_same_cloud(cloud):
    again = draw(np.random.default_rng(7))
    np.testing.assert_array_equal(again.state, cloud.state)
