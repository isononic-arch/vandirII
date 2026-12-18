"""The squeeze of the deep sea floor (PROPOSAL): render/seafloor.py against config/world.yaml, vertical.squeeze."""

import numpy as np
import pytest

from render import seafloor

CURVES = ["tanh", "softlog", "relief"]


@pytest.fixture(scope="module")
def cfg():
    return seafloor.load()


def test_limit_sits_above_the_world_floor(cfg):
    lim = seafloor.limit_blocks(cfg)
    assert lim == cfg["water_top_y"] - cfg["floor_y"] - cfg["margin_blocks"]
    assert 0 < cfg["knee_m"] < lim < cfg["water_top_y"] - cfg["floor_y"]


@pytest.mark.parametrize("curve", CURVES)
def test_true_down_to_the_knee(cfg, curve):
    d = np.linspace(-50.0, cfg["knee_m"], 1001)   # land passes through too
    assert np.allclose(seafloor.game_depth(d, cfg, curve), d)


@pytest.mark.parametrize("curve", CURVES)
def test_slope_is_continuous_at_the_knee(cfg, curve):
    k, e = cfg["knee_m"], 1e-3
    below = (seafloor.game_depth(k + e, cfg, curve) - seafloor.game_depth(k, cfg, curve)) / e
    assert below == pytest.approx(1.0, abs=2e-3)


@pytest.mark.parametrize("curve", CURVES)
def test_strictly_rising_and_bounded(cfg, curve):
    lim = seafloor.limit_blocks(cfg)
    top = 600.0 if curve == "tanh" else 2000.0   # past the map's 1,600 m; tanh is within a hair of its limit by 700 m: its flaw
    d = np.linspace(0.0, top, 40001)
    g = seafloor.game_depth(d, cfg, curve)
    assert np.all(np.diff(g) > 0)
    big = seafloor.game_depth(np.array([1600.0, 1e4, 1e6]), cfg, curve)
    assert np.all(big <= lim) and np.all(big > lim - 2)


@pytest.mark.parametrize("curve", CURVES)
def test_slope_has_no_jumps(cfg, curve):
    d = np.linspace(cfg["knee_m"], 1600.0, 16001)
    s = np.diff(seafloor.game_depth(d, cfg, curve)) / np.diff(d)
    assert np.all(s <= 1.0 + 1e-9)
    assert np.max(np.abs(np.diff(s))) < 0.01   # no kink anywhere, knots included


def test_the_deepest_floor_stays_inside_the_world(cfg):
    for curve in CURVES:
        y = seafloor.floor_y(np.array([0.0, 60.0, 1599.3, 1e5]), cfg, curve)
        assert y[0] == cfg["water_top_y"] and y[1] == cfg["water_top_y"] - 60
        assert y.min() >= cfg["floor_y"] + cfg["margin_blocks"]


def test_generator_level_is_reachable(cfg):
    g = cfg["generator_depth_blocks"]
    assert cfg["knee_m"] < g < seafloor.limit_blocks(cfg)
    assert seafloor.game_depth(1600.0, cfg) > g


def test_scalar_in_scalar_out(cfg):
    assert isinstance(seafloor.game_depth(500.0, cfg), float)


def test_bad_relief_knots_are_refused(cfg):
    bad = dict(cfg, relief_knots=[[60, 1.0], [1600, 1.0]])   # far more blocks than there is room for
    with pytest.raises(ValueError):
        seafloor.game_depth(800.0, bad, "relief")


def test_vertical_convention(cfg):
    """Nick, 18 December 2026: top water block y 62; land h m high has its top block at 62 + h (feet at 63 + h)."""
    assert cfg["water_top_y"] == 62 and cfg["sea_level"] == 63
    y = seafloor.top_block_y(np.array([1859.0, 1.0, 0.2, -1.0, -60.0]), cfg)
    assert list(y) == [1921, 63, 62, 61, 2]
    assert seafloor.top_block_y(-112.0, cfg, squeeze=False) == -50          # no squeeze: y -50 under 112 m of water
