"""Cirques stamped from real ground (sim/cirquestamp.py; PROPOSAL, iteration 6): small, synthetic where possible."""

import numpy as np
import pytest

from sim import cirquestamp as CS
from sim import iceforms as IF

N = 2 * CS.HALF


def synth_library(n=3):
    """Windows with a smooth, lopsided hollow each (depth below the rim in metres), standing in for real ones."""
    yy, xx = np.mgrid[:N, :N] * CS.DX
    depth, mask, z = [], [], []
    for k in range(n):
        cx, cy = 0.5 * N * CS.DX + 150.0 * k, 0.5 * N * CS.DX - 450.0
        e = np.hypot((xx - cx) / (500.0 + 60 * k), (yy - cy) / 380.0)
        m = e < 1
        d = np.where(m, 260.0 * np.clip(1 - e, 0, None) ** 0.8 * (1 + 0.3 * np.sin(xx / 90.0 + k)), 0.0)
        depth.append(d)
        mask.append(m)
        z.append(-d)
    return dict(z=np.stack(z).astype(np.float32), depth=np.stack(depth).astype(np.float32), mask=np.stack(mask), axis=np.array([[0.0, 1.0]] * n, np.float32),
                zl=np.zeros(n), H=np.full(n, 330.0), area=np.full(n, 0.9), arc=np.ones(n), gentle=np.ones(n), solidity=np.ones(n),
                source=np.array(["synthetic"] * n), row=np.zeros(n), col=np.zeros(n))


def tile(x0, y0, n, dx=8.0):
    """A synthetic 8 m tile with world coordinates, ground falling to the south-east, and the dict `t` the stamp reads."""
    X = x0 + (np.arange(n) + 0.5) * dx
    Y = y0 + (np.arange(n) + 0.5) * dx
    XX, YY = np.meshgrid(X, Y)
    h = 900.0 + 0.45 * (YY - 8000) * -1 - 0.1 * (XX - 8000) + 12 * IF.noise(XX, YY, 300.0, 5, octaves=2)
    return dict(dx=dx, XX=XX, YY=YY, x0=x0, z0=y0, seed=20261219), h


def test_membrane_lies_on_or_above_a_bowl():
    n = 80
    yy, xx = np.mgrid[:n, :n].astype(float)
    r = np.hypot(yy - 40, xx - 40)
    z = 100 + 0.5 * r ** 2 / 10 - 80 * np.exp(-(r / 12) ** 2)        # a rim rising outward, a pit at the centre
    catch = r < 30
    E = CS.rim_membrane(z, catch)
    assert np.all(E[~catch] == z[~catch])
    assert np.all(E[catch] >= z[catch].min())
    assert (E - z)[40, 40] > 20                                         # the pit lies below the membrane
    ring = ~catch & (r < 31.5)
    assert abs(E[catch & (r > 28)].mean() - z[ring].mean()) < 40         # the edge values are the ground just outside


def test_straight_share_tells_a_box_from_a_blob():
    box = np.zeros((100, 100), bool)
    box[20:80, 20:80] = True
    yy, xx = np.mgrid[:100, :100]
    blob = np.hypot(yy - 50, xx - 50) < 30
    assert CS.straight_share(box) > 0.8
    assert CS.straight_share(blob) < 0.3


def test_stamp_only_lowers_ground_and_leaves_far_ground_alone():
    t, h = tile(0.0, 0.0, 700)
    site = (350, 350, 0.0, 1.0, 180.0)
    rep = {}
    c = IF.load_cfg()["cirques"]
    out, sed, floor, info = CS.stamp(t, h, np.full(h.shape, 5.0), [site], c, rep, lib=synth_library(), area=np.full(h.shape, 0.9e6))
    assert len(info) == 1 and rep["cirque_n"] == 1
    assert np.all(out <= h + 1e-9)
    assert (h - out).max() > 20
    assert np.array_equal(out[:60], h[:60]) and np.array_equal(out[:, :60], h[:, :60])     # beyond the window's reach
    assert floor.sum() > 0 and sed[(h - out) > 2].max() == 0.0                              # sediment goes where rock is cut


def test_stamp_follows_the_sites_down_slope_direction():
    t, h = tile(0.0, 0.0, 700)
    c = IF.load_cfg()["cirques"]
    lip = np.array([350, 350])
    for ux, uy in ((0.0, 1.0), (1.0, 0.0), (-0.7071, -0.7071)):
        out, _, _, info = CS.stamp(t, h, np.zeros(h.shape), [(350, 350, ux, uy, 0.0)], c, {}, lib=synth_library(1), area=np.full(h.shape, 0.9e6))
        ii, jj = np.nonzero((h - out) > 10)
        cen = np.array([ii.mean(), jj.mean()]) - lip                        # (row = south, col = east)
        up = np.array([-uy, -ux])                                           # up-valley is against the down-slope
        assert cen @ up / np.linalg.norm(cen) > 0.8


def test_overlapping_tiles_agree():
    """The same site seen from two tiles that start at different places lays the same carve (every draw keyed on world position)."""
    c = IF.load_cfg()["cirques"]
    lib = synth_library()
    t1, h1 = tile(0.0, 0.0, 700)
    # a second tile whose raster starts 120 cells (960 m) east and 80 cells south, sharing the world ground
    t2, _ = tile(960.0, 640.0, 560)
    h2 = h1[80:, 120:]
    s1 = (350, 400, 0.3, 0.9539, 10.0)
    s2 = (350 - 80, 400 - 120, 0.3, 0.9539, 10.0)
    o1, *_ = CS.stamp(t1, h1, np.zeros(h1.shape), [s1], c, {}, lib=lib, area=np.full(h1.shape, 0.9e6))
    o2, *_ = CS.stamp(t2, h2, np.zeros(h2.shape), [s2], c, {}, lib=lib, area=np.full(h2.shape, 0.9e6))
    assert np.allclose(o1[80:, 120:], o2, atol=1e-6)
    assert (h1 - o1).max() > 20


def test_different_positions_draw_different_windows():
    c = IF.load_cfg()["cirques"]
    lib = synth_library(6)
    t, h = tile(0.0, 0.0, 900)
    sites = [(200, 200, 0, 1, 0.0), (200, 600, 0, 1, 0.0), (650, 200, 0, 1, 0.0), (650, 650, 0, 1, 0.0)]
    rep = {}
    CS.stamp(t, h, np.zeros(h.shape), sites, c, rep, lib=lib, area=np.full(h.shape, 0.9e6))
    assert len({(i["window"], i["mirror"]) for i in rep["cirques"]}) > 1


def test_method_is_a_switch_between_rule_and_stamp():
    c = IF.load_cfg()["cirques"]
    assert c["method"] in ("rule", "stamp")
    assert {"near", "size_range", "vert_clip", "detect"} <= set(c["stamp"])


@pytest.mark.skipif(not CS.LIB.exists(), reason="library not built (python3 -m sim.cirquestamp build)")
def test_cached_library_holds_cirque_windows_only_from_the_sources():
    lib = CS.load_library()
    assert len(lib["H"]) >= 15
    assert set(lib["source"].tolist()) <= set(CS.SOURCES)
    assert lib["z"].shape[1:] == (N, N) and lib["depth"].min() >= 0
    st = CS.window_stats(lib)
    assert 400 < np.median([r["length_m"] for r in st]) < 1800                # the published lengths
    assert 1.0 < np.median([r["lh"] for r in st]) < 3.6
