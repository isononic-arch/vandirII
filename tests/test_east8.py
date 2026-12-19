"""East at 8 m (iteration 7): crater shape, world-keyed karst, the recipe weight, and that boxes off East are untouched."""

import numpy as np
import pytest

from sim import crater as cr
from sim import east8
from sim import karst as ks
from sim import transfer as tr


def test_crater_shape_on_flat_ground_is_a_simple_crater():
    c = tr.CFG["crater"]
    dx = 8.0
    n = 600
    x0, z0 = c["x_km"] * 1000 - n * dx / 2, c["y_km"] * 1000 - n * dx / 2
    h = np.full((n, n), 300.0)
    sed = np.zeros((n, n), np.float32)
    oc = np.zeros((n, n), bool)
    h2, s2, rec = cr.stamp(h, sed, oc, x0, z0, dx)
    from studies.east.landforms import crater
    m = crater(h2, dx, rec["centre_rc"], c["diameter_m"] / 2, before=h)
    # real simple craters (studies/east/README.md): depth/width 0.05 to 0.15 once aged, rim 0.02 to 0.045 D above the ground
    assert 0.9 * c["diameter_m"] < m["diameter_m"] < 1.15 * c["diameter_m"]
    assert 0.07 < m["depth_ratio"] < 0.17
    assert 0.015 < m["rim_above_old_ground_m"] / m["diameter_m"] < 0.05
    assert rec["playa"].sum() > 0


def test_crater_off_the_raster_changes_nothing():
    h = np.full((50, 50), 10.0)
    h2, s2, rec = cr.stamp(h, np.zeros((50, 50), np.float32), np.zeros((50, 50), bool), -90000.0, -30000.0, 8.0)
    assert rec == {} and np.array_equal(h, h2)


def test_dolines_are_keyed_on_world_position():
    """Two overlapping boxes place the same dolines in their overlap."""
    dens = np.full((400, 400), 5.0)
    a = ks.place_dolines(dens, 20000.0, 0.0, 8.0)
    b = ks.place_dolines(dens[:, :300], 20800.0, 0.0, 8.0)          # shifted by 100 cells
    pick = lambda d, lo, hi: {(round(x), round(z)) for x, z in zip(d[0], d[1]) if lo + 400 < x < hi - 400 and 400 < z < 2800}
    sa, sb = pick(a, 20800.0, 23200.0), pick(b, 20800.0, 23200.0)
    assert sa and sa == sb


def test_recipe_weight_dry_soft_rock_against_wet_gneiss():
    names = ["shale", "gneiss"]
    runoff = np.full((60, 120), 0.04)
    runoff[:, 60:] = 0.8
    units = np.zeros((60, 120), np.int64)
    units[:, 60:] = 1
    w = tr.recipe_weight(runoff, units, names, np.ones((60, 120), bool), 64.0)
    assert w[30, 5] > 0.95 and w[30, 115] < 0.05
    assert np.all(np.diff(w[30]) <= 1e-9)                         # a band, falling smoothly, no step back up


class _W:
    lands = ["north", "west", "east"]

    def __init__(self, shape, land):
        self.land_id = np.full(shape, land)


def test_hooks_leave_boxes_off_east_unchanged():
    shape = (40, 40)
    h = np.random.default_rng(0).normal(100, 5, shape)
    sed = np.zeros(shape, np.float32)
    oc = np.zeros(shape, bool)
    w = _W(shape, 1)                                               # all West
    for f in (east8.transfer, east8.karst):
        h2, s2, rec = f(h, sed, oc, w, None, (0, 320, 0, 320), 8, {}, None, lambda *a: None)
        assert h2 is h and rec == {}
    h3, s3, surf, rec = east8.dry_lakes(h, sed, h + 1, h * 0, oc, w, None, (0, 320, 0, 320), 8, {}, None, lambda *a: None)
    assert rec == {} and h3 is h


def test_spread_multiplier_keeps_repeats_far_apart():
    b, d = tr.spread_multiplier(500)
    assert d >= 20                                                # 20 lattice steps of 1 km: beyond a 16 km view


def test_east_settings_load_as_numbers():
    """YAML reads 1.0e9 as text (it needs 1.0e+9); every value that looks like a number must load as one."""
    import re

    def walk(v, path=""):
        if isinstance(v, dict):
            for k, x in v.items():
                walk(x, f"{path}.{k}")
        elif isinstance(v, list):
            for i, x in enumerate(v):
                walk(x, f"{path}[{i}]")
        elif isinstance(v, str):
            assert not re.fullmatch(r"[-+]?[0-9.]+(e[-+]?[0-9]+)?", v), f"{path} = {v!r} loads as text"

    walk(tr.CFG)


def test_strahler_orders_a_simple_tree():
    """Two first-order streams join into a second-order one; a third first-order stream joining it keeps it second."""
    from studies.east.skeleton import strahler
    # cells 0,1 -> 2 ; 2 -> 4 ; 3 -> 4 ; 4 -> 5 (outlet)
    rec = np.array([2, 2, 4, 4, 5, -1]).reshape(1, 6)
    area = np.array([1, 1, 3, 1, 5, 6], float).reshape(1, 6)
    order, counts, _ = strahler(rec, area, np.ones((1, 6), bool))
    assert list(order.ravel()) == [1, 1, 2, 1, 2, 2]
    assert counts[1] == 3 and counts[2] == 1


def test_finetools_match_the_study_helpers():
    """sim/finetools.py is a move, not a change: same seeds, noise and clean-up as studies/relief/common.py."""
    from sim import finetools as ft
    from studies.relief import common as cm
    assert ft.seed_of("relief", "sc8") == cm.seed_of("relief", "sc8")
    X, Y = np.meshgrid(np.arange(64) * 8.0 + 21000, np.arange(48) * 8.0 - 3000)
    assert np.array_equal(ft.fbm(X, Y, 240.0, 30.0, 3.0, 12345), cm.fbm(X, Y, 240.0, 30.0, 3.0, 12345))
    h = np.random.default_rng(1).normal(50, 4, (40, 40))
    sea = np.zeros((40, 40), bool)
    for a, b in zip(ft.clean_drainage(h, sea, 8.0), cm.clean_drainage(h, sea, 8.0)):
        assert np.array_equal(a, b)


def test_notch_takes_out_the_diagonal_ripple_locally():
    from sim.finetools import notch_ripple
    yy, xx = np.mgrid[:120, :120].astype(float)
    base = 50 + 0.05 * xx + np.sin(xx / 17.0) * 8                        # ordinary relief
    rip = 3 * np.cos(2 * np.pi * (xx + yy) * 0.25 / np.sqrt(2))            # wavelength 4 cells along the diagonal
    out = notch_ripple(base + rip)
    inner = (slice(20, 100), slice(20, 100))
    assert np.abs(out - base)[inner].max() < 0.5 * np.abs(rip).max()
    a = notch_ripple((base + rip)[:, :80])
    assert np.allclose(a[20:100, 20:60], out[20:100, 20:60])               # local: overlapping windows agree inside


def test_dolines_and_crater_are_hollows_with_a_cause():
    """east8.causes lists them in the lake-level record at their own ground height: a cause for the last clean-up, no water."""
    h = np.arange(100, dtype=float).reshape(10, 10)
    m = np.zeros((10, 10), bool)
    m[3:5, 3:5] = True
    ll = east8.causes(h, {"east_doline": m}, None)
    assert np.isfinite(ll[m]).all() and np.array_equal(ll[m], h[m]) and np.isnan(ll[~m]).all()


def test_doline_closed_on_gentle_slope_and_skipped_on_steep():
    from sim.karst import carve_bowls
    from sim.finetools import fill
    yy, xx = np.mgrid[:100, :100]
    out = np.zeros((100, 100), bool)
    out[0] = out[-1] = True
    out[:, 0] = out[:, -1] = True
    gentle = 100 + 0.03 * xx * 8.0
    h, _, m = carve_bowls(gentle, np.zeros(gentle.shape, np.float32), 0.0, 0.0, 8.0, [400.0], [400.0], [160.0], [8.0])
    assert m.any() and (fill(h, out) - h)[50, 50] > 2.0          # a closed hollow, not a scoop open downhill
    gy, gx = np.gradient(h, 8.0)
    assert np.degrees(np.arctan(np.hypot(gx, gy))).max() < 30.0   # no cliff ring on the uphill wall
    steep = 100 + 0.15 * xx * 8.0
    _, _, m2 = carve_bowls(steep, np.zeros(steep.shape, np.float32), 0.0, 0.0, 8.0, [400.0], [400.0], [160.0], [8.0])
    assert not m2.any()
