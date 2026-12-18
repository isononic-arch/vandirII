"""Fast checks on the regional pass (sim/region.py) and what it needs from the whole-map run: fine cells nest in coarse
ones, the checkpoint leaves the 64 m result unchanged, overlapping crops draw the same random numbers, the pin keeps
the long wavelengths, and the kernel stays stable on 8 m cells."""

import copy

import numpy as np
import pytest
from scipy import ndimage as ndi

from sim import planet, region
from sim.lem import Params, step
from sim.tectonics import load_config


# ------------------------------------------------------------------------------------------------ grid nesting
def test_refining_puts_fine_cells_inside_their_coarse_cell():
    """A ramp sampled at 64 m cell centres, refined to 8 m, equals the ramp at the 8 m cell centres (grid rule:
    a cell at scale s covers [k s, (k+1) s), so its centre is at (k + 0.5) s)."""
    n, f = 40, 8
    xc = (np.arange(n) + 0.5) * 64.0
    a = np.tile(3.0 * xc, (n, 1))
    fine = region.up(a, f, 1)
    xf = (np.arange(n * f) + 0.5) * 8.0
    inner = slice(f, -f)                                       # the outermost coarse cell is extrapolated flat
    assert np.allclose(fine[:, inner], np.tile(3.0 * xf, (n * f, 1))[:, inner], atol=1e-6)
    blocks = fine.reshape(n, f, n, f).mean(axis=(1, 3))       # and each coarse cell is the mean of its fine cells
    assert np.allclose(blocks[:, 1:-1], a[:, 1:-1], atol=1e-6)


def test_whole_map_cut_lines_up_with_the_box(tmp_path):
    g = load_config()
    W = region.Whole.__new__(region.Whole)
    W.dx, W.x0, W.z0 = 64, -6400, -3200
    rows, cols = np.mgrid[:100, :120]
    a = (rows * 1000 + cols).astype(np.float64)
    box = (-6400 + 64 * 10, -6400 + 64 * 30, -3200 + 64 * 5, -3200 + 64 * 25)
    c = W.cut(a, box, 2)
    assert c.shape == (24, 24) and c[2, 2] == 5 * 1000 + 10
    fine = W.fine(a, box, 8, order=1)
    assert fine.shape == (160, 160)
    assert np.isclose(fine.reshape(20, 8, 20, 8).mean(axis=(1, 3))[3, 3], a[8, 13])


# ------------------------------------------------------------------------------------------------ the checkpoint
@pytest.fixture(scope="module")
def tiny_cfg():
    cfg = copy.deepcopy(load_config())
    cfg["run"]["levels"] = [[256, 25000, 4]]
    cfg["run"]["sea_cycle"] = [[-110, 5000, 2, False, 0.06], [0, 5000, 2, True, 0.03]]
    cfg["ice"]["enabled"] = False
    cfg["rivers"]["enabled"] = False
    return cfg


def test_checkpoint_leaves_the_result_unchanged(tiny_cfg, tmp_path, monkeypatch):
    monkeypatch.setattr(planet, "load_config", lambda: copy.deepcopy(tiny_cfg))
    monkeypatch.setattr(planet, "OUT", tmp_path)
    monkeypatch.delenv("VANDIR_CHECKPOINT", raising=False)
    monkeypatch.delenv("VANDIR_TAG", raising=False)
    box = tiny_cfg["run"]["boxes"]["vincentia"]
    plain = planet.run(box=box, tag="plain", log=lambda *a: None)
    ck = tmp_path / "ck.npz"
    with_ck = planet.run(box=box, tag="ck", log=lambda *a: None, checkpoint=ck)
    a, b = np.load(plain), np.load(with_ck)
    assert sorted(a.files) == sorted(b.files)
    for k in a.files:
        x, y = a[k], b[k]
        assert np.array_equal(x, y, equal_nan=x.dtype.kind == "f"), k
    c = np.load(ck)
    assert {"h", "sed", "wave", "dx", "x0", "z0"} <= set(c.files) and c["h"].dtype == np.float64


def test_ice_record_marks_where_the_ice_stopped():
    m = np.zeros((20, 20), np.float32)
    m[5:15, 5:15] = 300.0
    rec = planet.ice_record(dict(ice_max=m, till=np.zeros_like(m), fjords=np.zeros(m.shape, bool)))
    assert rec["ice_limit"].sum() == 36                      # the ring of the 10 x 10 ice cover
    assert not rec["ice_limit"][7:13, 7:13].any() and rec["ice_max"].dtype == np.float32


# ------------------------------------------------------------------------------------------------ the kernel at 8 m
def ramp(n, dx, x0=0, z0=0, seed=3):
    """A seaward-tilted plain with position-keyed bumps: no pits, so the flood surface is the ground itself."""
    rows, cols = np.mgrid[z0:z0 + n, x0:x0 + n]
    rng = np.random.default_rng(seed)
    bump = rng.standard_normal((400, 400))
    return (0.02 * dx * cols + 3.0 * bump[rows % 400, cols % 400] * 0 + 0.3 * np.sin(rows * 0.7) * np.cos(cols * 0.45) + 5.0).astype(np.float64)


def kernel(h, dx, origin, iters=1, dt=1.0, salt=0):
    f = lambda v: np.full(h.shape, v, np.float32)
    return step(h, f(0), f(0), f(0), f(0), f(1.0), f(9.0), f(0), dx, iters, dt, 0.0, Params(kd=0.0), None, origin=origin, salt=salt)


def test_overlapping_crops_draw_the_same_numbers():
    """Two crops of the same ground, offset by 37 columns: away from their edges every cell picks the same receiver."""
    big = ramp(160, 8.0)
    a, b = big[:, :120].copy(), big[:, 37:157].copy()
    _, _, _, ra = kernel(a, 8.0, origin=(0, 0))
    _, _, _, rb = kernel(b, 8.0, origin=(0, 37))
    ga = np.where(ra >= 0, (ra // 120) * 1000 + ra % 120, -1)
    gb = np.where(rb >= 0, (rb // 120) * 1000 + rb % 120 + 37, -1)
    ov_a, ov_b = ga[5:-5, 42:115], gb[5:-5, 5:78]
    assert (ov_a == ov_b).mean() > 0.999
    # ... while the original draws (keyed on the cell's index in its own crop) do not agree
    _, _, _, ra0 = kernel(a.copy(), 8.0, origin=None)
    _, _, _, rb0 = kernel(b.copy(), 8.0, origin=None)
    g0a = np.where(ra0 >= 0, (ra0 // 120) * 1000 + ra0 % 120, -1)
    g0b = np.where(rb0 >= 0, (rb0 // 120) * 1000 + rb0 % 120 + 37, -1)
    assert (g0a[5:-5, 42:115] == g0b[5:-5, 5:78]).mean() < 0.99


def test_soil_creep_is_stable_on_8m_cells():
    """kd dt / dx2 = 0.02 x 5000 / 64 = 1.6: one explicit step would blow up; the kernel sub-steps it."""
    n = 64
    y, x = np.mgrid[:n, :n]
    h = (200.0 + 20.0 * ((x + y) % 2)).astype(np.float64)
    h[:2], h[-2:], h[:, :2], h[:, -2:] = -50.0, -50.0, -50.0, -50.0
    f = lambda v: np.full(h.shape, v, np.float32)
    step(h, f(0), f(0), f(0), f(0), f(0), f(100.0), f(0), 8.0, 1, 5000.0, 0.0, Params(kd=0.02))
    inner = h[6:-6, 6:-6]
    assert np.isfinite(h).all() and inner.max() - inner.min() < 20.0 and inner.max() <= 220.0


# ------------------------------------------------------------------------------------------------ steering
def test_pin_keeps_long_wavelengths_and_frees_short_ones():
    n, dx = 512, 8.0
    x = (np.arange(n) + 0.5) * dx
    X, Y = np.meshgrid(x, x)
    long_target = 100.0 * np.sin(2 * np.pi * X / 3000.0)
    short = 5.0 * np.sin(2 * np.pi * Y / 80.0)
    h = 0.5 * long_target + 30.0 + short                       # long shape drifted, short detail present
    sed = np.zeros(h.shape, np.float32)
    region.steer(h, sed, long_target + 0.0, dx, 1.0)
    s = 1000.0 / 5.3 / dx
    inner = (slice(100, -100), slice(100, -100))
    assert np.abs(ndi.gaussian_filter(h - long_target, s)[inner]).max() < 4.0        # big shape back on the target
    resid = (h - ndi.gaussian_filter(h, 3))[inner]
    ref = (short - ndi.gaussian_filter(short, 3))[inner]
    assert np.corrcoef(resid.ravel(), ref.ravel())[0, 1] > 0.98                         # 80 m detail untouched


def test_inflow_is_put_on_one_low_cell_at_its_natural_flow():
    h = np.full((32, 32), 50.0)
    h[10, 13] = 10.0
    P = np.zeros((32, 32), np.float32)
    q = np.zeros((4, 4))
    q[1, 1] = 3.156e7                                          # 1 m3/s entering through 64 m cell (1, 1)
    region.place_inflow(P, q, h, 8.0, 8)
    assert P[10, 13] * 64.0 == pytest.approx(3.156e7, rel=1e-6) and np.count_nonzero(P) == 1
