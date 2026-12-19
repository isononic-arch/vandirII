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


# ------------------------------------------------------------------------------------------------ fixes of 19 December (m3/region2)
def _valley(dx, ny=81, nx=200):
    """A steep erodible ramp feeding a flat-floored valley 480 m wide that falls 0.1 % to the sea at its east end."""
    x = (np.arange(nx) + 0.5) * dx
    y = (np.arange(ny) + 0.5) * dx
    X, Y = np.meshgrid(x, y)
    h = 5.0 + 0.001 * (x[-1] - X)
    ramp = X < 40 * dx
    h = np.where(ramp, h + 0.05 * (40 * dx - X), h)
    c = ny // 2
    h = np.where(np.abs(Y - y[c]) > 240.0, h + 50.0, h)               # valley walls
    h[c, :] -= 0.3                                                       # the river's line
    h[:, -2:] = -5.0
    h[0, :] = h[-1, :] = h[:, 0] = 200.0
    return h


def test_floodplain_width_is_a_distance_not_a_cell_count():
    """Sand a river carries into a lake is laid across a swath as wide in metres as the 64 m rule gives
    (64 x (1 + sqrt(A km2)/3) m each side, 192 m for 36 km2): counted in cells it was 8 times narrower at 8 m
    (at most 3 cells, 24 m, each side)."""
    dx = 8.0
    h = _valley(dx)
    f = lambda v: np.full(h.shape, v, np.float32)
    ny = h.shape[0]
    c = ny // 2
    y = (np.arange(ny) + 0.5) * dx
    h[np.ix_(np.abs(y - y[c]) <= 240, np.arange(60, 120))] -= 2.0        # a shallow lake on the valley floor
    K = f(0.0)
    K[:, :40] = 2e-4
    P = f(0.0)
    P[c, 2] = 36e6 * 1.5 / (dx * dx)                                     # 36 km2 of catchment enters at the head
    sed = f(0.0)
    step(h, sed, f(0), f(0), K, P, f(9.0), f(0), dx, 1, 100.0, 0.0, Params(kd=0.0, g=1.0, a_lat=3.0))
    across = np.flatnonzero(sed[:, 60] > 0)
    assert across.size >= 40 and (across.max() - across.min()) * dx >= 2 * 192 - 16


def test_waves_can_cut_back_more_than_one_cell_a_step():
    """A soft cliff fully open to the waves: with sub-passes it retreats several 8 m cells in one long step, as its
    rate says; the original rule stops at one cell a step."""
    def cut(sub):
        h = np.full((40, 60), 20.0)
        h[:, :10] = -6.0
        f = lambda v: np.full(h.shape, v, np.float32)
        step(h, f(0), f(0), f(0), f(1e-4), f(0), f(9.0), f(1.0), 8.0, 1, 2000.0, 0.0,
             Params(kd=0.0, k_coast=0.0, g=0.0, k_lat=0.0, c_sand=0.0, wave_sub=sub))
        return int((h[20] < 0).sum()) - 10
    # 4e-3 m/yr x (1e-4 / 1e-5) x 2,000 years = 80 m, ten 8 m cells
    assert cut(1) == 1 and 8 <= cut(16) <= 11


def test_hollows_without_cause_are_graded_to_their_outlet():
    """A shallow hollow on a valley floor (the pin's work) fills and falls to its outlet; a hollow marked as a real
    lake keeps its water."""
    n, dx = 120, 8.0
    x = (np.arange(n) + 0.5) * dx
    h = np.tile(10.0 + 0.002 * (x[-1] - x), (n, 1))
    h[:, -2:] = -3.0
    yy, xx = np.mgrid[:n, :n]
    h -= 2.0 * np.exp(-((yy - 40) ** 2 + (xx - 40) ** 2) / 60.0)        # a hollow with no cause
    h -= 3.0 * np.exp(-((yy - 90) ** 2 + (xx - 60) ** 2) / 40.0)        # a lake with a cause
    sed = np.full(h.shape, 5.0, np.float32)
    keep = np.zeros(h.shape, bool)
    keep[90, 60] = True
    before = h.copy()
    filled, _ = region.graded_fill(h, sed, keep, dx, (0, 0), 5e-4)
    surf, _ = region.flood_surface(h, dx, (0, 0), 1e-5)
    assert filled[40, 40] and not filled[90, 60]
    assert surf[40, 40] - h[40, 40] < 1e-3                               # no water stands where the hollow was
    assert surf[90, 60] - h[90, 60] > 2.0                                # the real lake is still there
    assert np.allclose(sed - 5.0, h - before, atol=1e-4)                 # the fill is loose sediment


def test_mud_drapes_narrow_channels_on_drowned_floors():
    n, dx = 100, 8.0
    h = np.full((n, n), -12.0)
    h[:, 48:51] -= 3.0                                                   # a straight 24 m channel cut at a low stand
    h[:, :20] = 5.0                                                      # land: left alone
    h[10:30, 20:25] = 4.0
    sed = np.zeros(h.shape, np.float32)
    ocean = h < 0
    before = h.copy()
    region.drape(h, sed, ocean, dx, 6.0, 64.0, 2.0)
    assert np.allclose(h[5:-5, 49], -12.0, atol=0.01)                    # the channel is buried
    assert np.array_equal(h[:, :20], before[:, :20]) and np.allclose(h[:, 60:90], -12.0)


def test_sheltered_water_gets_a_small_share_of_the_wave_power():
    """A bay 3 km across behind a narrow mouth against a straight coast open to the west: fetch-limited wave power."""
    W = region.Whole.__new__(region.Whole)
    W.dx, W.x0, W.z0 = 64, 0, 0
    n = 1200
    hh = np.full((n, n), 50.0)
    hh[:, :500] = -40.0                                                  # open sea to the west
    hh[580:630, 500:700] = -10.0                                         # a narrow, crooked way in
    hh[560:610, 700:740] = -10.0
    hh[520:570, 740:790] = -10.0
    yy, xx = np.mgrid[:n, :n]
    hh[(yy - 500) ** 2 + (xx - 790) ** 2 < 24 ** 2] = -10.0              # the bay, 3 km across
    W.ck = dict(h=hh)
    W.l0 = dict(lat=np.full((n, n), 49.0, np.float32))
    box = (64 * 440, 64 * 840, 64 * 440, 64 * 640)
    h8 = np.repeat(np.repeat(W.cut(hh, box, 0), 8, 0), 8, 1)
    p = region.fetch_power(W, h8, box, 8, 0.0, dict(fetch_max_km=20.0, fetch_dx=128))
    r = lambda y, x: p[(y - 440) * 8 + 4, (x - 440) * 8 + 4]
    assert r(480, 499) > 0.8                                             # the open coast
    assert r(500, 790) < 0.15                                            # the middle of the bay


# ------------------------------------------------------------------------------------------------ third cut (PROPOSAL)
def test_pin_as_uplift_closes_a_long_gap_slowly_and_leaves_short_waves():
    """The pin's uplift field carries only the long-wavelength gap, as a rate over the chunk: a 4 km bump in the target is
    passed on, a 40 m ripple is not, and nothing moves until the kernel applies it."""
    n, dx = 256, 8.0
    x = (np.arange(n) + 0.5) * dx
    X, Y = np.meshgrid(x, x)
    long_ = 20 * np.sin(2 * np.pi * X / 2048.0)
    short = 3 * np.sin(2 * np.pi * Y / 40.0)
    h = np.zeros((n, n))
    U = region.pin_uplift(h, long_ + short, dx, 250.0, 1000.0)
    inner = (slice(64, -64), slice(64, -64))
    assert np.corrcoef(U[inner].ravel(), long_[inner].ravel())[0, 1] > 0.99
    assert abs(np.abs(U[inner] * 1000).max() / 20 - 0.75) < 0.05      # a 2 km wave keeps exp(-2 pi2 s2 / L2) = 0.75 of its height
    assert np.abs(np.corrcoef(U[inner].ravel(), short[inner].ravel())[0, 1]) < 0.05
    assert not h.any()


def test_pin_with_memory_keeps_up_with_steady_erosion():
    """With steady erosion the plain relaxation always lags by one chunk's erosion; the pin with memory closes the gap."""
    n, dx, yrs, E = 64, 8.0, 5000.0, 1e-3
    target = np.zeros((n, n))
    gaps = {}
    for beta in (0.0, 0.5):
        h, pin = np.zeros((n, n)), region.Pin(dx, 64.0, beta)
        for _ in range(30):
            h += pin(h, target, yrs) * yrs - E * yrs
        gaps[beta] = float(np.abs(h).mean())
    assert gaps[0.0] > 4.0 and gaps[0.5] < 0.2


def test_open_rim_follows_the_cell_inside():
    h_ref = np.zeros((10, 12))
    h = h_ref.copy()
    h[2:-2, 2:-2] = -3.0                                             # the inside cut down by 3 m
    region.open_rim(h, h_ref)
    assert np.allclose(h, -3.0)


def test_failure_slope_floor_holds_the_64m_faces():
    class Wd:                                                        # a stand-in World: two rock units, no erodibility spread
        def rock(self, z):
            return (z > 50).astype(np.uint8)

        def erodibility(self, u):
            return np.full(u.shape, 1e-5, np.float32), np.full(u.shape, 0.5, np.float32)
    h = np.linspace(0, 100, 16)[None, :].repeat(4, 0)
    tab = np.tan(np.radians([30.0, 40.0]))
    floor = np.full(h.shape, np.tan(np.radians(45.0)), np.float32)
    K, Sc = region.strength8(Wd(), h, np.zeros(h.shape), np.full(h.shape, 10.0, np.float32), (tab, np.ones(h.shape), None))
    assert np.allclose(Sc[:, 0], tab[0]) and np.allclose(Sc[:, -1], tab[1]) and np.allclose(K, 1e-4)
    _, Sc2 = region.strength8(Wd(), h, np.zeros(h.shape), np.ones(h.shape, np.float32), (tab, np.ones(h.shape), floor))
    assert np.allclose(Sc2, floor)


def test_clean_up_fills_small_hollows_and_keeps_deep_lakes_and_lakes_with_a_cause():
    n, dx = 120, 8.0
    h = np.tile(np.linspace(40, 1, n), (n, 1))                       # land falling west to east, sea on the east edge
    ocean = np.zeros((n, n), bool)
    ocean[:, -3:] = True
    h[ocean] = -5.0
    h[20:23, 20:23] -= 1.0                                           # a small shallow pit: filled
    yy, xx = np.mgrid[:n, :n]
    big = (yy - 60) ** 2 + (xx - 40) ** 2 < 15 ** 2                  # a deep, wide hollow (0.045 km2, 10 m deep): kept
    h[big] -= 10.0
    cause = (yy - 95) ** 2 + (xx - 60) ** 2 < 3 ** 2                 # shallow, small, but on the 64 m map: kept
    h[cause] -= 1.0
    sed = np.zeros(h.shape, np.float32)
    filled, lake, nums = region.clean_up(h, sed, ocean, cause, dx)
    assert filled[21, 21] and not lake[21, 21]
    assert lake[60, 40] and lake[95, 60]
    assert nums["lakes_without_cause_km2"] > 0 and sed[21, 21] > 0.2


def test_hold_lakes_keeps_the_64m_outline_and_level_and_drains_at_the_8m_outlet():
    """A 64 m lake whose 8 m outlet gully was cut 4 m below its level and whose floor carries an 8 m ridge: after the hold
    the floor is under the level, the rim stands above it, and the one outlet is the gully's cell at the level."""
    n, dx = 80, 8.0
    yy, xx = np.mgrid[:n, :n]
    lake0 = (yy - 40) ** 2 + (xx - 40) ** 2 < 12 ** 2
    h = np.full((n, n), 40.0)
    h[lake0] = 25.0
    h[38:42, 30:50] = 45.0                                            # a ridge across the floor
    rim = ndi.binary_dilation(lake0, np.ones((3, 3))) & ~lake0
    gully = (xx == 40) & (yy > 40)
    h[gully] = 26.0                                                   # the outlet cut 4 m under the 30 m level
    ocean = np.zeros((n, n), bool)
    sed = np.zeros((n, n), np.float32)
    level0 = np.full((n, n), 30.0)
    floor0 = np.full((n, n), 25.0)
    held, most, lower = region.hold_lakes(h, sed, ocean, lake0, level0, floor0, dx, max_m=5.0)
    assert held[lake0].all() and h[lake0].max() <= 29.5
    assert (h[rim] >= 30.0).all() and np.isclose(h[rim].min(), 30.0) and (np.isclose(h[rim], 30.0)).sum() == 1
    assert np.isclose(most, 4.0)                                      # the outlet raised from 26 to the level
    h2 = np.full((n, n), 40.0)
    h2[lake0] = 25.0
    h2[gully] = 26.0
    held, most, lower = region.hold_lakes(h2, np.zeros((n, n), np.float32), ocean, lake0, level0, floor0, dx, max_m=3.0)
    assert np.isclose(most, 3.0) and lower > 0 and np.isclose(h2[rim].min(), 29.0)   # a sill raised 3 m at most


def test_hold_flats_lifts_a_sunken_flat_but_not_a_valley_in_the_hills_and_keeps_its_creek():
    """A bay-head flat 4 m high at 64 m that the 8 m run left 3 m low, with a 2 m creek cut into it, beside hills: the
    flat comes back up, the creek stays 2 m below it, the hills are untouched."""
    n, dx = 160, 8.0
    target = np.full((n, n), 4.0)
    target[:, 100:] = 4.0 + (np.arange(60) * dx * 0.2)[None, :]       # hills east of x = 100
    h = target.copy()
    h[:, :90] -= 3.0                                                   # the flat sunk 3 m
    h[:, 40] -= 2.0                                                    # a creek on it
    h[:, 130] -= 15.0                                                  # a valley in the hills
    sea0 = np.zeros((n, n), bool)
    lift = region.hold_flats(h, target, sea0, dx)
    g = h + lift
    assert abs(g[80, 20] - 4.0) < 0.3 and 1.7 < g[80, 20] - g[80, 40] < 2.3
    assert lift[:, 120:].max() == 0.0


def test_feather_weights_hand_over_smoothly_and_add_up():
    """Two tiles whose inner boxes meet at x = 0: their weights add to 1 everywhere both are present and each is 1 deep in
    its own box."""
    dx, F = 8, 3000.0
    a = region.feather_weight((4, 1000), -6000, 0, dx, (-4000, 0, -1e9, 1e9), F)      # array -6 .. +2 km, inner -4 .. 0
    b = region.feather_weight((4, 1000), -2000, 0, dx, (0, 4000, -1e9, 1e9), F)       # array -2 .. +6 km, inner 0 .. 4
    xa = -6000 + (np.arange(1000) + 0.5) * dx
    both = (xa > -2000) & (xa < 2000)
    xb = -2000 + (np.arange(1000) + 0.5) * dx
    s = a[0, both] + b[0, np.searchsorted(xb, xa[both])]
    assert np.allclose(s, 1.0, atol=1e-5)
    assert a[0, np.argmin(np.abs(xa + 2000))] > 0.99 and a[0, -1] < 1e-6


def test_summit_guard_caps_the_lift_on_summit_domes_only():
    n, dx = 400, 8.0
    yy, xx = np.mgrid[:n, :n]
    t = 1000.0 * np.exp(-((yy - 200) ** 2 + (xx - 200) ** 2) / (2 * 60.0 ** 2))     # one summit at 1,000 m
    cap = region.summit_cap([t], dx, 0.008)
    assert np.isclose(cap[200, 200], 1008.0, atol=1.0) and np.isinf(cap[200, 20])
    pin = region.Pin(dx, 64.0, 0.0)
    h = t.copy()
    U = pin(h, t + 50.0, 1000.0, cap)                                # the pin wants 50 m more everywhere
    assert U[200, 200] * 1000.0 <= 8.0 + 1e-3 and U[200, 20] * 1000.0 > 40.0


def test_resume_picks_the_newest_saved_state(tmp_path):
    import os
    for k, st in enumerate(("refine", "relief", "part", "seg0")):
        p = region.state_path(tmp_path, "box", st)
        p.write_bytes(b"x")
        os.utime(p, (1000 + k, 1000 + k))
    assert region.latest_state(tmp_path, "box") == "seg0"
    os.utime(region.state_path(tmp_path, "box", "part"), (2000, 2000))   # a part state inside seg1, newer than seg0
    assert region.latest_state(tmp_path, "box") == "part"
    assert region.latest_state(tmp_path, "other") is None


def test_channel_heads_grow_on_gentle_ground():
    """Fourth cut: the head rule needs far more area on gentle ground (A_c tan^2 = const), and leaves steep ground as the
    kernel has it."""
    rl = {"ach_by_slope": {"ref_deg": 25, "max_m2": 5e5}}
    q = np.full((1, 3), 1.5 * 20000.0)                           # 20,000 m2 of runoff-weighted area
    s = np.tan(np.radians(np.array([[30.0, 5.0, 1.0]])))
    k = region.channel_head_k(q, s, rl, 2000.0)
    assert abs(k[0, 0] - 1.0) < 1e-6                              # steeper than the reference: the kernel's own rule
    assert k[0, 1] < 0.2 and k[0, 2] < k[0, 1]                    # gentle ground: a head of tens of thousands of m2 and more


def test_strata_step_the_failure_slope_in_bands():
    class W:
        pass
    w = W()
    yy, xx = np.mgrid[0:50, 0:50]
    w.X, w.Y, w.dip_wander = xx * 0.008, yy * 0.008, np.zeros((50, 50), np.float32)
    rl = {"strata": {"share_hard": 0.3, "hard": 1.6, "soft": 0.8, "period_m": [100, 100], "wander_m": 0}}
    h = np.tile(np.linspace(0, 400, 50), (50, 1))
    b = region.strata_band(w, h, rl)
    assert set(np.unique(b)) == {np.float32(0.8), np.float32(1.6)}
    assert 0.2 < (b > 1).mean() < 0.4


def test_hard_beds_vary_in_thickness_bed_by_bed_when_asked():
    """Iteration 1: with thickness_wander the hard share differs from bed to bed (no evenly ruled stripes), and the
    average share stays near the set one."""
    class W:
        pass
    yy, xx = np.mgrid[0:200, 0:200]
    h = np.tile(np.linspace(0, 1000, 200), (200, 1))
    widths = {}
    for tw in (0.0, 0.6):
        w = W()
        w.X, w.Y, w.dip_wander = xx * 0.008, yy * 0.008, np.zeros((200, 200), np.float32)
        rl = {"strata": {"share_hard": 0.25, "hard": 1.6, "soft": 0.8, "period_m": [100, 100], "wander_m": 0,
                         "thickness_wander": tw}}
        hard = region.strata_band(w, h, rl) > 1
        runs = []                                       # hard-bed widths along one row, in cells
        row, n = hard[100], 0
        for v in row:
            if v:
                n += 1
            elif n:
                runs.append(n)
                n = 0
        widths[tw] = (np.std(runs), hard.mean())
    assert widths[0.0][0] < 0.6 and widths[0.6][0] > 1.0
    assert 0.15 < widths[0.6][1] < 0.35


def test_catchment_units_split_at_the_trunk_and_never_span_it():
    """Fourth cut: small catchments for the join come from the 64 m map's drainage; the two banks of a trunk river are
    different units, so a seam along the trunk never cuts a catchment."""
    ny, nx = 8, 7
    recv = np.full((ny, nx), -1, np.int64)
    ocean = np.zeros((ny, nx), bool)
    ocean[-1] = True
    for r in range(ny - 1):
        for c in range(nx):
            recv[r, c] = (r + 1) * nx + 3 if c == 3 else r * nx + (c + 1 if c < 3 else c - 1)
    q = np.full((ny, nx), 1e5)
    q[:, 3] = 1e7

    class FakeW:
        dx, x0, z0 = 64, 0, 0
        l0 = dict(recv=recv, ocean=ocean)
        runoff = staticmethod(lambda sea, final=False: np.ones((ny, nx)))
        natural_q = staticmethod(lambda: q)
    lab, trunk = region.catchment_units(FakeW(), (0, nx * 64, 0, ny * 64), a_trunk_km2=2.0)
    assert trunk[:-1, 3].all() and (lab[:-1, 3] == -1).all()
    for r in range(1, ny - 2):
        assert lab[r, 0] == lab[r, 2] and lab[r, 4] == lab[r, 6] and lab[r, 0] != lab[r, 4]


def test_clean_up_fills_deep_hollows_on_gentle_ground_and_keeps_a_lake_to_its_cause():
    """Fourth cut: on ground the 64 m map holds gentle a 10 m hollow with no cause is a fill, not a lake; a hollow that
    holds a 64 m lake keeps water on the lake's own cells only."""
    n, dx = 120, 8.0
    h = np.tile(np.linspace(40, 1, n), (n, 1))
    ocean = np.zeros((n, n), bool)
    ocean[:, -3:] = True
    h[ocean] = -5.0
    yy, xx = np.mgrid[:n, :n]
    big = (yy - 60) ** 2 + (xx - 40) ** 2 < 15 ** 2
    h[big] -= 10.0
    other = (yy - 95) ** 2 + (xx - 60) ** 2 < 12 ** 2                 # a hollow holding a small 64 m lake in one corner
    h[other] -= 8.0
    cause = (yy - 95) ** 2 + (xx - 60) ** 2 < 3 ** 2
    sed = np.zeros(h.shape, np.float32)
    gentle = np.ones((n, n), bool)
    filled, lake, _ = region.clean_up(h, sed, ocean, cause, dx, gentle=gentle, gentle_depth_m=15.0)
    assert filled[60, 40] and not lake[60, 40]
    assert lake[95, 60] and not lake[95, 70] and filled[95, 70]


def test_mosaic_takes_each_cell_from_its_layer_and_ramps_only_on_the_edges(tmp_path):
    """Two tiles overlapping by 1 km and a join over the overlap: the mosaic is each tile's ground well inside it, the
    join's in the overlap, classes from the stronger layer, river points from the layer holding their cell."""
    import json
    dx = 8

    def put(name, x0, z0, ny, nx, h, box_km, joined=False, rx=None):
        d = dict(h=np.full((ny, nx), h, np.float32), ocean=np.zeros((ny, nx), bool), units=np.full((ny, nx), int(h), np.uint8),
                 recv=np.zeros((ny, nx), np.int32), dx=np.int64(dx), x0=np.int64(x0), z0=np.int64(z0))
        if rx is not None:
            d.update(riv_x=np.array(rx, np.float32), riv_y=np.full(len(rx), z0 + 1000.0, np.float32),
                     riv_line=np.zeros(len(rx), np.int32), **{k: np.ones(len(rx), np.float32) for k in
                     ("riv_width", "riv_outer", "riv_depth", "riv_bank", "riv_level", "riv_q")}, riv_kind=np.zeros(len(rx), np.int32))
        np.savez_compressed(tmp_path / f"L1_{name}.npz", **d)
        st = dict(box_km=box_km, **({"joined": ["a", "b"]} if joined else {}))
        (tmp_path / f"L1_{name}.json").write_text(json.dumps(st))

    put("a", 0, 0, 250, 375, 10.0, [0.5, 2.5, 0.5, 1.5], rx=[1000.0, 2400.0])     # ground 0..3 km, inner 0.5..2.5
    put("b", 1500, 0, 250, 375, 20.0, [2.0, 4.0, 0.5, 1.5], rx=[2400.0, 3500.0])  # ground 1.5..4.5 km, inner 2..4
    put("ab", 1500, 0, 250, 188, 15.0, [1.5, 3.0, 0.5, 1.5], joined=True)          # the join over 1.5..3 km
    region.mosaic(["a", "b", "ab"], "m", (0.5, 4.0, 0.5, 1.5), feather_m=200.0, out_dir=tmp_path, log=lambda *a: None)
    m = np.load(tmp_path / "L1_m.npz")
    assert int(m["x0"]) == 496 and m["h"].shape == (126, 438) and "recv" not in m.files
    x = 496 + (np.arange(m["h"].shape[1]) + 0.5) * dx
    row = m["h"][60]
    assert np.allclose(row[x < 1400], 10.0) and np.allclose(row[(x > 1800) & (x < 2700)], 15.0)
    assert np.allclose(row[x > 3100], 20.0)
    ramp = row[(x > 1400) & (x < 1800)]
    assert np.all(np.diff(ramp) >= -1e-4) and 10.0 < ramp.mean() < 15.0          # a smooth hand-over, no step
    assert set(np.unique(m["units"][60])) <= {10, 15, 20}                          # classes are never blended
    assert sorted(m["riv_x"].tolist()) == [1000.0, 3500.0]                         # 2400 m lies in the join, which has no rivers
    js = json.loads((tmp_path / "L1_m.json").read_text())
    assert js["uncovered_share"] == 0.0


def test_ice_stage_clips_its_context_at_the_map_edge():
    """A box on the map's south edge: the ice context stops at the edge (it used to run off the map and fail), and the
    box's own cells are read back from the right place in the context."""
    cfg = load_config()
    from sim.grid import Grid
    g = Grid.load()
    W = region.Whole.__new__(region.Whole)
    W.grid, W.dx = g, 64
    W.x0, W.z0 = g.x0 + 64 * 1024, g.z1 - 4096                 # a 4 x 4 km piece of the whole map at its south edge
    yy, xx = np.mgrid[0:64, 0:64]
    W.l0 = dict(h=(300.0 + 2.0 * xx).astype(np.float32), sed=np.zeros((64, 64), np.float32),
                rain=np.full((64, 64), 2.0, np.float32))
    box = (W.x0 + 1024, W.x0 + 3072, g.z1 - 2048, g.z1)        # 2 x 2 km, its south side on the map's edge
    h = W.fine(W.l0["h"], box, 8).astype(np.float64)
    sed = np.zeros(h.shape, np.float32)
    rg = dict(cfg["region"], ice_context_km=1.0)
    h2, sed2, ice_max, lake, rec = region.ice_stage(W, h, sed, box, 8, cfg, rg)
    assert h2.shape == h.shape and ice_max.shape == h.shape and np.isfinite(h2).all()
    assert np.abs(h2 - h).max() < 200.0                        # its own ground came back, not a neighbour's


def test_an_inflow_is_placed_down_its_own_64m_course_not_on_the_first_cells_low_point():
    """Iteration 1: a river entering the box across its west edge runs east along row 5 at 64 m. In the first 64 m cell
    inside the box, the lowest 8 m cell is a hollow in its corner that drains north (to another valley). The inflow must
    go on the 64 m cell four steps down the river's course, on its lowest fine cell, which lies on the river."""
    n = 14
    W = region.Whole.__new__(region.Whole)
    W.dx, W.x0, W.z0 = 64, 0, 0
    W.cfg = {"run": {}, "region": {"inflow_steps": 4}}
    recv = np.full((n, n), -1, np.int64)
    for r in range(n):
        for c in range(n):
            recv[r, c] = r * n + c + 1 if (r == 5 and c < n - 1) else -1
    q = np.zeros((n, n))
    q[5, :] = 3.156e7 * (1.0 + 0.01 * np.arange(n))             # 1 m3/s on the river
    W.l0 = dict(recv=recv, ocean=np.zeros((n, n), bool), q=q)
    box = (2 * 64, 12 * 64, 0, n * 64)                           # the box starts at column 2; the river crosses its west edge
    qin = W.inflow(box)
    r, c = np.argwhere(qin > 0)[0]
    assert (r, c) == (5, 4) and np.isclose(qin.sum(), q[5, 1])  # four cells down the course (box column 0 + 4)
    f = 8
    h = np.full((n * f, 10 * f), 50.0)
    h[5 * f + f // 2, :] = 10.0 - 0.01 * np.arange(10 * f)       # the river's 8 m line along the middle of row 5
    h[5 * f + 2, 2] = 0.0                                        # the hollow in the first cell's corner, draining away
    P = np.zeros(h.shape, np.float32)
    region.place_inflow(P, qin, h, 8, f)
    i, j = np.argwhere(P > 0)[0]
    assert i == 5 * f + f // 2 and 4 * f <= j < 5 * f           # on the river line, inside the 64 m cell four steps in
    W.cfg["region"]["inflow_steps"] = 0                          # the old rule put it in the hollow
    P0 = np.zeros(h.shape, np.float32)
    region.place_inflow(P0, W.inflow(box), h, 8, f)
    assert tuple(np.argwhere(P0 > 0)[0]) == (5 * f + 2, 2)


def test_summit_cap_everywhere_reaches_beside_the_dome():
    """Iteration 1: with dome_m None the guard holds anywhere within a kilometre of a 64 m summit, so a spire beside
    the summit's dome (lower ground at 64 m) is held to the summit's height x (1 + share) too."""
    t = np.full((200, 200), 100.0)
    t[90:110, 90:110] = 1000.0                                  # the 64 m summit
    t[90:110, 110:130] = 800.0                                  # its shoulder: 200 m lower, off the dome
    dome = region.summit_cap([t], 8.0, 0.008)
    every = region.summit_cap([t], 8.0, 0.008, dome_m=None)
    assert np.isinf(dome[100, 120]) and np.isclose(every[100, 120], 1008.0)
    assert np.isclose(dome[100, 100], 1008.0) and np.isclose(every[100, 100], 1008.0)


def test_the_summit_clip_lowers_a_spire_as_a_shape_not_a_table():
    """Iteration 1: a spire 20 m over the cap comes down under it with its top still a single highest point; a hill
    elsewhere that stays under the cap does not move."""
    yy, xx = np.mgrid[0:60, 0:60]
    h = 900.0 + 120.0 * np.exp(-((yy - 20) ** 2 + (xx - 20) ** 2) / 30.0)    # a spire up to 1,020 m
    h += 103.0 * np.exp(-((yy - 45) ** 2 + (xx - 45) ** 2) / 30.0)            # a knoll up to 1,003 m, apart
    cap = np.full(h.shape, 1008.0)
    h2 = h - region.squash_to_cap(h, cap, 10.0)
    assert h2.max() < 1008.0 and np.argmax(h2) == np.argmax(h)
    top = h2 > h2.max() - 0.05
    assert top.sum() <= 4                                                     # a peak, not a flat table
    far = (yy > 35) & (xx > 35)
    assert np.allclose(h2[far], h[far])                                       # the knoll's patch never passed the cap


def test_a_pond_with_no_cause_drains_on_steep_ground_too():
    """Iteration 1: a 6 m deep hollow of 0.006 km2 under a crest, no 64 m lake and no ice: with clean_nocause_depth_m
    15 it is filled to drain; the old rule (3 m, 5,000 m2) kept it as a lake."""
    yy, xx = np.mgrid[0:80, 0:80]
    h0 = 300.0 + 2.0 * xx.astype(float)                        # a steep slope down to the sea at the west edge
    h0[30:40, 40:50] -= 6.0 + 2.0 * (xx[30:40, 40:50] - 40)    # a closed hollow 6 m deep, 100 cells (6,400 m2)
    ocean = np.zeros(h0.shape, bool)
    ocean[:, 0] = True
    keep = np.zeros(h0.shape, bool)
    for nd, kept in ((0.0, True), (15.0, False)):
        h, sed = h0.copy(), np.zeros(h0.shape, np.float32)
        _, lake, _ = region.clean_up(h, sed, ocean, keep, 8.0, 3.0, 5000.0, nocause_depth_m=nd)
        assert lake[35, 45] == kept


def test_a_channel_crossing_the_cut_onto_ground_with_no_channel_is_handed_back_to_its_tile():
    """Iteration 1: the joined river crosses the cut at column 20 on to tile 1's ground, but tile 1's own river there
    runs elsewhere and only reaches row 20 at column 30. The stretch from the crossing to column 30 (and what drains
    into it on tile 0's ground) goes to tile 0, and the crossing is counted broken."""
    n = 40
    own = np.zeros((n, n), np.int16)
    own[:, 20:] = 1
    idx = np.arange(n * n).reshape(n, n)
    right = np.where(np.arange(n)[None, :] < n - 1, idx + 1, -1)          # all water runs east along its row
    q = np.zeros((n, n), np.float32)
    q[20] = 3.156e7
    t0 = q.copy()
    t1 = np.zeros((n, n), np.float32)
    t1[20, 30:] = 3.156e7
    ocean = np.zeros((n, n), bool)
    nb, new, rows = region.cut_crossings(own, q, right, ocean, [t0, t1], [right, right], 8.0)
    assert nb == 1 and len(rows) == 1 and rows[0]["broken"]
    assert new[20, 25] == 0 and new[20, 29] == 0 and new[10, 25] == 1 and new[20, 35] == 1
    nb2, _, rows2 = region.cut_crossings(new, q, right, ocean, [t0, t1], [right, right], 8.0, fix=False)
    assert nb2 == 0                                                       # it now crosses where tile 1 has the river


# ------------------------------------------------------------------------------------------------ no resume files
@pytest.mark.skipif(not (planet.OUT / "L0_64.npz").exists(), reason="needs the 64 m whole-map file")
def test_no_state_gives_the_same_tile_and_join_copy(tmp_path, monkeypatch):
    """Iteration 1: a run with --no-state (VANDIR_NO_STATE=1) writes no _state_ files, and its finished tile is bit for
    bit the one a normal run gives. Its own join copy (_ice) is bit for bit what `--resume sea --stop ice` gives."""
    cfg = load_config()
    rg = cfg["region"]
    rg["margin_km"] = 0.5
    rg["levels"] = [[32, 2500, 1], [16, 1000, 1], [8, 500, 1]]
    rg["relief"]["years"] = 4 * float(rg["relief"]["dt"])        # 4 relief steps
    box = (-80.0, -79.0, -30.0, -29.0)                            # 1 km of hills in west_1
    W = region.Whole(cfg, region.Grid.load())
    quiet = lambda *a, **k: None
    a, b = tmp_path / "a", tmp_path / "b"
    monkeypatch.delenv("VANDIR_NO_STATE", raising=False)
    monkeypatch.delenv("VANDIR_TAG", raising=False)
    region.run("t", box, copy.deepcopy(cfg), log=quiet, whole=W, out_dir=a)                 # the usual two calls
    monkeypatch.setenv("VANDIR_TAG", "_ice")
    region.run("t", box, copy.deepcopy(cfg), log=quiet, whole=W, out_dir=a, resume="sea", stop="ice")
    monkeypatch.delenv("VANDIR_TAG")
    monkeypatch.setenv("VANDIR_NO_STATE", "1")
    region.run("t", box, copy.deepcopy(cfg), log=quiet, whole=W, out_dir=b)                 # one call, no states
    assert list(a.glob("_state_*")) and not list(b.glob("_state_*"))
    for f in ("L1_t.npz", "L1_t_ice.npz"):
        x, y = np.load(a / f), np.load(b / f)
        assert sorted(x.files) == sorted(y.files), f
        for k in x.files:
            assert np.array_equal(x[k], y[k]), (f, k)


def test_drainage_area_from_receivers():
    """Iteration 1: the check rivers are matched by drainage area. A line of four cells into a fifth, with a side donor."""
    from studies.region.measure import drainage_km2
    r = np.array([1, 2, 3, 4, -1, 1, -1, -1, -1, 9]).reshape(2, 5)     # the last cell is its own receiver (a pit)
    a = drainage_km2(r, 1000.0)
    assert a.tolist() == [[1, 3, 4, 5, 6], [1, 1, 1, 1, 1]]
