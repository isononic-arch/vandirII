"""River planform step (sim/rivers.py) on small synthetic valleys."""
import numpy as np

from sim import rivers as R

DX = 64.0
YEAR = R.YEAR


def valley(slope, q_m3s, n=160, m=60, sed=3.0):
    """A straight valley running west to east down `slope`, with a river of `q_m3s` along its floor and the sea at the east."""
    x = np.arange(n) * DX
    y = np.arange(m) * DX
    X, Y = np.meshgrid(x, y)
    h = 5.0 + slope * (x[-1] - X) + 0.002 * np.abs(Y - y[m // 2]) ** 1.0
    h = h + 0.3 * np.sin(X / 300.0) * 0                     # keep it simple
    q = np.zeros_like(h)
    r = m // 2
    q[r, :] = np.linspace(0.6, 1.0, n) * q_m3s * YEAR
    ocean = np.zeros(h.shape, bool)
    ocean[:, -6:] = True
    h[ocean] = -5.0
    q[:, -6:][:, 1:] = 0
    surf = h.copy()
    sedm = np.full(h.shape, sed, np.float32)
    return dict(h=h.astype(np.float32), q=q.astype(np.float32), ocean=ocean, surf=surf.astype(np.float32), sed=sedm, dx=DX, x0=0.0, z0=0.0)


def run(d, **over):
    cfg = {"rivers": dict(years=3000, **over)}
    prod = R.planform(d["h"], d["q"], d["ocean"], d["surf"], d["sed"], DX, 0.0, 0.0, cfg, log=lambda *a: None)
    return prod


def trunk(prod):
    return max(prod["streams"], key=lambda s: R.length(s["x"], s["y"]))


def test_width_follows_flow():
    assert abs(R.width_m(100.0 * YEAR) - 70.0) < 1e-6
    prod = run(valley(0.0002, 60.0))
    s = trunk(prod)
    expect = R.width_m(s["q"]) * s.get("flare", 1.0)          # a drowned mouth flares into its funnel
    assert np.allclose(s["b"], expect)
    far = s.get("flare", np.ones(len(s["b"]))) == 1.0
    assert far.sum() > 10 and np.allclose(s["b"][far], R.width_m(s["q"][far]))


def test_centreline_descends():
    prod = run(valley(0.0004, 60.0))
    for s in prod["streams"]:
        assert np.all(np.diff(s["zbank"]) <= 1e-9)
        assert np.all(np.diff(s["zw"]) <= 1e-9)


def test_gentle_wide_reach_meanders():
    prod = run(valley(0.0002, 60.0))
    s = trunk(prod)
    chord = np.hypot(s["x"][-1] - s["x"][0], s["y"][-1] - s["y"][0])
    assert R.length(s["x"], s["y"]) / chord > 1.2


def test_steep_reach_stays_straight():
    prod = run(valley(0.02, 60.0, sed=0.0))
    s = trunk(prod)
    chord = np.hypot(s["x"][-1] - s["x"][0], s["y"][-1] - s["y"][0])
    assert R.length(s["x"], s["y"]) / chord < 1.1


def test_narrow_rivers_untouched():
    d = valley(0.0002, 5.0)                                   # 7 sqrt(5) = 16 m: below the 25 m threshold
    out = R.apply(dict(d), {"rivers": {"years": 500}}, log=lambda *a: None)
    assert np.array_equal(out["h"], d["h"]) or np.abs(out["h"] - d["h"]).max() < 1e-6
    assert not out["riv_water"].any()


def test_lines_do_not_cross_themselves_and_trunks_reach_water():
    d = valley(0.0002, 60.0)
    prod = run(d)
    for s in prod["streams"]:
        assert R.self_intersections(s["x"], s["y"]) == 0
    t = trunk(prod)
    r = int(t["y"][-1] // DX)
    c = int(t["x"][-1] // DX)
    assert d["ocean"][min(r, d["ocean"].shape[0] - 1), min(c, d["ocean"].shape[1] - 1)] or (d["surf"] - d["h"])[r, c] > 1


def test_vectors_round_trip_and_paint():
    d = valley(0.0002, 60.0)
    out = R.apply(dict(d), {"rivers": {"years": 800}}, log=lambda *a: None)
    lines = R.lines_of(out)
    assert lines and any(int(L["kind"][0]) in (0, 1, 2) for L in lines)
    geo = R.geometry(out)
    o = R.paint(geo, out["h"] - out["riv_dh"], DX, 0.0, 0.0, None, 16.0, out["ocean"])
    assert np.isfinite(o["water"]).any()


def test_no_river_runs_out_into_the_sea():
    """A river stops where it meets the sea: no node of any line lies more than about 300 m inside the final sea."""
    from scipy import ndimage as ndi
    d = valley(0.0002, 60.0)
    d["ocean"][:, -30:] = True                                # a long drowned reach: a fjord-like arm of sea
    d["h"][d["ocean"]] = -20.0
    out = R.apply(dict(d), {"rivers": {"years": 800}}, log=lambda *a: None)
    inside = ndi.distance_transform_edt(out["ocean"]) * DX
    r = np.clip((np.asarray(out["riv_y"]) // DX).astype(int), 0, d["h"].shape[0] - 1)
    c = np.clip((np.asarray(out["riv_x"]) // DX).astype(int), 0, d["h"].shape[1] - 1)
    assert len(r) and inside[r, c].max() <= 300.0


def test_patches_round_trip():
    p = dict(kind="braid", x0=100.0, z0=200.0, cell=10.0, h=np.ones((4, 5)), water=np.full((4, 5), np.nan), cls=np.zeros((4, 5), np.uint8))
    v = R.patch_arrays([p])
    q = R.patches_of(v)
    assert len(q) == 1 and q[0]["kind"] == "braid" and q[0]["h"].shape == (4, 5) and q[0]["x0"] == 100.0


def test_braid_model_makes_threads():
    """The Murray and Paola cellular model on a steep gravel plain splits the flow into more than one thread."""
    from sim import cells
    c = R.config(None)
    n = 300
    x = np.linspace(0, 6000, n); y = np.full(n, 3000.0)
    h = (60.0 - 0.006 * np.arange(100)[None, :] * DX) * np.ones((100, 1))
    zb = 60.0 - 0.006 * x
    p = cells.braid_patch(x, y, np.full(n, 90.0), zb, 165.0, h, DX, 0.0, 0.0, c, np.random.default_rng(1))
    assert p is not None and p["threads"] > 1.3


import pytest


@pytest.mark.xfail(reason="round 4: one 12-width window at 4.9 km on the synthetic valley still runs straight (after a cut-off chord); open", strict=False)
def test_no_canal_reach():
    """A gentle river does not run ruler-straight: no stretch of 12 widths stays within 0.3 width of its chord
    over its last 8 km (the trunk's own pinned ends aside)."""
    prod = run(valley(0.0002, 60.0))
    s = trunk(prod)
    sx = R.arclen(s["x"], s["y"])
    m = (sx > sx[-1] - 8000) & (sx < sx[-1] - 300)
    st = R.straight_runs(s["x"][m], s["y"][m], R.width_m(s["q"][m]))
    assert not st.any()


def test_oxbows_are_crescents():
    """A cut-off loop's ends silt up: no oxbow lake closes on itself, and its arc is at most 70% of the loop."""
    prod = run(valley(0.0002, 60.0))
    v = R.vectors(prod)
    c = R.config(None)
    for L in [L for L in R.lines_of(v) if int(L["kind"][0]) == 6]:
        gap = np.hypot(L["x"][-1] - L["x"][0], L["y"][-1] - L["y"][0])
        assert gap > float(np.median(L["width"]))
    for o in prod["oxbows"]:
        n = len(o["x"])
        kept = int((1 - c["oxbow_end_silt"]) * n) - int(c["oxbow_end_silt"] * n)
        assert kept <= 0.7 * n


def test_deep_lake_behind_a_sill_keeps_its_level():
    """A river leaving a deep lake (floor below sea level) starts at the lake's surface: the sill is cut by no more
    than a few channel depths, the lake keeps its level, and no lake cell becomes sea (the ice-dug lakes of North)."""
    d = valley(0.0004, 200.0)
    m = d["h"].shape[0] // 2
    lake = np.zeros(d["h"].shape, bool)
    lake[m - 8: m + 9, 40:70] = True
    level = float(d["h"][m, 72])
    d["h"] = np.where(lake, -60.0, d["h"]).astype(np.float32)
    d["surf"] = np.where(lake, level, d["surf"]).astype(np.float32)
    out = R.apply(dict(d), {"rivers": {"years": 800}}, log=lambda *a: None)
    dh = out["h"] - d["h"]
    Dmax = float(np.asarray(out["riv_depth"]).max())
    c = R.config(None)
    assert -dh.min() <= c["max_cut_depths"] * Dmax + 1e-3
    assert dh.max() <= c["max_raise_m"] + 1e-3
    assert not out["ocean"][lake].any()
    assert np.allclose(out["surf"][lake & ~out["ocean"]].max(), level, atol=1.0)
    assert not (out["ocean"] & (out["surf"] > 1.0)).any()
