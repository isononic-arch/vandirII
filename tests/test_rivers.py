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
