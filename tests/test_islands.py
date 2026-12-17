"""The drawn islands: each comes out where and as big as it was written, whatever the warp does there."""

from pathlib import Path

import numpy as np
import pytest
from scipy import ndimage as ndi

from sim.tectonics import World, load_config

ROOT = Path(__file__).resolve().parent.parent


@pytest.fixture(scope="module")
def arc():
    cfg = load_config()
    w = World(64, cfg=cfg, box=cfg["run"]["boxes"]["arc"])
    h = w.h0.copy()
    for v in w.vol:
        w.build(h, v)
    return w, h


def _station(w, name):
    return next(i for i in w.design.islands if i["name"] == name)


def _land_near(w, h, i, r_km):
    """Starting land within r_km of a drawn island's written centre, and its centroid (world km)."""
    near = np.hypot(w.X - i["x"], w.Y - i["y"]) < r_km
    lab, n = ndi.label((h > 0) & near)
    if not n:
        return 0.0, (np.nan, np.nan)
    rr, cc = np.nonzero(lab > 0)
    return len(rr) * (w.dx / 1000.0) ** 2, (float(w.X[rr, cc].mean()), float(w.Y[rr, cc].mean()))


@pytest.mark.parametrize("name", ["arc_martinique", "arc_dominica", "arc_st_vincent", "arc_statia", "arc_barbados", "arc_marie_galante"])
def test_island_starts_at_its_written_size_and_place(arc, name):
    # the warp stretches the design by up to half and in places nearly folds it; islands are drawn so it does not matter
    w, h = arc
    i = _station(w, name)
    v = next(v for v in w.design.volcanoes if v["name"] == name)
    r = np.sqrt(v["area_km2"] / np.pi)
    a, (x, y) = _land_near(w, h, i, r * 1.8 + 1.0)
    assert abs(a / v["area_km2"] - 1) < 0.2, (name, a, v["area_km2"])
    assert np.hypot(x - i["x"], y - i["y"]) < 0.4 * r + 0.3, (name, x, y, i["x"], i["y"])


def test_banks_have_no_raised_halo(arc):
    # a small pile on a bank once lifted a rectangle of sea floor round itself. A bank may raise the sea floor only
    # on its own top and its steep front: the lift must die out before the edge of the window it is painted in,
    # and nowhere reach further than the front could (top to abyss at the written drop, plus edge and lobes)
    w, _ = arc
    h = w.h0.copy()
    for v in w.vol:
        if v.get("bank") is not None:
            w.build(h, v)
    lifted = h - w.h0
    inside = np.zeros(h.shape, bool)
    for b in w.banks:
        inside[b["sl"]] |= b["inside"]
    reach = max((v["summit_m"] + 1500) / v["drop_m_km"] + 3 * v["edge_km"] + 2 * v["lobes_km"]
                for v in w.design.volcanoes if v.get("shape") == "bank")
    far = ~ndi.binary_dilation(inside, iterations=int(reach * 1000 / w.dx))
    assert (lifted[far] < 5).all(), float(lifted[far].max())
    for v in w.vol:
        if v.get("bank") is None:
            continue
        sl = v["sl"]
        one = w.h0.copy()
        w.build(one, v)
        lift = one - w.h0
        rim = np.zeros(lifted[sl].shape, bool)
        for ax, end in ((0, 0), (0, -1), (1, 0), (1, -1)):
            at = sl[ax].start if end == 0 else sl[ax].stop
            if 0 < at < h.shape[ax]:          # a window cut by the box edge may hold real slope there
                idx = [slice(None), slice(None)]
                idx[ax] = end
                rim[tuple(idx)] = True
        assert (lift[sl][rim] < 5).all(), (v["name"], float(lift[sl][rim].max()))


def test_the_islet_swarm_has_dozens_of_long_islets_on_its_bank(arc):
    w, h = arc
    isl = [i for i in w.design.islands if i["name"].startswith("grenadines_islet")]
    assert len(isl) >= 30
    els = [v for v in w.design.volcanoes if v["name"].startswith("grenadines_islet")]
    assert len(els) == len(isl)
    bank = _station(w, "arc_grenadine_bank")
    d = [np.hypot(i["x"] - bank["x"], i["y"] - bank["y"]) for i in isl]
    assert max(d) < np.sqrt(bank["area_km2"] / np.pi) * 2.2


def test_barbados_is_compact_and_alone_on_the_trench_side(arc):
    w, h = arc
    i = _station(w, "arc_barbados")
    st = next(s for s in next(c for c in w.cfg["chains"] if c["name"] == "arc")["stations"] if s["name"] == "barbados")
    assert st["elong"] < 1.6 and 18 < st["area_km2"] < 32
    others = [j for j in w.design.islands if j["kind"] != "bank" and j["name"] != i["name"]]
    assert min(np.hypot(j["x"] - i["x"], j["y"] - i["y"]) for j in others) > 15


def test_simulated_islands_come_out_within_a_fifth_of_their_written_size():
    # needs a finished run of the arc: python3 -m sim.planet full arc
    f = ROOT / "out" / "planet" / "L0_64_arc.npz"
    if not f.exists():
        pytest.skip("no arc run on disk")
    from studies.planet.islands import drawn_islands, load, measure
    rows = measure(load([f]), drawn_islands())
    big = [r for r in rows if r["written"] >= 5]
    assert len(big) >= 12
    bad = [(r["name"], round(r["sim"] / r["written"], 2)) for r in big if abs(r["sim"] / r["written"] - 1) > 0.2]
    assert not bad, bad
