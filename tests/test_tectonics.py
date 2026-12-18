"""The drawn design: every province lands on the map, nothing drawn stays ruler-straight, rock comes in layers."""

import numpy as np
import pytest

from sim import reef
from sim.tectonics import NONE, World, load_config


@pytest.fixture(scope="module")
def world():
    return World(1024)


def test_every_province_is_painted(world):
    d = world.design
    painted = set(np.unique(d.prov)) - {NONE}
    hidden = [p["name"] for i, p in enumerate(d.provinces) if i not in painted]
    assert not hidden, f"provinces fully covered or off the map: {hidden}"


def test_every_land_has_ground(world):
    for i, name in enumerate(world.lands):
        assert (world.design.land == i).any(), name


def test_no_fault_segment_is_ruler_straight(world):
    # the check proposed in studies/research/geography.md, part C: a drawn fault must bend
    for seg in world.design.fault_lines:
        chord = seg[-1] - seg[0]
        length = np.hypot(*chord)
        if length < 3:
            continue
        rel, unit = seg - seg[0], chord / length
        off = np.abs(rel[:, 0] * unit[1] - rel[:, 1] * unit[0])
        assert off.max() > 0.01 * length


def test_fault_segments_step_sideways(world):
    assert len(world.design.fault_lines) > 3 * len(world.cfg["faults"])


def test_rock_changes_with_depth_and_is_always_a_known_unit(world):
    top = world.rock(np.full(world.X.shape, 100.0))
    deep = world.rock(np.full(world.X.shape, -300.0))
    assert top.max() < len(world.unit_names) and deep.max() < len(world.unit_names)
    land = world.prov != NONE
    assert (top[land] != deep[land]).mean() > 0.1


def test_the_same_place_gets_the_same_design_at_two_resolutions(world):
    fine = World(512)
    a, b = world.U, fine.U[::2, ::2][: world.ny, : world.nx]
    assert np.corrcoef(a.ravel(), b.ravel())[0, 1] > 0.9


def test_latitude_carries_on_south_of_the_old_edge(world):
    assert world.lat.min() < 20 and world.lat.max() > 60


def test_coral_grows_only_in_warm_shallow_water_and_stays_low():
    world = World(256)                                            # a reef rim is a few hundred metres wide: it needs a fine grid
    h = np.full(world.X.shape, -8.0)
    h[:, : world.nx // 2] = -400.0
    out, built = reef.grow(h, np.zeros_like(h), world)
    c = world.cfg["carbonate"]
    assert built.any()
    assert world.lat[built].max() < c["warm_south_of_deg"] + 2
    assert out.max() <= c["cay_height_m"][1] + 1e-6
    assert not built[:, : world.nx // 2 - 2][world.lat[:, : world.nx // 2 - 2] > 40].any()


def test_new_vincentia_is_a_small_pair_off_the_west_coast(world):
    # settled by Nick on 17 December 2026: small, two pieces, in the open ocean west of West
    pair = [v for v in world.design.volcanoes if v["land"] == "vincentia"]
    assert {v['name'] for v in pair} == {'vincentia_main', 'vincentia_tail', 'vincentia_cone'}   # the tail is the main island's peninsula
    west = [p for p in world.design.provinces if p["name"] == "west"][0]
    west_edge = min(x for x, _ in west["outline"])
    for v in pair:
        assert max(x for x, _, _ in v["vents"]) < west_edge - 8, "must stand clear of West's coast"
        assert v["radius_km"] < 6


def test_chain_islands_follow_one_curve(world):
    # the Kostati chain's volcanoes sit along one hooked line, as on a real arc, not scattered over a ridge
    from sim.tectonics import curve
    ch = next(c for c in world.cfg["chains"] if c["name"] == "kostati_chain")
    line = curve(ch["line"], step_km=0.25)
    for st in ch["stations"]:
        if st["kind"] != "volcano" or abs(st.get("off_km", 0)) > 2:
            continue
        v = next(v for v in world.design.volcanoes if v["name"] == "kostati_chain_" + st["name"])
        d = min(np.hypot(line[:, 0] - x, line[:, 1] - y).min() for x, y, _ in v["vents"])
        assert d < 2.5, st["name"]


def test_coral_follows_the_coldest_months_sea_not_the_bank_list():
    # a reef bank declared over the whole map grows coral only where the coldest month's sea is above about 18 C
    # (Kure, 28.4 N, is the real limit; in this model's sea the limit falls near 28.8 N), and thins out toward it
    world = World(256)
    h = np.full(world.X.shape, -8.0)
    world.banks = [dict(sl=(slice(None), slice(None)), inside=np.ones(h.shape, bool), top_m=-1.0, reef=True)]
    out, built = reef.grow(h, np.zeros_like(h), world)
    assert built.any()
    assert world.lat[built].max() < 29.0
    share = lambda a, b: built[(world.lat > a) & (world.lat < b)].mean()
    assert share(22, 24) > 0.8 and share(27.5, 28.8) < 0.5 * share(22, 24)
    lag = (out - h)[built & (world.lat > 27.5)]                    # cool-water reefs lie further down
    assert out[built & (world.lat > 27.5)].mean() < out[built & (world.lat < 24)].mean() - 1.0, lag.mean()


def test_the_warp_never_folds():
    # the three warps together once folded about 7 % of the map (a fifth of the box west of South), so drawn
    # ground showed twice a few km apart. The Jacobian determinant of the warp read at 64 m must stay positive
    from sim.tectonics import fold_det
    d = World(1024).design
    xs, ys = np.arange(-100, -80, 0.064), np.arange(70, 110, 0.064)
    X, Y = [a.astype(np.float32) for a in np.meshgrid(xs, ys)]
    wx, wy = d.warp(X, Y, 0.16)
    assert fold_det(wx, wy, 0.064).min() > 0.02
    # and where nothing folds, the warp is exactly the sum of its noises: shapes there do not move
    cx, _ = d.unfold(tuple(tuple(p) for p in d.cfg["warp_km"]))
    assert (cx == 0).mean() > 0.5
