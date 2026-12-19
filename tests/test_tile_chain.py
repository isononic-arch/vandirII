"""Checks of the 8 m surface chain (sim/tile_chain.py, config/fine.yaml) on small synthetic ground."""

import numpy as np
import pytest

from sim import climate_fine as cf
from sim import soil as SO
from sim import tile_chain as T
from sim import veg as VG


@pytest.fixture(scope="module")
def fcfg():
    return T.load_cfg()


def fake_l0(ny=40, nx=40):
    """A small whole-map stand-in on the 64 m grid: a hill, rain rising westward, temperature by height."""
    y, x = np.mgrid[0:ny, 0:nx].astype(np.float32)
    h = 600 * np.exp(-((x - 20) ** 2 + (y - 20) ** 2) / 60.0) + 20
    rain = 0.6 + 1.2 * (nx - x) / nx + 0.1 * np.sin(y / 3)
    temp = 12.0 - 6.0 * h / 1000 + 0.2 * np.cos(x / 4)
    runoff = 0.5 * rain
    return dict(h=h, rain=rain.astype(np.float32), temp=temp.astype(np.float32), runoff=runoff.astype(np.float32),
                x0=np.array(0.0), z0=np.array(0.0))


def test_fine_climate_keeps_the_64m_means(fcfg):
    l0 = fake_l0()
    ny, nx = 16 * 8, 16 * 8                                           # 16 x 16 coarse cells, from coarse cell 10
    x0 = z0 = 10 * 64.0
    yy, xx = np.mgrid[0:ny, 0:nx].astype(np.float32)
    h64 = np.repeat(np.repeat(l0["h"][10:26, 10:26], 8, 0), 8, 1)
    h8 = h64 + 15 * np.sin(xx / 3) * np.cos(yy / 5)                   # fine relief the 64 m grid cannot see
    lat = np.full((ny, nx), 48.0, np.float32)
    temp, rain, runoff, chk = T.climate(h8, x0, z0, 8.0, l0, lat, fcfg)
    tol = fcfg["climate"]["tolerance"]
    assert chk["temp_sea_level_c_max_abs"] < tol["temp_c"]
    assert chk["rain_share_max_abs"] < tol["rain_share"]
    assert chk["runoff_share_max_abs"] < tol["rain_share"]
    # temperature follows the 8 m ground at the lapse rate: a fine bump 15 m up is about 0.09 C cooler
    hi, lo = np.unravel_index(np.argmax(h8 - h64), h8.shape), np.unravel_index(np.argmin(h8 - h64), h8.shape)
    assert temp[hi] < temp[lo] + 0.05
    # no blocky steps: without the small hills' share, neighbouring 8 m cells differ far less than 64 m pixels
    flat = {**fcfg, "climate": {**fcfg["climate"], "rain_orog": {"gain": 0}}}
    _, rain0, _, _ = T.climate(h8, x0, z0, 8.0, l0, lat, flat)
    step8 = np.abs(np.diff(rain0, axis=1)).max()
    step64 = np.abs(np.diff(l0["rain"][10:26, 10:26], axis=1)).max()
    assert step8 < 0.5 * step64


def test_conserve_is_exact_for_a_smooth_field():
    c = np.add.outer(np.linspace(0, 1, 12), np.linspace(0, 2, 12)).astype(np.float32)
    fine = T.up8(np.pad(c, 2, mode="edge"), 2, (96, 96), 3)
    out = T.conserve(fine, c, 5)
    assert np.abs(T.block_mean(out) - c).max() < 1e-3


def test_receivers_are_remapped_to_the_window():
    shape_full = (10, 12)
    rr, cc = np.mgrid[0:10, 0:12]
    recv = (rr * 12 + np.minimum(cc + 1, 11)).astype(np.int32)       # every cell drains one cell east
    sub = recv[2:6, 3:8]
    out = T.remap_recv(sub, 12, 2, 3, (4, 5)).reshape(4, 5)
    assert out[0, 0] == 1 and out[1, 2] == 5 + 3
    assert np.all(out[:, -1] == -1)                                  # draining out of the window


def test_forest_rule_holds_soil_on_steeper_wet_ground_only_when_asked():
    cfg = SO.load_config()
    S = np.tan(np.radians(np.array([44.0], np.float32)))
    args = (S, np.array([0.3], np.float32), np.array([1.0], np.float32), np.zeros(1, np.float32), np.zeros(1, np.float32))
    base = SO.bare_share(*args, cfg, temp=np.array([11.0]), rain=np.array([2.0]))[0]
    fine = T.soil_cfg()
    wet = SO.bare_share(*args, fine, temp=np.array([11.0]), rain=np.array([2.0]))[0]
    dry = SO.bare_share(*args, fine, temp=np.array([11.0]), rain=np.array([0.5]))[0]
    assert wet < 0.6 * base
    assert dry > wet
    assert "forest" not in cfg["bare"]                               # the 64 m chain never reads the 8 m rule


def test_coastal_fog_fades_inland_and_upward(fcfg):
    c = T.veg_cfg(fcfg)["fog_coast"]
    dist = np.array([0.0, 2000.0, 8000.0, 0.0], np.float32)
    h = np.array([50.0, 50.0, 50.0, 700.0], np.float32)
    one = np.ones(4, np.float32)
    f = VG.fog_coast(h, dist, one, one, 2.0 * one, c)
    assert f[0] > f[1] > f[2] and f[0] > f[3]
    assert f[2] < 0.05 and f[3] < 0.01


def test_64m_vegetation_settings_are_untouched():
    cfg = VG.load_cfg()
    assert "fog_coast" not in cfg
    assert "droughty_mm" not in cfg["derived"]
    assert "tree_tw" not in cfg["derived"]
    fine = T.veg_cfg()
    assert set(cfg["communities"]) <= set(fine["communities"])


def test_snapped_box_sits_on_the_64m_grid():
    t = {"dx": np.array(8), "x0": np.array(-93696), "z0": np.array(-43008), "h": np.zeros((3712, 3712), np.float32)}
    l0 = {"x0": np.array(-121344), "z0": np.array(-96256)}
    b, w = T.snap_box([-90, -68, -39, -17], t, 2500, l0)
    for v in list(b) + list(w):
        assert v % 8 == 0
    assert w[0] <= b[0] and w[1] >= b[1] and w[2] <= b[2] and w[3] >= b[3]
    assert (b[0] * 8 - 93696 + 121344) % 64 == 0


def test_trees_read_a_cooler_summer_on_windy_foggy_coast_only_on_tiles(fcfg):
    vc = T.veg_cfg(fcfg)
    tt = vc["derived"]["tree_tw"]
    n = 4
    v = {"h": np.full(n, 300.0, np.float32), "ocean": np.zeros(n, np.float32), "lake": np.zeros(n, np.float32),
         "tw": np.full(n, 13.0, np.float32), "expo": np.array([0, 1, 0, 1], np.float32),
         "sea_up": np.ones(n, np.float32), "fog": np.array([0, 0, 1, 1], np.float32), "dist_sea": np.zeros(n, np.float32)}
    dv = {k: np.full(n, x, np.float32) for k, x in [("flood", 0), ("twi", 5), ("slope", 5), ("mi", 1), ("pe", 1),
                                                     ("cont", 0.5), ("tc", 3), ("dist_sea", 0)]}
    dv.update(h=v["h"], ocean=v["ocean"], loose=dv["flood"], rock_sand=dv["flood"])
    dv.update({k: v[k] for k in ("tw", "expo", "sea_up", "fog")})
    VG.derived(dv, vc)
    v["tw_tree"] = dv["tw_tree"]
    far = dict(dv, dist_sea=np.full(n, 30000.0, np.float32))
    VG.derived(far, vc)
    assert far["tw_tree"][3] > v["tw_tree"][3] + 0.8 * (tt["wind_dt"] + tt["cloud_dt"])   # inland: little penalty
    assert v["tw_tree"][0] == 13.0 and v["tw_tree"][3] == pytest.approx(13.0 - tt["wind_dt"] - tt["cloud_dt"])
    cfg = {"communities": {"wood": {"canopy": 0.8, "when": {"tw": [8, 13, None, None]}, "patchy": False},
                           "heath": {"canopy": 0.0, "when": {"tw": [8, 13, None, None]}, "patchy": False}},
           "noise": {"scale_m": 500, "strength": 0.0}, "derived": vc["derived"]}
    S, names = VG.scores(v, cfg, np.arange(n, dtype=np.float64), np.zeros(n), log=lambda *a: None)
    wood, heath = S[names.index("wood")], S[names.index("heath")]
    assert np.allclose(heath, heath[0])                               # heath reads the plain summer warmth
    assert wood[0] > wood[1] and wood[0] > wood[2] and wood[3] < wood[1]   # trees lose out on the windy, foggy coast


def test_distance_to_a_sea_outside_the_work_area_comes_from_the_whole_map():
    l0 = fake_l0(160, 160)                                            # the whole map's edges (sea beyond them) far away
    oc = np.zeros((160, 160), bool)
    oc[:, :10] = True                                                 # sea west of x = 640 m
    l0["ocean"] = oc
    x0, z0 = 30 * 64.0, 80 * 64.0                                     # work area from x = 1920 m, no sea in it
    d = T.dist_sea_64(x0, z0, (64, 64), 8.0, l0, 3.0)
    x = x0 + (np.arange(64) + 0.5) * 8.0
    assert np.allclose(d[10], x - 640.0, atol=40.0)                   # the 64 m sea's edge at 640 m
