"""The climate proposal (studies/climate/README.md): off, it changes nothing; on, it does what it says. PROPOSAL."""

import numpy as np

from sim import reef
from sim.climate import (climate, coldest_month_sea, mass_elevation, sea_level_temperature, sea_level_temperature_table,
                         settings, surface_temperature)
from sim.tectonics import load_config

# Pinned from the climate module as it was before the proposal (git 60474b2), on the terrain built by _terrain().
OLD_P = [1.251333, 2.012978, 2.197335, 3.930161, 1.814217, 0.381906, 0.270333, 0.238333, 0.220958, 1.649318, 2.029133, 3.354243]
OLD_T = [9.665849, 10.452632, 12.150316, 10.729256, 14.350204, 10.167869, 16.515789, 17.003506, 18.657513, 20.153685, 11.058948, 9.003017]
OLD_R = [0.681378, 1.348628, 1.455735, 3.188189, 1.027, 0.048293, 0.00373, 0.001643, 0.000667, 0.719193, 1.340362, 2.704519]
OLD_SUMS = (13456.38671875, 132644.53125, 8129.2333984375)
IDX = [(5, 5), (10, 40), (24, 20), (30, 60), (48, 12), (50, 50), (60, 80), (70, 25), (80, 70), (90, 90), (15, 30), (40, 35)]


def _terrain():
    n, dx = 96, 500.0
    y, x = np.mgrid[:n, :n] * dx / 1000.0
    h = (1500 * np.exp(-(((x - 20) / 6) ** 2 + ((y - 24) / 9) ** 2)) + 700 * np.exp(-(((x - 32) / 5) ** 2 + ((y - 12) / 4) ** 2))
         + 300.0 * np.sin(x / 3.0) * np.cos(y / 4.0)) - 150.0
    lat = np.linspace(52, 28, n)[:, None] * np.ones((1, n))
    return h, dx, lat, np.where(h > 0, 1, 255).astype(np.uint8)


def _cfg(on):
    cfg = load_config()
    cfg.setdefault("climate_proposal", {})["enabled"] = on
    return cfg


def test_switched_off_the_climate_is_exactly_as_before():
    cfg = _cfg(False)
    assert settings(cfg) == cfg["climate"]                              # the proposal's settings are not read at all
    h, dx, lat, reg = _terrain()
    p, t, r = climate(h, dx, lat, regions=reg, pad_km=20, origin=(12345.0, -6789.0), **settings(cfg))
    for a, ref in ((p, OLD_P), (t, OLD_T), (r, OLD_R)):
        assert np.allclose([a[i] for i in IDX], ref, rtol=1e-5, atol=1e-6)
    assert np.allclose((p.sum(), t.sum(), r.sum()), OLD_SUMS, rtol=1e-5)
    # the new keywords at their off values change nothing either
    off = dict(sea_temp_table=None, mass_elev_c_per_km=0.0, belt_wobble_deg=0.0, inland_dry_share=0.0, floor_rise_per_km=0.0)
    q = climate(h, dx, lat, regions=reg, pad_km=20, **{**cfg["climate"], **off})
    assert all(np.array_equal(a, b) for a, b in zip((p, t, r), q))
    assert np.allclose(surface_temperature(h, dx, lat), sea_level_temperature(lat) - 6.0 * np.maximum(h, 0.0) / 1000.0, atol=1e-5)


def test_sea_level_table_matches_real_coasts_and_leaves_the_tropics_and_coral_alone():
    tab = _cfg(True)["climate_proposal"]["climate"]["sea_temp_table"]
    real = {32.6: 19.6, 37.8: 17.6, 43.4: 14.8, 48.4: 11.7, 51.9: 10.9, 58.2: 8.3, 60.4: 8.0}   # Funchal ... Bergen
    for lat, t in real.items():
        assert abs(float(sea_level_temperature_table(np.array(lat), tab)) - t) < 0.5, lat
    lats = np.linspace(14, 22, 9)
    assert np.allclose(sea_level_temperature_table(lats, tab), sea_level_temperature(lats), atol=0.01)
    assert reef.coldest_month_sea is coldest_month_sea                    # coral reads the old sea temperature, untouched


def test_big_massif_is_warmer_than_a_lone_peak_at_the_same_height():
    n, dxc = 160, 512.0
    y, x = np.mgrid[:n, :n] * dxc / 1000.0
    plateau = 1400.0 * np.exp(-(((x - 25) / 14) ** 2 + ((y - 40) / 14) ** 2) ** 2)        # a broad massif
    peak = 1400.0 * np.exp(-(((x - 60) / 2.0) ** 2 + ((y - 40) / 2.0) ** 2))               # a lone steep peak
    me = mass_elevation(plateau + peak, dxc, 1.5, 10.0)
    inner, lone = me[int(40 / 0.512), int(25 / 0.512)], me[int(40 / 0.512), int(60 / 0.512)]
    assert 0.9 < inner <= 1.5 * 1.4 and lone < 0.3 * inner


def _flat_sea(origin, n=200, dx=1000.0):
    h = np.full((n, n), -100.0)
    lat = np.linspace(55, 25, n)[:, None] * np.ones((1, n))
    cfg = _cfg(True)
    return climate(h, dx, lat, coarse=1000, origin=origin, **settings(cfg))[0]


def test_rain_belts_wander_and_are_fixed_to_the_world():
    p = _flat_sea((0.0, 0.0))
    spread = (p.max(1) - p.min(1)) / p.mean(1)
    assert np.median(spread) > 0.05                                       # no longer latitude alone along a row
    q = _flat_sea((50000.0, 0.0))                                         # the same sea seen 50 km further east
    assert np.allclose(p[:, 50:], q[:, :-50], rtol=0.02)


def test_inland_drying_and_the_floor_rising_with_ground():
    n, dx = 200, 1000.0
    lat = np.full((n, n), 50.0)
    h = np.full((n, n), -100.0)
    h[40:160, 40:160] = 50.0                                              # a flat land 120 km across
    cfg = _cfg(True)
    p = climate(h, dx, lat, coarse=1000, origin=(0.0, 0.0), **{**settings(cfg), "belt_wobble_deg": 0.0})[0]   # the wander aside
    row = p[100, 40:160]
    assert row[10] > row[60] > row[110]                                   # wind from the north-west: drier the further inland
    # a lee basin: a long ridge to the west, low ground and a plateau behind it
    h = np.full((n, n), -100.0)
    h[20:180, 20:180] = 100.0
    h[20:180, 40:50] = 1500.0
    h[100:180, 120:180] = 900.0
    p = climate(h, dx, lat, coarse=1000, origin=(0.0, 0.0), **settings(cfg))[0]
    cfg_off = _cfg(False)
    q = climate(h, dx, lat, coarse=1000, **settings(cfg_off))[0]
    low, high = p[130, 100], p[140, 150]
    assert high > 1.3 * low                                               # the plateau in the lee is wetter than the low basin
    assert q[140, 150] < 1.15 * q[130, 100] or high / low > q[140, 150] / q[130, 100]


def test_switched_off_the_seasons_config_is_exactly_the_file(monkeypatch):
    import yaml
    from sim import veg
    monkeypatch.setenv("VANDIR_SET", "climate_proposal.enabled=false")   # the switch is on in the file since 18 December 2026
    assert veg.load_cfg() == yaml.safe_load(veg.CONFIG.read_text())
    monkeypatch.setenv("VANDIR_SET", "climate_proposal.enabled=true")
    on = veg.load_cfg()
    assert on["large"]["wide_km"] > 0 and on["seasons"]["swing"]["island_cut"] > 0
    assert on["communities"] == yaml.safe_load(veg.CONFIG.read_text())["communities"]   # no plant threshold is touched


def test_island_rule_keeps_the_continent_continental():
    from sim import climate_fine as cf
    n, dc = 240, 512.0
    oc = np.ones((n, n), np.float32)
    oc[20:120, 20:120] = 0.0                                              # a continent of about 2,600 km2 ... too small: make it big
    oc[20:200, 20:130] = 0.0                                              # about 5,200 km2
    oc[150:200, 170:220] = 0.0                                            # an island of about 650 km2
    isl = cf.island_index(oc, dc, {"wide_km": 15, "island_sea": [0.3, 0.65], "island_km2": [3000, 1500]})
    assert isl[110, 75] < 0.05 and isl[110, 22] < 0.05                    # the continent, inland and on its coast
    assert isl[175, 172] > 0.5                                            # the island's coast
    v = {"cont": np.array([0.6, 0.6], np.float32), "island": np.array([0.0, 1.0], np.float32)}
    a_off = cf.half_swing(np.array([40.0, 40.0]), v["cont"])
    cut = v["cont"] * (1 - 0.8 * v["island"])
    a_on = cf.half_swing(np.array([40.0, 40.0]), cut)
    assert a_on[0] == a_off[0] and a_on[1] < a_off[1] - 2.0
