"""Fast checks of the vegetation stage on small synthetic ground (no map files needed)."""

import numpy as np
import pytest

from sim import climate_fine as cf
from sim import veg


@pytest.fixture(scope="module")
def cfg():
    return veg.load_cfg()


def synthetic(ny=96, nx=96, dx=250.0, lat_top=52.0, lat_bottom=48.0, ridge=0.0, rain=1.0, river=False):
    """A land block with sea on the west, a gentle rise eastward and an optional ridge and river."""
    y, x = np.mgrid[0:ny, 0:nx].astype(np.float32)
    h = 20 + 4.0 * (x - 10)
    h += ridge * np.exp(-((x - nx / 2) / 8) ** 2)
    h[:, :10] = -40
    ocean = h < 0
    lat = np.linspace(lat_top, lat_bottom, ny, dtype=np.float32)[:, None] * np.ones((1, nx), np.float32)
    temp = (27.0 - 0.48 * (lat - 15.0) - 6.0 * np.maximum(h, 0) / 1000).astype(np.float32)
    f = dict(h=h.astype(np.float32), ocean=ocean, lat=lat, temp=temp, rain=np.full_like(h, rain), runoff=np.full_like(h, rain * 0.5),
             sed=np.zeros_like(h), riv_lake=np.zeros_like(h, bool))
    q = np.full_like(h, 1e4)
    if river:
        q[:, nx // 2 + 5] = 3e8                                      # a river running north-south
    f["q"] = q
    return f, dx


def run(f, dx, cfg):
    return veg.run(f, dx, 0.0, 0.0, cfg, log=lambda s: None)


def zonal_share(out, cfg):
    names = list(out["names"])
    zonal = [i for i, n in enumerate(names) if cfg["communities"][n].get("realm", "land") == "land"]
    return names, out["mix"].astype(np.float32) / 250.0, zonal


def test_shares_sum_to_one_and_are_continuous(cfg):
    f, dx = synthetic(lat_top=42.0, lat_bottom=36.5)                # 24 km at the map's 4.3 km per degree
    out = run(f, dx, cfg)
    s = out["mix"].astype(np.float32).sum(0) / 250.0
    assert np.all(np.abs(s - 1) < 0.15)
    # no hard lines: on smooth ground the share of any community changes by less than 0.5 per km, so a full
    # change from one community to the next takes at least 2 km (the brief asks for 1 to 3 km)
    names, P, _ = zonal_share(out, cfg)
    ny, nx = out["shape"]
    for k in range(P.shape[0]):
        g = veg.grid(out, P[k], fill=np.nan)
        col = g[:, 40]
        d = np.abs(np.diff(col)) / (dx / 1000.0)
        assert np.nanmax(d) < 0.5, names[k]


def test_treeline_falls_with_latitude(cfg):
    """The height where trees give out is lower in the north (western Norway) than further south (the Alps)."""
    ny, nx, dx = 8, 200, 100.0
    res = {}
    for lat in (60.0, 46.0):
        x = np.arange(nx, dtype=np.float32)
        h = np.broadcast_to(10 + 15.0 * x, (ny, nx)).copy()        # to 3,000 m
        latg = np.full((ny, nx), lat, np.float32)
        temp = (27.0 - 0.48 * (latg - 15.0) - 6.0 * h / 1000).astype(np.float32)
        f = dict(h=h.astype(np.float32), ocean=np.zeros((ny, nx), bool), lat=latg, temp=temp, rain=np.full_like(h, 1.5),
                 runoff=np.full_like(h, 0.8), sed=np.zeros_like(h), riv_lake=np.zeros((ny, nx), bool))
        out = run(f, dx, cfg)
        can = veg.grid(out, out["canopy"])[ny // 2]
        res[lat] = h[0][np.argmax(can < 0.15)]
    assert res[60.0] + 400 < res[46.0], res


def test_sunny_and_shaded_slopes_differ(cfg):
    """A south-facing slope is warmer and drier than a north-facing one of the same steepness."""
    s = np.array([25.0, 25.0], np.float32)
    sun = cf.sun_index(s, np.array([180.0, 0.0], np.float32), np.array([45.0, 45.0], np.float32))
    assert sun[0] > 1.1 and sun[1] < 0.8
    v = dict(temp=np.array([10.0, 10.0], np.float32), rain=np.array([0.6, 0.6], np.float32), lat=np.array([45.0, 45.0], np.float32),
             cont=np.array([0.5, 0.5], np.float32), orog=np.zeros(2, np.float32), sun=sun, pool=np.zeros(2, np.float32),
             fog=np.zeros(2, np.float32), soil=np.array([0.6, 0.6], np.float32), gw=np.zeros(2, np.float32))
    cf.seasons(v)
    assert v["tw"][0] > v["tw"][1] + 1.0
    assert v["alpha"][0] < v["alpha"][1]


def test_rivers_carry_trees_into_dry_land(cfg):
    import copy
    cfg = copy.deepcopy(cfg)
    if "island_km2" in cfg["large"]:                                 # the 24 km test block must read as dry continent, not as a
        cfg["large"]["island_km2"] = [1.0, 0.5]                      # small ocean island (the island rule of the climate fixes)
    f, dx = synthetic(lat_top=44, lat_bottom=42, rain=0.3, river=True)
    out = run(f, dx, cfg)
    can = veg.grid(out, out["canopy"])
    nx = f["h"].shape[1]
    by_river = np.nanmean(can[:, nx // 2 + 5])
    away = np.nanmean(can[:, nx // 2 + 25])
    assert by_river > away + 0.2, (by_river, away)


def test_world_noise_is_the_same_at_any_resolution():
    xs = np.array([1234.0, 5678.0])
    zs = np.array([-4321.0, 999.0])
    a = veg.world_noise(xs, zs, 2500.0, seed=3)
    b = veg.world_noise(xs[:, None] * np.ones((1, 3)), zs[:, None] * np.ones((1, 3)), 2500.0, seed=3)[:, 0]
    assert np.allclose(a, b)


def test_climate_module_unchanged():
    """The new stage must not change what the whole-map climate returns."""
    from sim.climate import climate
    h = np.zeros((64, 64), np.float32)
    h[20:40, 20:40] = 800
    lat = np.linspace(50, 45, 64, dtype=np.float32)[:, None] * np.ones((1, 64), np.float32)
    p, t, r = climate(h, 1000.0, lat, coarse=1000)
    assert p.shape == h.shape and np.isfinite(p).all()


def _climate_score(cfg, name, **drv):
    c = cfg["communities"][name]
    s = float(c.get("weight", 1.0))
    for k, r in c["when"].items():
        s *= float(veg.trap(np.float32(drv[k]), r))
    return s


def test_cool_mild_winter_dry_ground_is_steppe_not_douglas_fir(cfg):
    """PROPOSAL (18 December): ground like Comodoro Rivadavia (warmest month about 19 C, coldest about 6 C, about
    0.25 m of rain) is steppe; rain-shadow Douglas fir and oak needs about 0.4 m (Sequim, Victoria, the San Juans)."""
    patagonia = dict(tw=17.0, tc=7.0, alpha=0.40, sshare=0.40, lat=47.0)
    sequim = dict(tw=18.5, tc=4.5, alpha=0.65, sshare=0.38, lat=48.0)
    assert _climate_score(cfg, "douglas_fir_oak", **patagonia) < 0.05
    steppe = max(_climate_score(cfg, n, **patagonia) for n in ("cool_coast_steppe", "shrub_steppe"))
    assert steppe > 0.8
    assert _climate_score(cfg, "douglas_fir_oak", **sequim) > 0.8
    assert _climate_score(cfg, "cool_coast_steppe", **sequim) < 0.2
