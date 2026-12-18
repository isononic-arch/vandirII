"""The wiring between the soil, coast and vegetation stages (sim/chain.py), on small made-up ground.

Each stage must use the other's field when it is given and its own stand-in when it is not; shares still sum to one;
and the wiring must not bring in hard lines."""

import numpy as np
import pytest
import yaml

from sim import coast as C
from sim import soil as SO
from sim import veg as VG

N, DX = 64, 64.0


def soil_world(rain=1.2, temp=10.0, lat=50.0):
    """Sea in the west (0 to 3 m deep near the shore), a gentle shale plain rising east."""
    names = list(yaml.safe_load(SO.PLANET.read_text())["rock"]["units"])
    x = (np.arange(N) - 12) * DX
    h = np.tile(np.where(x < 0, x / 200.0, 0.5 + x * 0.01), (N, 1)).astype(np.float32)
    ocean = h <= 0
    f = dict(h=h, ocean=ocean, units=np.full(h.shape, names.index("shale"), np.uint8),
             rain=np.full(h.shape, rain, np.float32), temp=np.full(h.shape, temp, np.float32),
             runoff=np.full(h.shape, rain * 0.6, np.float32), q=np.full(h.shape, 0.6 * DX * DX, np.float32),
             lat=np.full(h.shape, lat, np.float32), dx=DX, x0=0, z0=0, ice_max=np.zeros(h.shape, np.float32),
             land_id=np.zeros(h.shape, np.uint8), lands=np.array(["test"]))
    return f


def coast_for(f, kind="sand_beach", share_ramp=False, width=150.0):
    """A coast-stage result for soil_world: one coast type on the shore band (optionally ramping north to south)."""
    h, ocean = f["h"], f["ocean"]
    from scipy import ndimage as ndi
    dl = ndi.distance_transform_edt(ocean) * DX
    ds = ndi.distance_transform_edt(~ocean) * DX
    shore = np.where(ocean, dl <= 200 + 32, ds <= 200 + 32)
    shares = np.zeros((len(C.CLASSES), N, N), np.float32)
    s = np.linspace(0.0, 1.0, N)[:, None] * np.ones((1, N)) if share_ramp else np.ones((N, N))
    shares[C.CLASSES.index(kind)] = s
    shares[C.CLASSES.index("rock_shore")] = 1 - s
    shares *= shore
    return dict(shares=np.clip(np.rint(shares * 250), 0, 250).astype(np.uint8), class_names=np.array(C.CLASSES), shore=shore,
                beach_width_m=np.full(h.shape, width, np.float16), tidal_flat_width_m=np.full(h.shape, 800, np.float16),
                dune=np.zeros(h.shape, np.uint8), raised_beach=np.zeros(h.shape, np.uint8),
                tide_range_spring=np.full(h.shape, 4.0, np.float32), tide_high_water=np.full(h.shape, 2.0, np.float32),
                exposure=np.where(shore, 200, 0).astype(np.uint8), tide_scour=np.zeros(h.shape, np.float32))


def share(out, name):
    names = [str(v) for v in out["class_names"]]
    return out["shares"][names.index(name)].astype(np.float32) / 250.0


@pytest.fixture(scope="module")
def scfg():
    return SO.load_config()


# ---------------------------------------------------------------- soil reads coast
def test_soil_takes_beaches_from_the_coast_stage_when_given(scfg):
    f = soil_world()
    alone = SO.build(f, scfg)
    wired = SO.build(f, scfg, coast=coast_for(f, "sand_beach", width=150.0))
    first = (~f["ocean"]) & np.roll(f["ocean"], 1, axis=1)               # the first land column
    # the coast stage's beach: 0.6 x 150 m = 90 m above the tide line, so most of the first 64 m cell and some of the next
    assert share(wired, "beach_sand")[first].mean() > 0.8
    second = np.roll(first, 1, axis=1)
    assert 0.2 < share(wired, "beach_sand")[second].mean() < 0.6
    # without the coast stage: the stand-in rule, and none of the coast-only materials
    for k in ("shingle", "tidal_mud", "salt_marsh_mud", "raised_beach"):
        assert share(alone, k).max() == 0
    assert share(alone, "beach_sand")[first].mean() != pytest.approx(share(wired, "beach_sand")[first].mean(), abs=0.05)


def test_soil_lays_marsh_and_flats_and_classes_the_foreshore(scfg):
    f = soil_world()
    out = SO.build(f, scfg, coast=coast_for(f, "salt_marsh"))
    fore = out["foreshore"] > 50
    assert fore.any() and (~fore | f["ocean"]).all()                     # only sea cells shallower than the low-tide line
    assert (out["dominant"][fore] != 255).all()
    mud = share(out, "salt_marsh_mud") + share(out, "tidal_mud")
    assert mud[fore].mean() > 0.9
    land_edge = (~f["ocean"]) & np.roll(f["ocean"], 1, axis=1)
    assert share(out, "salt_marsh_mud")[land_edge].mean() > 0.5
    assert (out["capability"][fore] == 0).all()                         # the foreshore is water for farming


def test_soil_shares_sum_to_one_with_the_coast(scfg):
    f = soil_world()
    out = SO.build(f, scfg, coast=coast_for(f, "tidal_flat", share_ramp=True))
    tot = out["shares"].astype(np.float32).sum(0) / 250.0
    worked = out["dominant"] != 255
    assert np.allclose(tot[worked], 1.0, atol=0.03)
    assert np.all(tot[~worked] == 0)


def test_coast_wiring_adds_no_hard_lines(scfg):
    """A coast type ramping smoothly along the shore gives materials that change smoothly along it too."""
    f = soil_world()
    out = SO.build(f, scfg, coast=coast_for(f, "sand_beach", share_ramp=True))
    b = share(out, "beach_sand")
    first = np.flatnonzero(((~f["ocean"]) & np.roll(f["ocean"], 1, axis=1))[0])[0]
    along = b[:, first]
    assert np.abs(np.diff(along)).max() < 0.08
    assert along[-1] > along[0] + 0.5


# ---------------------------------------------------------------- coast: mangrove by the coldest month
def test_mangrove_follows_the_coldest_month_sea_not_the_yearly_mean():
    import tests.test_coast as TC
    fields, tides, X, Z, bay = TC.scene(64.0)
    ib, im, iw = C.CLASSES.index("salt_marsh"), C.CLASSES.index("mangrove"), C.CLASSES.index("tidal_flat")

    def run(sea_tc, temp):
        F = dict(fields, sea_tc=np.full(fields["h"].shape, sea_tc, np.float32), temp=np.full(fields["h"].shape, temp, np.float32))
        R = C.run(F, 64.0, 0.0, 0.0, tides=tides, log=lambda *a: None)
        m = R["shore"] & (X > 5500)
        return R["shares"][im][m].mean(), R["shares"][ib][m].mean()

    warm_sea = run(22.0, 15.0)
    cold_sea = run(13.0, 15.0)
    assert warm_sea[0] > 0.2 and warm_sea[1] < 0.02                     # warm winter sea: mangrove, no marsh
    assert cold_sea[0] < 0.01 and cold_sea[1] > 0.2                     # cold winter sea: marsh, whatever the yearly mean
    assert run(22.0, 26.0)[0] == pytest.approx(warm_sea[0], abs=1e-6)   # the yearly mean no longer matters


# ---------------------------------------------------------------- vegetation reads soil and coast
@pytest.fixture(scope="module")
def vcfg():
    return VG.load_cfg()


def veg_world():
    import tests.test_veg as TV
    f, dx = TV.synthetic(ny=48, nx=48, lat_top=56.0, lat_bottom=55.0, rain=1.6)
    f["h"] = np.where(f["ocean"], -12.0, f["h"]).astype(np.float32)        # shallow enough for kelp and seagrass
    return f, dx


def soil_like(f, blanket=0.0, soil_m=0.5, ramp=False, sand=40):
    """A soil-stage result for veg_world: residual soil with a share of blanket peat (optionally ramping west to east)."""
    names = [k["name"] for k in SO.load_config()["classes"]]
    shp = f["h"].shape
    land = ~f["ocean"]
    b = (np.linspace(0, blanket, shp[1])[None, :] * np.ones((shp[0], 1))) if ramp else np.full(shp, blanket)
    sh = np.zeros((len(names),) + shp, np.float32)
    sh[names.index("blanket_peat")] = b
    sh[names.index("residual_soil")] = 1 - b
    sh *= land
    u8 = lambda a: np.clip(np.rint(a), 0, 255).astype(np.uint8)
    return dict(shares=np.clip(np.rint(sh * 250), 0, 250).astype(np.uint8), class_names=np.array(names),
                soil_m=np.where(land, soil_m, 0).astype(np.float32), drainage=u8(np.where(land, 30, 0)), sand=u8(np.where(land, sand, 0)),
                silt=u8(np.where(land, 40, 0)), clay=u8(np.where(land, 100 - 40 - sand, 0)), stony=u8(np.where(land, 10, 0)),
                ph=np.where(land, 5.0, np.nan).astype(np.float32), fertility=u8(np.where(land, 50, 0)), foreshore=np.zeros(shp, np.uint8))


def vrun(f, dx, cfg, **kw):
    return VG.run(f, dx, 0.0, 0.0, cfg, log=lambda s: None, **kw)


def mixof(out, name):
    return out["mix"][list(out["names"]).index(name)].astype(np.float32) / 250.0


def test_vegetation_uses_the_soil_when_given(vcfg):
    f, dx = veg_world()
    alone = vrun(f, dx, vcfg)
    wired = vrun(f, dx, vcfg, soil=soil_like(f, blanket=0.7, soil_m=0.12))
    land = wired["v"]["ocean"] < 0.5
    assert np.allclose(wired["v"]["soil"][land], 0.12, atol=1e-5)
    assert not np.allclose(alone["v"]["soil"][land], 0.12, atol=0.05)   # the stand-in depth otherwise
    bog = mixof(wired, "blanket_bog")[land]
    assert bog.min() > 0.65                                              # the soil's blanket peat is blanket bog
    assert abs(mixof(alone, "blanket_bog")[land].mean() - bog.mean()) > 0.1


def test_vegetation_shares_sum_to_one_and_stay_smooth_when_wired(vcfg):
    f, dx = veg_world()
    out = vrun(f, dx, vcfg, soil=soil_like(f, blanket=0.8, ramp=True))
    tot = out["mix"].astype(np.float32).sum(0) / 250.0
    assert np.allclose(tot, 1.0, atol=0.12)                              # uint8 rounding of ~60 shares
    bog = VG.grid(out, mixof(out, "blanket_bog"))
    row = bog[24, 12:]
    assert np.nanmax(np.abs(np.diff(row))) < 0.1                         # follows the soil's smooth ramp, no step


def test_sandy_soil_favours_pine_on_poor_sand(vcfg):
    f, dx = veg_world()
    f = dict(f, rain=np.full_like(f["h"], 0.9))
    loam = vrun(f, dx, vcfg, soil=soil_like(f, sand=35))
    sand = vrun(f, dx, vcfg, soil=soil_like(f, sand=92))
    land = loam["v"]["ocean"] < 0.5
    assert mixof(sand, "pine_heath")[land].mean() > mixof(loam, "pine_heath")[land].mean()
    assert sand["v"]["awc"][land].mean() < loam["v"]["awc"][land].mean()   # sand holds less water


def test_vegetation_takes_exposure_and_sea_bed_from_the_coast(vcfg):
    f, dx = veg_world()
    coast = coast_for_veg(f, exposure=1.0, rocky=True)
    calm = coast_for_veg(f, exposure=0.0, rocky=False)
    a = vrun(f, dx, vcfg, coast=coast)
    b = vrun(f, dx, vcfg, coast=calm)
    alone = vrun(f, dx, vcfg)
    land = a["v"]["ocean"] < 0.5
    sea = ~land
    near = land & (a["v"]["dist_sea"] < 600)
    assert a["v"]["salt"][near].mean() > b["v"]["salt"][near].mean()
    assert a["v"]["loose"][sea].mean() < 0.05 and b["v"]["loose"][sea].mean() > 0.95
    assert "rocky_bed" not in alone["v"]


def coast_for_veg(f, exposure, rocky):
    from scipy import ndimage as ndi
    ocean = f["ocean"]
    d = ndi.distance_transform_edt(ocean) * 250.0
    shore = ocean & (d <= 250)
    shares = np.zeros((len(C.CLASSES),) + ocean.shape, np.uint8)
    shares[C.CLASSES.index("cliff_hard" if rocky else "sand_beach")] = np.where(shore, 250, 0)
    return dict(shore=shore, wave_hs_storm=np.full(ocean.shape, 8.0 * exposure, np.float32), shares=shares,
                class_names=np.array(C.CLASSES), tide_scour=np.zeros(ocean.shape, np.float32))


# ---------------------------------------------------------------- capability reads the water balance
def test_capability_reads_the_water_balance_when_given(scfg):
    f = soil_world(rain=0.5, temp=10.0)
    out = SO.build(f, scfg)
    rain_only = out["capability"].copy()
    land = ~f["ocean"]
    dry = SO.apply_water_balance({k: v for k, v in out.items()}, f, dict(alpha0=np.full(f["h"].shape, 0.3, np.float32),
                                                                       surplus=np.zeros(f["h"].shape, np.float32)))
    wet = SO.apply_water_balance({k: v for k, v in out.items()}, f, dict(alpha0=np.full(f["h"].shape, 0.95, np.float32),
                                                                       surplus=np.full(f["h"].shape, 0.3, np.float32)))
    arable = lambda c: np.isin(c, [1, 2, 3])
    assert arable(wet["capability"][land]).mean() > arable(dry["capability"][land]).mean()
    assert (dry["capability_rain_only"] == rain_only).all()
    nan = SO.apply_water_balance({k: v for k, v in out.items()}, f, dict(alpha0=np.full(f["h"].shape, np.nan, np.float32),
                                                                       surplus=np.full(f["h"].shape, np.nan, np.float32)))
    assert (nan["capability"] == rain_only).all()                        # no vegetation cell: the rain-only judgement stands


# ---------------------------------------------------------------- bare rock in vegetation (PROPOSAL fixes, 18 December)
def with_outcrop(s, bare):
    names = [str(n) for n in s["class_names"]]
    sh = s["shares"].astype(np.float32) / 250.0
    land = sh.sum(0) > 0
    sh[:] = 0
    sh[names.index("bare_rock")] = bare * land
    sh[names.index("residual_soil")] = (1 - bare) * land
    return dict(s, shares=np.clip(np.rint(sh * 250), 0, 250).astype(np.uint8))


def test_partial_outcrop_is_part_crag_part_plants(vcfg):
    """A pixel 40% outcrop is 40% crag and 60% what grows on the thin soil between, never all crag; plants read the
    soil depth of the ground that is not rock."""
    f, dx = veg_world()
    out = vrun(f, dx, vcfg, soil=with_outcrop(soil_like(f, soil_m=0.12), 0.4))
    land = out["v"]["ocean"] < 0.5
    crag = mixof(out, "cliffs_scree")[land]
    assert abs(crag.mean() - 0.4) < 0.05
    assert np.allclose(out["v"]["soil"][land], 0.12 / 0.6, atol=0.01)


def test_thin_soil_favours_heath_and_pine(vcfg):
    f, dx = veg_world()
    deep = vrun(f, dx, vcfg, soil=soil_like(f, soil_m=1.2))
    thin = vrun(f, dx, vcfg, soil=soil_like(f, soil_m=0.12))
    land = deep["v"]["ocean"] < 0.5
    hp = lambda o: (mixof(o, "pine_heath") + mixof(o, "heath_moor"))[land].mean()
    assert hp(thin) > hp(deep)
    assert (thin["canopy"][land] > 0).mean() > 0.9                     # thin soil does not remove the plants
