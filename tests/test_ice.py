"""Fast checks of the ice-age step (sim/ice.py) on small synthetic ground."""
import numpy as np

from sim.ice import Params, carve

DX = 64.0


def valley(n=96, depth=600.0, top=1800.0):
    """A V-shaped valley running south to a sea at the south edge, with a sea margin all round."""
    y, x = np.mgrid[:n, :n].astype(float)
    h = top - 12.0 * y + depth * (np.abs(x - n / 2) / (n / 2)) - depth
    h = np.minimum(h, top)
    edge = np.minimum.reduce([y, x, n - 1 - x, n - 1 - y])
    return np.where(edge < 4, -50.0, h)


def fast():
    return Params(years=10e3, update_yr=2500.0, spinup=2, stages=((1.0, 1.0, -120.0),))


def test_no_ice_on_warm_ground():
    h = valley()
    out = carve(h, np.full(h.shape, 1.0), np.full(h.shape, 25.0), DX, fast())
    assert out["ice_max"].max() == 0
    assert np.array_equal(out["bed"], h.astype(np.float32))


def slope_valley(n=96, depth=500.0):
    """A V valley falling south from high ground to a sea along the south edge only."""
    y, x = np.mgrid[:n, :n].astype(float)
    h = 1600 - 18.0 * y + depth * np.abs(x - n / 2) / (n / 2)
    return np.where(y > n - 8, -80.0, h)


def tuned(**kw):
    """The tuned values from config/planet.yaml, on a short single-stage ice age."""
    from sim.ice import params_from
    from sim.tectonics import load_config
    return params_from({**load_config()["ice"], "spinup": 2, "stages": [[1.0, 1.0, -120.0]], **kw})


def test_valley_floor_is_cut_down():
    h = slope_valley()
    out = carve(h, np.full(h.shape, 6.0), np.full(h.shape, -2.0) - 0.006 * h, DX, tuned())
    assert out["ice_max"].max() > 50
    for row in (40, 56, 72):
        assert out["bed"][row, 8:-8].min() < h[row, 8:-8].min() - 50      # a trough cut well below the river valley


def test_carving_never_raises_bedrock_and_is_deterministic():
    h = valley()
    rain, temp = np.full(h.shape, 2.5), np.full(h.shape, 2.0) - 0.006 * h
    a = carve(h, rain, temp, DX, fast(), origin=(-64000.0, -32000.0))
    b = carve(h, rain, temp, DX, fast(), origin=(-64000.0, -32000.0))
    assert (a["bed"] <= h + 1e-3).all()
    assert (a["till"] >= 0).all()
    for k in ("h", "bed", "till", "ice_max"):
        assert np.array_equal(a[k], b[k])


def test_trunk_gate_spares_slow_ice():
    # with a high trunk threshold only the fastest ice erodes, so much less rock goes (Sugden 1978)
    h = slope_valley()
    rain, temp = np.full(h.shape, 6.0), np.full(h.shape, -2.0) - 0.006 * h
    inner = np.s_[8:-10, 8:-8]
    free = (h - carve(h, rain, temp, DX, tuned(trunk_power=0.0))["bed"])[inner].sum()
    gated = (h - carve(h, rain, temp, DX, tuned(trunk_power=50.0))["bed"])[inner].sum()
    assert free > 0
    assert gated < 0.5 * free


def test_planet_wrapper_and_config():
    # carve_planet leaves ground south of the ice line untouched and reads every tunable from config/planet.yaml
    from sim import ice
    from sim.tectonics import load_config
    cfg = load_config()
    par = ice.params_from(cfg["ice"])
    assert par.compression == cfg["ice"]["compression"] and par.trunk_power == cfg["ice"]["trunk_power"]
    assert set(cfg["ice"]) - set(Params.__dataclass_fields__) <= {"north_of_deg", "margin_km", "enabled", "unit_erod"}
    h = valley()
    n = h.shape[0]
    lat = np.repeat(np.linspace(46.0, 40.0, n)[:, None], n, 1)          # top half north of 43 N
    units = np.full(h.shape, list(cfg["rock"]["units"]).index("gneiss"))
    cfg = {**cfg, "ice": {**cfg["ice"], "years": 10e3, "update_yr": 2500.0, "spinup": 2, "stages": [[1.0, 1.0, -120.0]],
                          "margin_km": 0.64}}
    d = dict(h=h, sed=np.zeros(h.shape, np.float32), rain=np.full(h.shape, 3.0), temp=np.full(h.shape, -4.0) - 0.006 * h,
             lat=lat, units=units, dx=DX, x0=0.0, z0=0.0)
    g = ice.carve_planet(d, cfg)
    south = lat.min(1) < 43.0 - 0.1
    rows = np.nonzero(south)[0]
    assert g["h"].shape == h.shape
    assert np.array_equal(g["h"][rows[10]:], h[rows[10]:].astype(np.float32))   # beyond the margin nothing changes
    assert g["ice_max"].max() > 0


def test_shallow_hollows_fill_instead_of_holding_lakes():
    h = slope_valley()
    rain, temp = np.full(h.shape, 6.0), np.full(h.shape, -2.0) - 0.006 * h
    out = carve(h, rain, temp, DX, tuned(lake_keep_m=1e4))
    assert not out["lakes"].any()
    kept = carve(h, rain, temp, DX, tuned(lake_keep_m=0.0))
    assert np.isnan(kept["lake_level"][~kept["lakes"]]).all()


def test_shore_sort_leaves_ice_carved_ground():
    # a one-cell skerry of till: sorted away as a sand islet unless the ice made it
    from sim.planet import shore_sort
    h = np.full((40, 40), -5.0)
    h[20, 20] = 2.0
    sed = np.where(h > 0, 3.0, 0.0).astype(np.float32)
    a, sa = h.copy(), sed.copy()
    shore_sort(a, sa, 64.0)
    b, sb = h.copy(), sed.copy()
    shore_sort(b, sb, 64.0, keep=np.ones(h.shape, bool))
    assert a[20, 20] < 0 and b[20, 20] == 2.0
