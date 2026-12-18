"""The soil stage on small made-up landscapes: the rules behave as the causes say they should."""

import numpy as np
import pytest

from sim import soil

N, DX = 96, 64.0


def world(h, units="gneiss", rain=1.0, temp=10.0, ice=0.0, lat=50.0, q=None, riv_class=None):
    import yaml
    names = list(yaml.safe_load(soil.PLANET.read_text())["rock"]["units"])
    h = np.asarray(h, np.float32)
    ocean = h <= 0
    f = dict(h=h, ocean=ocean, units=np.full(h.shape, names.index(units), np.uint8),
             rain=np.broadcast_to(np.float32(rain), h.shape).astype(np.float32),
             temp=np.broadcast_to(np.float32(temp), h.shape).astype(np.float32),
             runoff=np.broadcast_to(np.float32(rain) * 0.6, h.shape).astype(np.float32),
             q=(np.full(h.shape, 0.6 * DX * DX, np.float32) if q is None else q.astype(np.float32)),
             lat=np.full(h.shape, lat, np.float32), dx=DX, x0=0, z0=0,
             ice_max=np.broadcast_to(np.float32(ice), h.shape).astype(np.float32),
             land_id=np.zeros(h.shape, np.uint8), lands=np.array(["test"]))
    if riv_class is not None:
        f["riv_class"] = riv_class
    return f


def plane(gradient):
    x = np.arange(N) * DX
    return np.tile(50.0 + gradient * x, (N, 1))


def share(out, name):
    names = [str(v) for v in out["class_names"]]
    return out["shares"][names.index(name)].astype(np.float32) / 250.0


@pytest.fixture(scope="module")
def cfg():
    return soil.load_config()


def test_steeper_is_thinner(cfg):
    inner = (slice(20, -20), slice(20, -20))
    depth = [np.median(soil.build(world(plane(g)), cfg)["insitu_m"][inner]) for g in (0.02, 0.06, 0.12, 0.2)]
    assert all(a > b for a, b in zip(depth, depth[1:])), depth
    assert depth[0] > 0.8 and depth[-1] < 0.6


def test_hollows_are_deeper_than_ridges(cfg):
    x = np.arange(N) * DX
    h = 300 + 0.1 * x[None, :] + 40 * np.cos(2 * np.pi * np.arange(N)[:, None] * DX / 1600.0)
    out = soil.build(world(np.broadcast_to(h, (N, N))), cfg)
    rows = np.arange(N)
    crest = (rows % 25 == 0)[20:-20]                                     # cos peaks every 25 rows (1,600 m)
    trough = ((rows - 12) % 25 == 0)[20:-20]
    H = out["insitu_m"][20:-20, 20:-20]
    assert H[trough].mean() > H[crest].mean() + 0.2


def test_ice_scoured_hard_rock_is_bare(cfg):
    h = plane(0.05)
    warm = soil.build(world(h, units="north_gneiss", temp=4.0, ice=0.0), cfg)
    iced = soil.build(world(h, units="north_gneiss", temp=4.0, ice=1.0), cfg)
    inner = (slice(20, -20), slice(20, -20))
    assert share(iced, "bare_rock")[inner].mean() > 0.35
    assert iced["soil_m"][inner].mean() < warm["soil_m"][inner].mean()
    assert share(warm, "bare_rock")[inner].mean() < share(iced, "bare_rock")[inner].mean()


def test_floodplains_are_alluvium(cfg):
    h = plane(0.005) + 20 * np.abs(np.arange(N)[:, None] - N // 2) * DX / 1000.0
    q = np.full((N, N), 0.6 * DX * DX, np.float32)
    q[N // 2, :] = 5.0 * soil.SECONDS_PER_YEAR                          # a 5 m3/s river down the middle
    rc = np.zeros((N, N), np.uint8)
    rc[N // 2, :] = 1
    rc[N // 2 - 3:N // 2, :] = 4
    rc[N // 2 + 1:N // 2 + 4, :] = 4
    out = soil.build(world(h, q=q, riv_class=rc), cfg)
    al = sum(share(out, k) for k in ("alluvial_gravel", "alluvial_sand", "alluvial_silt"))
    fp = rc == 4
    assert al[fp].mean() > 0.6
    assert al[:10].mean() < 0.1                                           # the valley side is not


def test_shares_sum_to_one_and_vary_smoothly(cfg):
    yy = np.arange(N)[:, None] / N
    f = world(plane(0.05))
    f["rain"] = np.broadcast_to(0.3 + 2.5 * yy, (N, N)).astype(np.float32)      # dry to wet, north to south
    f["temp"] = np.broadcast_to(4.0 + 18.0 * yy.T, (N, N)).astype(np.float32)   # cold to hot, west to east
    f["runoff"] = (f["rain"] * 0.6).astype(np.float32)
    out = soil.build(f, cfg)
    tot = out["shares"].astype(np.int32).sum(0)[~f["ocean"]]
    assert np.all(np.abs(tot - 250) <= 12)                                # 1/250 rounding, 23 classes
    sh = out["shares"].astype(np.float32) / 250
    inner = (slice(None), slice(4, -4), slice(4, -4))
    for ax in (1, 2):
        step = np.abs(np.diff(sh, axis=ax))[inner].sum(0) / 2
        assert step.max() < 0.12, step.max()


def test_point_report(tmp_path, cfg):
    out = soil.build(world(plane(0.05)), cfg)
    p = tmp_path / "soil_test.npz"
    np.savez(p, **out)
    r = soil.point(3.0, 3.0, p)
    assert set(r) >= {"surface_mix", "soil_depth_m", "texture_pct", "drainage", "capability"}
    assert abs(sum(r["surface_mix"].values()) - 1) < 0.1
