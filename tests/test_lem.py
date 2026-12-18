"""Fast checks on the erosion kernel (sim/lem.c): routing without grid bias, water running downhill, sediment
conserved in a closed basin, low sandy shores, and repeatable runs."""

import numpy as np

from sim.lem import Params, step

DX = 64.0


def cone(n=160, top=900.0):
    y, x = np.mgrid[:n, :n]
    r = np.hypot(x - n / 2 + 0.37, y - n / 2 + 0.21) * DX
    R = 0.42 * n * DX
    return (top * np.clip(1 - r / R, 0, None) ** 1.3 - 40 - 0.05 * np.clip(r - R, 0, None)).astype(np.float64)


def fields(h, k=0.0, sc=9.0, p=1.0):
    f = lambda v: np.full(h.shape, v, np.float32)
    return dict(sed=f(0), wave=f(0), U=f(0), K=f(k), P=f(p), Sc=f(sc), expo=f(0))


def run(h, a, iters=1, dt=1.0, sea=0.0, par=Params(), kept=None):
    return step(h, a["sed"], a["wave"], a["U"], a["K"], a["P"], a["Sc"], a["expo"], DX, iters, dt, sea, par, kept)


def path_share(recv, ocean, q, qmin, steps=12):
    """Share of channel paths whose direction over `steps` links lies within 3 degrees of a grid axis or diagonal."""
    nx = recv.shape[1]
    r = recv.ravel()
    idx = np.flatnonzero(~ocean.ravel() & (q.ravel() >= qmin) & (r >= 0))
    cur = idx.copy()
    for _ in range(steps):
        nxt = r[cur]
        cur = np.where(nxt >= 0, nxt, cur)
    dy, dx = cur // nx - idx // nx, cur % nx - idx % nx
    ok = np.hypot(dx, dy) >= steps * 0.7
    a = np.degrees(np.arctan2(dy[ok], dx[ok])) % 45
    return float((np.minimum(a, 45 - a) <= 3).mean())


def test_cone_drainage_is_not_tied_to_the_grid():
    # On a smooth cone steepest-descent D8 sends about half of all channel paths along the 8 grid directions.
    # Uniform directions would put 13% within 3 degrees of them; raster quantisation adds a little.
    h = cone()
    q, surf, ocean, recv = run(h, fields(h))
    assert path_share(recv, ocean, q, 20 * DX * DX) < 0.25


def test_water_runs_downhill_and_reaches_the_sea():
    h = cone() + np.random.default_rng(0).normal(0, 3, (160, 160))        # rough, with pits that become lakes
    a = fields(h, k=1e-5, sc=0.8)
    q, surf, ocean, recv = run(h, a, iters=4, dt=5000.0, par=Params(kw=4e-3))
    land = ~ocean & (recv >= 0)
    s = surf.ravel()
    assert (s[recv.ravel()[land.ravel()]] < s[land.ravel()]).all()       # every receiver's water surface is lower
    cur = np.flatnonzero(land.ravel())
    for _ in range(4 * h.size):                                           # and every path ends at the sea or the edge
        nxt = recv.ravel()[cur]
        cur = cur[(nxt >= 0) & ~ocean.ravel()[np.maximum(nxt, 0)]]
        if cur.size == 0:
            break
        cur = recv.ravel()[cur]
    assert cur.size == 0


def test_sediment_is_conserved():
    # With no uplift, no creep and all river sediment kept near the mouths, what the island loses the sea floor gains.
    h = cone(120, 1200.0) + np.random.default_rng(1).normal(0, 2, (120, 120))
    a = fields(h, k=2e-5, sc=0.7, p=1.5)
    before = h.sum()
    start = h.copy()
    run(h, a, iters=8, dt=5000.0, par=Params(kd=0.0, kw=0.0, keep=1.0))
    moved = np.abs(h - start).sum() / 2
    assert moved > 0.002 * np.abs(start).sum()                            # a good deal was eroded and laid down
    assert abs(h.sum() - before) < 1e-3 * moved


def test_sandy_sheltered_shore_ends_low():
    # A 10 % slope of loose sand meets a shallow sandy sea floor in a quiet bay, with no rivers. The old wave rule cut
    # it into a cliff whose first land cell stood about 12 m above the sea; waves sorting the sand leave a low beach.
    ny, nx = 60, 90
    x = np.mgrid[:ny, :nx][1]
    h = np.where(x < 45, 0.1 * (45 - x) * DX + 6.0, -2.0 - 0.006 * (x - 45) * DX).astype(np.float64)
    h[:3], h[-3:], h[:, -3:], h[:, :3] = -60, -60, -60, -60
    a = fields(h, k=1e-5, sc=0.6, p=0.0)
    a["sed"][:] = 15.0
    a["expo"][:] = 0.1
    run(h, a, iters=6, dt=2500.0, par=Params(kw=4e-3, kd=0.0))
    sea = h < 0
    shore = (~sea & np.roll(sea, -1, 1))[5:-5, 5:-5]                     # land with sea to its east
    assert np.median(h[5:-5, 5:-5][shore]) < 3.0


def test_same_inputs_give_the_same_land():
    outs = []
    for _ in range(2):
        h = cone(80) + np.random.default_rng(2).normal(0, 1, (80, 80))
        a = fields(h, k=1e-5, sc=0.8)
        a["expo"][:] = 0.5
        run(h, a, iters=3, dt=5000.0, par=Params(kw=4e-3))
        outs.append(h)
    assert np.array_equal(outs[0], outs[1])


def eroding_island(kept, keep=0.3):
    h = cone(120, 1200.0) + np.random.default_rng(1).normal(0, 2, (120, 120))
    a = fields(h, k=2e-5, sc=0.7, p=1.5)
    start = h.copy()
    run(h, a, iters=8, dt=5000.0, par=Params(kd=0.0, kw=0.0, keep=keep), kept=kept)
    return start, h


def test_kept_share_of_one_changes_nothing():
    _, a = eroding_island(None)
    _, b = eroding_island(np.ones((120, 120), np.float32))
    assert np.array_equal(a, b)


def test_coasts_that_keep_more_sand_build_more_sea_floor():
    # A tideless coast (kept share above 1) lays more of its rivers' sand at the mouths than a tidal one (below 1).
    gains = []
    for kept in (0.3, 1.0, 3.0):
        start, h = eroding_island(np.full((120, 120), kept, np.float32))
        sea = start < 0
        gains.append((h - start)[sea].clip(0).sum())
    assert gains[0] < gains[1] < gains[2]


def test_kept_share_never_keeps_more_than_all():
    # keep x kept above 1 is capped at all of it: sediment is still conserved, none is made from nothing.
    start, h = eroding_island(np.full((120, 120), 4.0, np.float32), keep=1.0)
    moved = np.abs(h - start).sum() / 2
    assert moved > 0.002 * np.abs(start).sum()
    assert abs(h.sum() - start.sum()) < 1e-3 * moved


def test_river_boost_grows_downstream_and_leaves_creeks_alone():
    """Life-size rivers: a trunk river's flow is boosted, a headwater creek's is not."""
    n, dx = 96, 256.0
    y, x = np.mgrid[0:n, 0:n]
    make = lambda: ((n - 1 - y) * 2.0 + 0.02 * (x - n / 2) ** 2 + 60.0).astype(np.float64)   # one valley draining to the bottom edge
    flat = lambda v: np.full((n, n), v, np.float32)
    out = {}
    for power in (0.0, 1.0):
        h, sed, wave = make(), flat(0.0), flat(0.0)
        q, _, ocean, _ = step(h, sed, wave, flat(0.0), flat(1e-6), flat(1.0), flat(1.0), flat(0.0), dx, 1, 100.0, 0.0,
                              Params(boost_power=power, boost_from=0.12))
        out[power] = np.where(ocean, 0.0, q)
    creek = out[0.0] < 0.12 * 3.156e7
    assert np.allclose(out[1.0][creek], out[0.0][creek])                 # below the threshold nothing changes
    big = out[0.0] > 1.0 * 3.156e7
    assert big.any() and (out[1.0][big] > 5.0 * out[0.0][big]).all()     # at 1 m3/s the boost is already (1 / 0.12) = 8 times


def test_steep_uplifting_ridge_sheds_its_loose_cover():
    # A ridge rising 1 mm/yr against slope failure. Its flanks stand at the rock's limit (about 39 degrees), and a real
    # slope that steep keeps no more than a few metres of loose cover: what fails falls into the drainage. The old kernel
    # took ground lowered by slope failure for a lake and refilled it in place with its own debris, so the high flanks
    # ended under 100 m or more of "sediment".
    n = 96
    y, x = np.mgrid[:n, :n]
    d = np.minimum(np.abs(x - n / 2 + 0.3), 0.32 * n) * DX                 # a ridge running north-south, sea on both sides
    h = (300.0 - 0.6 * d + 2.0 * np.sin(y * 0.7) + np.random.default_rng(2).normal(0, 1, (n, n))).astype(np.float64)
    h[:, :2] = h[:, -2:] = h[:2, :] = h[-2:, :] = -50.0
    a = fields(h, k=2e-6, sc=0.8, p=1.0)
    a["U"][2:-2, 2:-2] = 1e-3
    run(h, a, iters=40, dt=5000.0, par=Params(kw=0.0))
    gy, gx = np.gradient(h, DX)
    steep = (np.hypot(gx, gy) > np.tan(np.radians(25))) & (h > 0.6 * h.max())
    assert steep.sum() > 50
    assert np.median(a["sed"][steep]) < 3.0
    assert (a["sed"][steep] > 10.0).mean() < 0.05


def test_basin_joined_to_the_sea_by_a_narrow_strait_stays_sea():
    # A drowned basin 2 km across behind a strait 128 m wide, with hills shedding sand into it. The delta walker used to
    # build dry land across the strait in the first step; the basin then counted as a lake, and a lake keeps all its
    # river's sand, so it filled to the brim (New Vanton's harbour silted shut this way). The tide keeps a strait open:
    # the basin stays sea and keeps only the mouth's share of the sand.
    n = 120
    y, x = np.mgrid[:n, :n]
    h = np.full((n, n), -40.0)
    land = x > 30
    h[land] = 60.0 + 0.4 * (x[land] - 30)
    basin = (x > 40) & (x < 70) & (y > 40) & (y < 80)
    h[basin] = -15.0
    strait = (y >= 59) & (y <= 60) & (x > 30) & (x <= 40)
    h[strait] = -6.0
    a = fields(h, k=2e-5, sc=0.8, p=1.0)
    a["P"][land & ~basin] = 3.0
    for _ in range(20):
        q, surf, ocean, recv = run(h, a, iters=1, dt=2000.0, par=Params(kw=0.0, keep=0.1))
    assert ocean[basin].mean() > 0.8
    assert np.median(h[basin]) < -10.0


def test_small_river_keeps_a_drowned_valley_through_the_sea_level_cycle():
    # A valley 1 km wide cut to 25 m below today's sea at the coast, in hills that are still rising and shed sand. Run
    # through the configured swing of sea level, it must end as a ria: the sea reaches more than 6 km up it, and its
    # floor near the mouth stays more than 10 m deep (the Dart, the Fal and the rias of Galicia). The old cycle kept 0.15
    # of every river's sand at its mouth through 150,000 years of lumped high stands and buried the valley.
    from sim.tectonics import load_config
    rows = load_config()["run"]["sea_cycle"]
    ny, nx = 90, 200
    y, x = np.mgrid[:ny, :nx].astype(float)
    xs = (x - 40) * DX                                                  # m inland of today's coast
    h = np.where(xs < 0, -20 + xs * 0.012, 70 + 0.004 * xs) + np.random.default_rng(1).normal(0, 0.5, (ny, nx))
    axis = np.abs(y - 45.3) * DX
    valley = (axis < 500) & (xs > -3000)
    h = np.where(valley, np.minimum(h, -25 + 0.0025 * np.clip(xs, 0, None) + axis * 0.01), h)
    h[:, :2] = h[:, -2:] = h[:2, :] = h[-2:, :] = -150
    h = h.astype(np.float64)
    a = fields(h, k=2e-5, sc=0.8, p=3.0)
    a["U"][(xs > 1000) & (axis > 800)] = 1e-3
    for sea, dt, n, waves, keep in rows:
        run(h, a, iters=n, dt=dt, sea=float(sea), par=Params(kw=Params().kw if waves else 0.0, keep=keep))
    line = valley & (axis < 2 * DX)
    assert np.median(h[line & (xs > 500) & (xs < 4000)]) < -10.0
    assert (h[line & (xs > 0)] < -2).sum() * DX / 3 > 6000
