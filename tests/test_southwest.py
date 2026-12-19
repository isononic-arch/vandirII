"""South-west 8 m steps (PROPOSAL): the salt-lake water balance and the lava-age helpers on small synthetic ground."""
import numpy as np

from sim import lava_age, saltlake


def bowl(n=101, dx=8.0, depth=30.0):
    yy, xx = np.mgrid[:n, :n]
    r = np.hypot(yy - n // 2, xx - n // 2) * dx
    return 300.0 + depth * np.clip(r / (n * dx / 2), 0, 1.2) ** 2 - depth


def test_level_balances_inflow():
    h = bowl()
    dx = 8.0
    basin = h < 300.0 + 0.3
    deep = np.unravel_index(np.argmin(h), h.shape)
    net = 1.0
    for V in (2e4, 8e4, 1.5e5):
        z = saltlake.level_for(h, basin, deep, V, net, dx, 300.0)
        a = saltlake.pool(h, basin, deep, z).sum() * dx * dx
        assert abs(a * net - V) / V < 0.05
    # more water than the full hollow can lose: it stands at its spill level
    full = basin.sum() * dx * dx
    assert saltlake.level_for(h, basin, deep, 2 * full, net, dx, 300.0) == 300.0


def test_bench_is_monotone():
    h = np.linspace(290, 320, 400)[None, :].repeat(3, 0)
    c = dict(bench_below_m=2.0, bench_above_m=1.0, bench_squash=0.25, riser_m=2.5)
    out = saltlake.bench(h, np.ones_like(h, bool), 305.0, c)
    assert np.all(np.diff(out[1]) >= -1e-9)                       # never makes a new hollow
    assert np.allclose(out[:, :50], h[:, :50]) and np.allclose(out[:, -50:], h[:, -50:])


def test_trace_runs_downhill():
    h = bowl()
    p = lava_age.trace(h, 20, 20, 500, 8.0)
    z = h[p[:, 0], p[:, 1]]
    assert len(p) > 10 and np.all(np.diff(z) <= 0)


def test_cold_current_same_in_crop_overlap():
    """The tile chain hands every crop the cold-current field cut from one field over the whole work area
    (sim/tile_chain.py coast_pre -> pre_cold, read by sim/veg.py), so two overlapping crops agree in their overlap.
    Worked out per crop, the nearest-shore step and the blur saw different coasts and drew seams (19 December)."""
    from sim import climate_fine as cf
    from sim.tile_chain import coast_pre                           # noqa: F401  (the hook exists)
    dx, x0, z0 = 64.0, -90000.0, 20000.0
    ny, nx = 160, 200
    ocean = np.zeros((ny, nx), bool)
    ocean[:, :60] = True                                            # sea to the west, a ragged coast
    ocean[np.arange(ny), 60 + (10 * np.sin(np.arange(ny) / 7)).astype(int)] = True
    cfg = dict(path_km=[[-88, 20], [-86, 30]], band_km=4, taper_km=2, reach_km=3, blur_km=1.5)
    full = cf.cold_current(ocean, dx, x0, z0, cfg)
    a, b = full[:, :130], full[:, 70:]                             # two crops cut from the one field
    assert np.array_equal(a[:, 70:], b[:, :60])
    per_crop = cf.cold_current(ocean[:, 70:], dx, x0 + 70 * dx, z0, cfg)
    assert full.max() > 0.1 and not np.allclose(per_crop, b, atol=1e-3)   # worked out per crop it differs: the old seam


def test_pinnacle_stamp_joint_sets():
    """Round 4 stamp: the main set's corridors are found everywhere (finite distances), the cross set starts and stops,
    and heights stay between the corridor floor and the plateau top."""
    import numpy as np
    from sim.pinnacles import joint_set, stamp_1m
    yy, xx = np.mgrid[:120, :120].astype(float)
    X, Y = -57000 + xx, 102000 + yy
    d1, _, _ = joint_set(X, Y, 28.0, 6.0, 0.75, 1, (1.0, 0.9, 0.5, 7.5))
    assert np.isfinite(d1).all() and 0.03 < (d1 < 0).mean() < 0.6
    d2, _, _ = joint_set(X, Y, 98.0, 18.0, 0.5, 2, (0.6, 0.6, 0.4, 3.0), seg_m=15.0, seg_keep=0.35)
    assert (~np.isfinite(d2)).any() or (d2 > 20).any()
    z = stamp_1m(-57000, 102000, 120, 30.0, 6.0, {})
    assert z.max() <= 0.01 and z.min() >= -30.0 * 1.01 and z.std() > 3


def test_blur_to_keeps_mean():
    import numpy as np
    from studies.southwest.south import blur_to
    h = np.random.default_rng(0).normal(size=(200, 200)).cumsum(0)
    b = blur_to(h, 8, 46.0)
    assert b.shape == h.shape and abs(b.mean() - h.mean()) < 0.5 and b.std() <= h.std()


def test_gullies_run_to_the_sea():
    """Round 5 gullies: on an old tilted plane they reach the sea (none ends mid-slope) and none forms on fresh lava."""
    import numpy as np
    import yaml
    from pathlib import Path
    from sim.gullies import carve
    c = dict(yaml.safe_load((Path(__file__).resolve().parents[1] / "config" / "southwest.yaml").read_text())["gullies"])
    c["mfd_iters"] = 200
    ny, nx = 160, 120
    h = np.linspace(200.0, 0.0, ny)[:, None] + np.zeros((ny, nx))
    sea = np.zeros((ny, nx), bool)
    sea[-6:] = True
    none = np.zeros_like(sea)
    cut_old, _, _ = carve(h, np.full(h.shape, 800.0), sea, none, 8, c)
    assert cut_old[-10, 10:-10].max() > 1.0                      # deep gullies at the shore
    assert (cut_old[-10] > 0.5).sum() >= (cut_old[60] > 0.5).sum() * 0.5   # they carry on downslope, not die out
    cut_new, _, _ = carve(h, np.full(h.shape, 0.5), sea, none, 8, c)
    assert cut_new.max() < 0.1


def test_lobe_walk_follows_the_true_fall_line():
    """Round 5b: a lobe on a plane dipping 30 degrees off the grid runs at about 30 degrees, not along grid lines."""
    import numpy as np
    from sim.lobes import walk
    yy, xx = np.mgrid[:300, :300].astype(float)
    a = np.radians(30.0)
    surf = -(yy * np.cos(a) + xx * np.sin(a))                     # falls towards +rows, 30 degrees towards +cols
    p = walk(surf, 20, 20, 200, np.random.default_rng(0), wobble_deg=0.0)
    d = p[-1] - p[0]
    assert len(p) > 150 and abs(np.degrees(np.arctan2(d[1], d[0])) - 30.0) < 3.0


def test_pinnacle_stamp_agrees_across_blocks():
    """The block writer stamps block by block in world metres: two neighbouring 64 m stamps must match the same 128 m
    stamp where they overlap, so no seam shows between blocks."""
    import numpy as np
    from sim.pinnacles import stamp_1m
    big = stamp_1m(-57000, 102000, 128, 30.0, 6.0, {})
    left = stamp_1m(-57000, 102000, 64, 30.0, 6.0, {})
    right = stamp_1m(-56936, 102000, 64, 30.0, 6.0, {})
    inner = slice(0, 64)
    assert np.abs(big[inner, 0:64] - left).max() < 0.5
    assert np.abs(big[inner, 64:128] - right).max() < 0.5
