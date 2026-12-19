"""Fast checks of the 8 m coast pass (sim/coast_fine.py) on a small synthetic coast."""
import numpy as np

from sim import coast as CO
from sim import coast_fine as CF


def _coast(n=240, dx=8.0):
    """A straight west-facing coast: sea in the west third, a gentle beach plain in the south half, a high hard
    plateau in the north half (cliffs), shallow sea in front."""
    y, x = np.mgrid[0:n, 0:n].astype(np.float32)
    shore = n / 3
    h = (x - shore) * dx * 0.01                      # 1 % beach slope inland, 1 % down to sea
    north = y < n / 2
    h = np.where(north & (x >= shore), 20 + (x - shore) * dx * 0.05, h)
    h = np.where(x < shore, -(shore - x) * dx * 0.01 - 0.2, h).astype(np.float32)
    names, _, _ = CO.unit_table()
    units = np.where(north, names.index("basalt"), names.index("shale")).astype(np.uint8)
    T = dict(h=h, ocean=h < 0, units=units, sed=np.where(north, 0.1, 3.0).astype(np.float32),
             q=np.zeros_like(h), lat=np.full_like(h, 49.0), rain=np.full_like(h, 2.0), dx=dx, x0=-80000.0, z0=-30000.0,
             ocean64=h < 0, h64=h.copy())
    return T


def _waves(T, power=30.0, hs=1.8):
    z = np.zeros(T["h"].shape, np.float32)
    return dict(hs_mean=z + hs, hs_storm=z + 6.0, power_kw=z + power, drift_m3yr=z, drift_e=z, drift_s=z + 0.0,
                drift_gross=z, normal=z + 270.0, wave_from=z + 270.0)


def test_hash_is_keyed_on_world_position():
    a = CF.hash01(np.arange(100, 140)[None, :], np.arange(50, 60)[:, None], 7)
    b = CF.hash01(np.arange(110, 150)[None, :], np.arange(50, 60)[:, None], 7)
    assert np.array_equal(a[:, 10:], b[:, :30])
    assert 0.3 < a.mean() < 0.7


def test_cliffs_keep_the_shoreline_and_beaches_get_a_berm():
    T = _coast()
    cfg, ccfg = CO.load_cfg(), CF.load_cfg()
    W = _waves(T)
    Td = dict(range_spring=np.full(T["h"].shape, 3.5, np.float32), current_spring=np.zeros(T["h"].shape, np.float32))
    R = CF.classes(T, W, Td, cfg, ccfg, log=lambda s: None)
    B, info = CF.build(T, W, Td, R, cfg, ccfg, log=lambda s: None)
    land0 = ~T["ocean"]
    land1 = ~B["ocean"]
    n = T["h"].shape[0]
    # no land lost anywhere
    assert not (land0 & ~land1).any()
    # cliffs on the hard plateau stand at the waterline: the first land cell is near the plateau's height
    first = int(np.argmax(land1[n // 4]))
    assert B["h"][n // 4, first] > 15
    # the beach plain gets a berm above spring high water within its beach width
    row = B["h"][3 * n // 4]
    c0 = int(np.argmax(row >= 0))
    assert row[c0: c0 + 20].max() >= 1.75 + 0.5
    assert B["coast_class"][3 * n // 4, c0] in (CO.CLASSES.index("sand_beach"), CO.CLASSES.index("shingle"))


def test_composite_water_lays_the_tile_into_the_map():
    L = dict(ocean=np.ones((10, 10), bool), dx=64, x0=0, z0=0)
    T = dict(ocean=np.zeros((16, 16), bool), dx=8, x0=128.0, z0=128.0, h=np.zeros((16, 16)))
    big, (r0, c0), f = CF.composite_water(T, L, 32.0)
    assert big.shape == (20, 20) and f == 4 and (r0, c0) == (4, 4)
    assert not big[4:8, 4:8].any() and big[:4].all()


def test_majority_removes_speckle_and_keeps_no_class():
    c = np.full((20, 20), 3, np.uint8)
    c[10, 10] = 7
    c[:, :5] = 255
    m = CF.majority(c, 5)
    assert m[10, 10] == 3
    assert (m[:, :5] == 255).all()


def test_open_shore_is_smoothed_and_a_bay_islet_drowns():
    """A notch 40 m wide in an exposed shore fills; a lone islet in open water with no land on the 64 m map drowns."""
    T = _coast()
    n = T["h"].shape[0]
    shore = n // 3
    T["h"][3 * n // 4: 3 * n // 4 + 5, shore: shore + 12] = -2.0             # a narrow inlet into the beach plain
    T["h"][20:23, 20:23] = 3.0                                                 # an islet offshore
    T["ocean"] = T["h"] < 0
    cfg, ccfg = CO.load_cfg(), CF.load_cfg()
    W = _waves(T)
    Td = dict(range_spring=np.full(T["h"].shape, 3.5, np.float32), current_spring=np.zeros(T["h"].shape, np.float32))
    R = CF.classes(T, W, Td, cfg, ccfg, log=lambda s: None)
    B, info = CF.build(T, W, Td, R, cfg, ccfg, log=lambda s: None)
    assert not B["ocean"][3 * n // 4 + 2, shore + 6]                          # the inlet is closed by a beach
    assert B["ocean"][21, 21]                                                  # the islet is a shoal


def test_block_writer_reads_the_8m_classes_as_masks():
    """render/tile.py coast8_masks: beaches allow the wave band, cliffs the boulder foot, flats the mud, marsh the marsh;
    a column far from any class is unknown (the writer's own rule stands there)."""
    from render import tile as RT

    class Up:
        def near(self, a, jit):
            return np.repeat(np.repeat(a, 8, 0), 8, 1)
    names = list(CO.CLASSES)
    c = np.full((6, 6), 255, np.uint8)
    c[0, 0] = names.index("sand_beach")
    c[5, 5] = names.index("cliff_hard")
    c[0, 5] = names.index("tidal_flat")
    c[3, 0] = names.index("salt_marsh")
    m = RT.coast8_masks((c, names), Up(), None, {"coast8_reach_m": 2})
    assert m["flat"][3, 44] and not m["flat"][27, 3]                           # mud only on the pass's flats ...
    assert m["marsh"][27, 3] and not m["marsh"][3, 44]                         # ... marsh only on its marsh
    assert m["wave"][3, 3] and not m["wave"][45, 45]
    assert m["foot"][44, 44] and not m["foot"][3, 3]
    assert m["tidal"][3, 44] and not m["tidal"][44, 44]
    assert not m["known"][24, 24]


def test_creek_trees_grow_headward_and_branch():
    """sim/coast_creeks.py on a plain rectangular flat: several creeks, longer than the stop distance, joined in trees."""
    from sim import coast_creeks as CK
    tidal = np.zeros((120, 160), bool)
    tidal[10:110, 10:150] = True
    deep = np.zeros_like(tidal)
    deep[110:, :] = True
    c = CF.load_cfg()["creeks"]
    lines = CK.grow(tidal, deep, 0.0, 0.0, 8.0, c, log=lambda s: None)
    assert len(lines) >= 5
    lens = [np.hypot(np.diff(P[:, 0]), np.diff(P[:, 1])).sum() for P in lines]
    assert max(lens) > 3 * c["stop_m"]
    assert all(P.shape[1] == 5 for P in lines)


def test_retreat_planes_a_thin_spur_whole_on_an_exposed_cliffed_shore():
    """Deep water at a basalt cliff under big waves: a spur 80 m wide is planed to platform along its length (headlands
    are cut hardest), the knobbly straight cliff behind retreats to an even line, and the mainland stays one piece."""
    T = _coast()
    n = T["h"].shape[0]
    shore = n // 3
    h = T["h"]
    h[:n // 2, :shore] = -20.0                                                 # plunging water at the cliff foot
    h[40:50, shore - 40:shore] = 25.0                                          # a spur of the plateau out into it
    for r in range(70, 110, 8):
        h[r:r + 4, shore - 4:shore] = 22.0                                     # knobs 32 m wide on the straight cliff
    T["ocean"] = h < 0
    cfg, ccfg = CF.exposure_cfg(CO.load_cfg(), CF.load_cfg()), CF.load_cfg()
    W = _waves(T, power=60.0, hs=3.0)
    Td = dict(range_spring=np.full(h.shape, 3.5, np.float32), current_spring=np.zeros(h.shape, np.float32))
    S = np.zeros((len(CF.CLASSES),) + h.shape, np.float32)
    S[CF.CLASSES.index("cliff_hard")] = 1.0                                    # hard cliff all along (the recipe's job)
    R = dict(shares_s=S, hard=np.ones(h.shape, np.float32))
    h2, oc2, info = CF.retreat(h.copy(), T["ocean"].copy(), W, Td, R, cfg, ccfg, 8.0, log=lambda s: None)
    assert info["retreat_km2"] > 0
    assert oc2[45, shore - 30:shore - 5].all()                                 # the spur is planed whole, not notched
    cliff_x = [int(np.argmax(~oc2[r, :])) for r in range(70, 110)]             # the cliff foot behind a straight shore
    assert max(cliff_x) - min(cliff_x) <= 2 and min(cliff_x) > shore          # retreats, and evenly
    from scipy import ndimage as ndi
    lab, k = ndi.label(~oc2)
    sz = np.bincount(lab.ravel())[1:]
    assert (np.sort(sz)[:-1] * 64 < 5000).all()                                # no piece but stacks left off the mainland
