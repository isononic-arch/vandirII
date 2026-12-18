"""Fast checks of the tide solver and the coast recipe on small synthetic seas."""
import numpy as np

from sim import coast as C
from sim import tides as T


def _cfg(drag=0.0025):
    cfg = T.load_cfg()
    cfg["tides"]["drag"] = drag
    cfg["tides"]["friction_iters"] = 3
    return cfg


def test_channel_matches_the_analytic_standing_wave():
    """A closed channel one-eighth of a tidal wavelength long: the tide at the head is 1/cos(kL) of the mouth's."""
    cfg = _cfg(drag=1e-7)
    h, dx, om = 10.0, 2000.0, 2 * np.pi / 44714.0
    k = om / np.sqrt(9.81 * h)
    n = int(np.pi / 4 / k / dx)
    w = np.ones((5, n + 1), bool)
    w[0] = w[-1] = False
    fixed = np.zeros_like(w)
    fixed[1:-1, 0] = True
    s = T.solve(np.full(w.shape, h), w, fixed, np.ones(w.shape, complex), dx, np.zeros(w.shape), om, cfg)
    head = np.abs(s["eta"][2, -1])
    assert abs(head - 1 / np.cos(k * (n + 0.5) * dx)) < 0.02


def test_tide_is_small_in_an_enclosed_basin():
    """A basin behind a long, narrow, shallow inlet is choked (Keulegan): the tide inside is a fraction of the sea's.
    Lagoons such as the Indian River (Florida) see a few per cent of the ocean tide."""
    cfg = _cfg()
    dx, om = 500.0, 2 * np.pi / 44714.0
    w = np.zeros((60, 90), bool)
    dep = np.zeros(w.shape)
    w[:, :20] = True
    dep[:, :20] = 40.0                                   # the open sea, forced on its west edge
    w[25:26, 20:40] = True
    dep[25:26, 20:40] = 1.5                              # a 10 km inlet one cell wide and 1.5 m deep
    w[5:55, 40:85] = True
    dep[5:55, 40:85] = 6.0                               # a 22 x 25 km basin
    fixed = np.zeros_like(w)
    fixed[:, 0] = True
    s = T.solve(dep, w, fixed, np.full(w.shape, 1.5 + 0j), dx, np.full(w.shape, 45.0), om, cfg)
    outside = np.abs(s["eta"][30, 10])
    inside = np.abs(s["eta"][30, 60])
    assert inside < 0.3 * outside, (inside, outside)
    assert s["speed"][25, 30] > 0.5                       # the inlet runs fast


def test_tide_is_amplified_in_a_funnel():
    """A long shallow funnel that narrows towards its head raises the tide (the Severn, the Bay of Fundy)."""
    cfg = _cfg(drag=0.001)
    dx, om = 2000.0, 2 * np.pi / 44714.0
    ny, nx = 41, 50
    w = np.zeros((ny, nx), bool)
    for c in range(nx):
        half = int(round(18 * (1 - c / nx))) + 1
        w[20 - half:20 + half + 1, c] = True
    fixed = np.zeros_like(w)
    fixed[:, 0] = w[:, 0]
    s = T.solve(np.full(w.shape, 12.0), w, fixed, np.ones(w.shape, complex), dx, np.full(w.shape, 45.0), om, cfg)
    assert np.abs(s["eta"][20, nx - 1]) > 1.3 * np.abs(s["eta"][20, 0])


def scene(dx):
    """12.8 x 12.8 km. Open sea in the west against a granite cliff coast; a shallow, enclosed shale bay in the east."""
    n = int(round(12800 / dx))
    x = (np.arange(n) + 0.5) * dx
    X, Z = np.meshgrid(x, x)
    h = np.full((n, n), 25.0, np.float32)
    units = np.full((n, n), 5, np.uint8)                  # shale
    west = X < 3000
    h[west] = -30 - (3000 - X[west]) * 0.01               # deep water off the cliffs
    cliff = (X >= 3000) & (X < 4500)
    h[cliff] = np.minimum(90.0, 10 + (X[cliff] - 3000) * 0.4)
    units[X < 5000] = 2                                   # granite along the west
    bay = ((X - 8500) ** 2 / 2500 ** 2 + (Z - 6000) ** 2 / 3500 ** 2) < 1
    rr = np.sqrt((X - 8500) ** 2 / 2500 ** 2 + (Z - 6000) ** 2 / 3500 ** 2)
    h[bay] = -0.5 - 2.5 * (1 - rr[bay])                   # flats and shallows, 0.5 to 3 m deep
    near = (rr >= 1) & (rr < 1.5)
    h[near] = np.minimum(h[near], 0.5 + 6 * (rr[near] - 1))
    ocean = h < 0
    fields = dict(h=h, ocean=ocean, units=units, temp=np.full(h.shape, 10.0, np.float32), rain=np.full(h.shape, 1.2, np.float32),
                  lat=np.full(h.shape, 50.0, np.float32), sed=np.where(bay | near, 2.0, 0.2).astype(np.float32),
                  q_m3s=np.zeros(h.shape, np.float32))
    tides = dict(range_spring=np.full(h.shape, 4.0, np.float32), current_spring=np.zeros(h.shape, np.float32))
    return fields, tides, X, Z, bay


def _run(dx):
    f, t, X, Z, bay = scene(dx)
    return C.run(f, dx, 0.0, 0.0, tides=t, log=lambda *a: None), f, X, Z, bay


def test_exposed_cliffs_and_sheltered_flats():
    R, f, X, Z, bay = _run(64.0)
    sh = R["shares"]
    i_cliff, i_flat = C.CLASSES.index("cliff_hard"), C.CLASSES.index("tidal_flat")
    marsh = C.CLASSES.index("salt_marsh")
    west_shore = R["shore"] & (X < 5000) & (Z > 2000) & (Z < 10000)
    bay_shore = R["shore"] & (X > 5500)
    assert R["waves"]["power_kw"][west_shore & f["ocean"]].mean() > 5 * R["waves"]["power_kw"][bay_shore & f["ocean"]].mean()
    assert sh[i_cliff][west_shore].mean() > 0.4
    assert (sh[i_flat] + sh[marsh])[bay_shore].mean() > 0.4
    assert sh[i_cliff][bay_shore].mean() < 0.1


def test_shares_sum_to_one_on_the_shore_and_zero_off_it():
    R, f, X, Z, bay = _run(64.0)
    tot = R["shares"].sum(0)
    assert np.allclose(tot[R["shore"]], 1.0, atol=1e-4)
    assert np.all(tot[~R["shore"]] == 0)


def test_same_pattern_at_two_cell_sizes():
    """The recipe at 64 m and at 32 m gives the same coast types in the same places."""
    A, fa, Xa, Za, _ = _run(64.0)
    B, fb, Xb, Zb, _ = _run(32.0)
    both = A["shore"]
    sB = B["shares"].reshape(len(C.CLASSES), A["shore"].shape[0], 2, A["shore"].shape[1], 2).mean((2, 4))
    bshore = B["shore"].reshape(A["shore"].shape[0], 2, A["shore"].shape[1], 2).any((1, 3))
    m = both & bshore
    agree = (np.argmax(A["shares"], 0) == np.argmax(sB, 0))[m].mean()
    assert agree > 0.75, agree
    for k in ("cliff_hard", "tidal_flat"):
        i = C.CLASSES.index(k)
        assert abs(A["shares"][i][m].mean() - sB[i][m].mean()) < 0.08
