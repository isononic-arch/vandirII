"""Fast checks of the harbour-site study on small synthetic seas (128 m cells)."""
import numpy as np

from studies.planet import harbours as H

DX = 128.0


def basin(n=120, land=10):
    w = np.zeros((n, n), bool)
    w[land:n - land, land:n - land] = True
    return w


def test_wind_follows_the_belts():
    assert abs(H.wind_from(50.0) - 315.0) < 1e-6
    assert abs(H.wind_from(20.0) - 67.5) < 1e-6
    mid = float(H.wind_from(33.0))
    assert mid != 315.0 and mid != 67.5


def test_wave_height_grows_with_fetch_and_caps():
    a, b = H.hs_fetch(2_000.0), H.hs_fetch(50_000.0)
    assert 0 < a < b
    assert abs(float(H.hs_fetch(10_000.0)) - 0.0016 * 20 * np.sqrt(10_000 / 9.81)) < 1e-9
    assert float(H.hs_fetch(1e9)) == 0.21 * 400 / 9.81


def test_rays_measure_distance_to_shore_and_edge_is_open():
    w = basin()
    r, c = 60, 60
    f = H.ray_fetch(w, [r], [c], DX)[0]
    north, east, south, west = f[0], f[H.NH // 4], f[H.NH // 2], f[3 * H.NH // 4]
    for d in (north, east, south, west):
        assert abs(d - 50 * DX) <= DX                    # 50 cells to the land on each side
    diag = f[H.NH // 8]
    assert abs(diag - 50 * DX * np.sqrt(2)) <= 2 * DX
    open_w = np.ones((50, 50), bool)
    g = H.ray_fetch(open_w, [25], [25], DX)[0]
    assert (g >= H.OPEN_FETCH - 1).all()                 # grid edge counts as open water


def test_a_narrow_gap_does_not_let_a_long_sea_in():
    n = 400
    w = np.zeros((n, n), bool)
    w[:, :200] = True                                    # open ocean to the west
    w[150:250, 220:380] = True                           # a pond behind a wall of land ...
    w[199:201, 200:221] = True                           # ... joined by a 2-cell-wide channel
    raw = H.ray_fetch(w, [200], [300], DX)
    hs_pond = H.hs_fetch(H.effective_fetch(raw, raw >= H.OPEN_FETCH - 1)).max()
    assert hs_pond < 2.0                                 # the 20 km pond makes its own small sea; the ocean's 7 m does not come through
    assert float(H.hs_fetch(H.OPEN_FETCH_USED)) > 6.0


def test_open_coast_is_exposed_and_a_pond_is_sheltered():
    w = np.zeros((300, 300), bool)
    w[:, :150] = True                                    # straight coast with ocean to the west
    w[140:160, 200:220] = True                           # a 2.5 km pond inland
    raw = H.ray_fetch(w, np.array([50, 150]), np.array([149, 210]), DX)
    hs = H.hs_fetch(H.effective_fetch(raw, raw >= H.OPEN_FETCH - 1)).max(1)
    assert hs[0] > 3.0 and hs[1] < 0.5


def test_nms_keeps_distinct_sites():
    xy = np.array([[0, 0], [1, 0], [20, 0], [21, 0.5]], float)
    sc = np.array([0.9, 0.95, 0.5, 0.6])
    pick = H.nms(xy, sc, 10.0)
    assert list(pick) == [1, 3]


def test_approach_finds_a_shallow_sill():
    ny, nx = 200, 300
    w = np.zeros((ny, nx), bool)
    w[:, :30] = True                                     # a small west basin (3.8 km across, no open sea of its own)
    w[:, 34:] = True                                     # the open sea to the east
    h = np.full((ny, nx), 5.0)
    h[w] = -40.0
    w[90:110, 30:34] = True                              # a 20-cell (2.5 km) gap through the wall
    h[90:110, 30:34] = -7.0                              # with a 7 m sill
    ctrl, narrow, d8 = H.approach(h, w, np.array([100]), np.array([15]), DX, open_km=5.0, link_m=500.0)
    assert ctrl[0] == 6                                  # the 7 m sill passes 6 m but not 8 m
    assert narrow[0] == 0                                # and no 10 m channel gets through
    h2 = h.copy()
    h2[90:110, 30:34] = -40.0
    ctrl2, narrow2, _ = H.approach(h2, w, np.array([100]), np.array([15]), DX, open_km=5.0, link_m=500.0)
    assert ctrl2[0] == 40 and narrow2[0] >= 1000
