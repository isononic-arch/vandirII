"""Fast checks of the terrain metrics on synthetic ground (64 m cells)."""
import numpy as np

from studies.planet import metrics as M

N = 256
yy, xx = np.mgrid[:N, :N] * M.DX


def test_cone_island_hypsometric_integral_is_one_third():
    r = np.hypot(xx - N * M.DX / 2, yy - N * M.DX / 2)
    z = 1000.0 * (1 - r / 6000.0)                      # cone 1000 m high, 6 km radius, sea beyond
    sea = z <= 0
    F = M.fields(z, sea)
    m, notes, _ = M.tile_metrics(F, (slice(0, N), slice(0, N)))
    assert abs(m["hyp_integral"] - 1 / 3) < 0.02
    assert abs(m["slope_med"] - np.degrees(np.arctan(1000 / 6000))) < 0.5
    assert F["sinks"] == 0
    assert (F["area"][~sea] > 0).all()


def test_plane_has_uniform_slope_and_no_valleys():
    z = 100.0 + 0.1 * xx                               # 10 % ramp rising east
    F = M.fields(z, np.zeros(z.shape, bool))
    s = F["slope"][2:-2, 2:-2]
    assert np.allclose(s, np.degrees(np.arctan(0.1)), atol=1e-6)
    assert not M.straight_segments(M.line_masks(F)["valley"])


def test_line_detector_finds_a_ruler_straight_trench():
    # a 30 m deep trench, 9 km long, running diagonally across a gentle ramp
    d = np.abs((xx - 2000) * np.sin(0.5) - (yy - 2000) * np.cos(0.5))     # distance from the trench axis
    along = (xx - 2000) * np.cos(0.5) + (yy - 2000) * np.sin(0.5)
    z = 300.0 + 0.02 * xx - 30 * np.exp(-(d / 150) ** 2) * ((along > 0) & (along < 9000))
    F = M.fields(z, np.zeros(z.shape, bool))
    segs = M.straight_segments(M.line_masks(F)["valley"])
    assert segs, "trench not found"
    r0, c0, r1, c1, km = max(segs, key=lambda s: s[4])
    assert km > 5
    ang = np.arctan2((r1 - r0), (c1 - c0)) % np.pi
    assert abs(ang - 0.5) < 0.05


def test_hough_on_a_drawn_line_and_a_wiggle():
    m = np.zeros((N, N), bool)
    m[40, 20:200] = True                               # 180 px = 11.5 km
    t = np.arange(20, 220)
    m[(150 + 4 * np.sin(t / 6)).astype(int), t] = True # wiggles 4 px either side: never straight for 3 km
    segs = M.straight_segments(m)
    assert len(segs) == 1 and abs(segs[0][4] - 179 * M.DX / 1000) < 0.2
