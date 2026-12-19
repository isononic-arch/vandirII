"""Fine-relief study (studies/relief): the kernel's 8 m options, the drainage clean-up, position-keyed noise and the
turning of real detail onto a simulated slope."""

import numpy as np

from sim.lem import Params, step
from studies.relief import candidates as cd
from studies.relief import common as cm
from studies.relief.measure import downhill_share


def _slope(n=48, dx=8.0, s=0.3):
    y = np.arange(n)[:, None] * dx * s
    h = np.repeat(y, n, axis=1).astype(np.float64) + 1.0
    h[0] = -5.0                                      # the sea along the north edge
    return h


def _run(h, par, n=20, dt=100.0):
    h = h.copy()
    z = np.zeros(h.shape, np.float32)
    one = np.ones(h.shape, np.float32)
    step(h, z.copy(), z.copy(), z, one * 2e-4, one * 1.5, one * 1.0, z, 8.0, n, dt, 0.0, par)
    return h


def test_new_kernel_options_are_off_by_default():
    h = _slope()
    a = _run(h, Params(kw=0.0))
    b = _run(h, Params(kw=0.0, a_ch=0.0, nl_creep=0.0))
    assert np.array_equal(a, b)


def test_channel_heads_stop_cutting_on_small_areas():
    h = _slope() + np.random.default_rng(1).normal(0, 0.05, (48, 48))
    cut = _run(h, Params(kw=0.0, kd=0.0, g=0.0))
    held = _run(h, Params(kw=0.0, kd=0.0, g=0.0, a_ch=1e9))
    assert (h - cut)[2:-2, 2:-2].mean() > 20 * max((h - held)[2:-2, 2:-2].mean(), 1e-6)


def test_nonlinear_creep_is_linear_on_gentle_ground():
    rng = np.random.default_rng(2)
    h = _slope(s=0.01) + rng.normal(0, 0.2, (48, 48))
    lin = _run(h, Params(kw=0.0, kd=0.02, g=0.0), dt=50.0)
    nl = _run(h, Params(kw=0.0, kd=0.02, g=0.0, nl_creep=5.0), dt=50.0)
    assert np.abs(lin - nl)[2:-2, 2:-2].max() < 0.02


def test_clean_drainage_makes_every_cell_drain():
    rng = np.random.default_rng(3)
    h = np.cumsum(rng.normal(0, 1, (80, 80)), 0) + rng.normal(0, 2, (80, 80)) + 50
    h[30:40, 30:40] -= 30                            # a deep hollow that must stay a lake
    h[0] = -5.0
    ocean = np.zeros(h.shape, bool)
    ocean[0] = True
    g, surf, lake = cm.clean_drainage(h, ocean, 8.0, lake_depth=3.0, lake_area=2000)
    assert lake[34, 34]
    assert downhill_share(surf, ocean, lake) == 1.0
    assert cm.pits(surf, ocean, lake).sum() == 0
    assert (g >= h - 1e-9)[~lake].all()              # only filled, never dug


def test_noise_is_keyed_on_world_position():
    X, Y = np.meshgrid(np.arange(0, 800, 8.0), np.arange(0, 800, 8.0))
    a = cm.fbm(X, Y, 300, 16, 3.3, 7)
    b = cm.fbm(X + 400, Y, 300, 16, 3.3, 7)
    c = cm.gradient_noise(X, Y, 100.0, 7)
    d = cm.gradient_noise(X[:, 50:], Y[:, 50:], 100.0, 7)
    assert np.allclose(c[:, 50:], d)                 # the same place gives the same value, whatever the window
    assert np.allclose(a[:, 50:], b[:, :50])          # fbm too: it is never rescaled by the window


def test_transfer_turns_real_detail_down_the_target_slope():
    n = 400
    yy, xx = np.mgrid[:n, :n]
    # a source sloping down to the east, with ridges and gullies running east-west (down its slope), 160 m apart
    src_h = 1000.0 - xx * 8 * 0.3 + 15 * np.sin(2 * np.pi * yy * 8 / 160.0)
    src = cd.Source("test", src_h, np.zeros((n, n), bool))
    # a target sloping down to the south
    m = 300
    ty, tx = np.mgrid[:m, :m]
    t = dict(h0=1000.0 - ty * 8 * 0.3, ocean=np.zeros((m, m), bool), dx=8, x0=0.0, z0=0.0)
    det, rec = cd.cand_b_detail(t, [src], log=None)
    gy, gx = np.gradient(det[50:-50, 50:-50])
    # gullies running north-south vary across x: the gradient of the detail points east-west
    assert (gx ** 2).mean() > 4 * (gy ** 2).mean()


def test_slots_never_repeat_within_sight():
    b, d = cd.spread_multiplier(300)
    assert d >= 16                                    # 1 km lattice: equal slots at least 16 km apart
    i, j = np.meshgrid(np.arange(-40, 40), np.arange(-40, 40))
    k = (i + b * j) % 300
    near = [(a, c) for a in range(-15, 16) for c in range(-15, 16) if (a or c) and np.hypot(a, c) < 16]
    for a, c in near:
        assert ((a + b * c) % 300) != 0
