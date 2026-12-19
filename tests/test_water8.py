"""The 8 m water stage (sim/water8.py): flow bookkeeping, the ladder, long profiles, falls. PROPOSAL work."""
import numpy as np
import yaml

from sim import water8 as W

RB = dict(from_m3s=0.12, power=1.1, max=17.6)


def test_boost_and_unboost_are_inverse():
    q = np.array([0.01, 0.12, 0.3, 1.0, 1.6, 5.0, 20.0])
    assert np.allclose(W.unboost(W.boost(q, RB), RB), q, rtol=1e-6)


def test_accumulate_sums_down_a_chain_and_a_junction():
    # 0 -> 2, 1 -> 2, 2 -> 3, 3 outlet
    recv = np.array([[2, 2, 3, -1]])
    q, _ = W.accumulate(np.ones((1, 4)), recv)
    assert q.tolist() == [[1, 1, 3, 4]]


def test_level_never_rises_downstream_and_a_step_on_rock_falls_at_its_lip():
    pc = yaml.safe_load(open(W.CONFIG))["profile"]
    s = np.arange(0, 800, 8.0)
    zb = 100 - 0.01 * s                                 # 1 % reach
    zb[50:52] -= np.array([6.0, 12.0])                  # a 12 m step over 16 m
    zb[52:] -= 12.0
    lev, kind = W.profile_levels(zb, s, np.full(len(s), 0.5), np.full(len(s), 6.0), np.ones(len(s), bool), pc)
    assert np.all(np.diff(lev) <= 1e-9)
    f = np.flatnonzero(kind == W.KIND["fall"])
    assert len(f) == 1 and 45 <= f[0] <= 51
    assert lev[f[0]] - lev[f[0] + 1] > 8.0              # the drop sits at the lip


def test_no_fall_on_loose_sediment_or_a_steady_steep_creek():
    pc = yaml.safe_load(open(W.CONFIG))["profile"]
    s = np.arange(0, 800, 8.0)
    steep = 300 - 0.4 * s                               # a steady 40 % creek: cascades, not a fall
    _, kind = W.profile_levels(steep, s, np.full(len(s), 0.3), np.full(len(s), 2.0), np.ones(len(s), bool), pc)
    assert not (kind == W.KIND["fall"]).any()
    assert (kind == W.KIND["rapid"]).mean() > 0.8
    zb = 100 - 0.01 * s
    zb[50:] -= 12.0
    _, kind = W.profile_levels(zb, s, np.full(len(s), 0.5), np.full(len(s), 6.0), np.zeros(len(s), bool), pc)
    assert not (kind == W.KIND["fall"]).any()


def test_drowned_valley_only_lowers_and_has_channel_flats_and_marsh():
    ec = yaml.safe_load(open(W.CONFIG))["estuary"]
    dx = 8.0
    ny, nx = 160, 400
    x = np.arange(nx) * dx
    y = (np.arange(ny) - ny // 2) * dx
    X, Y = np.meshgrid(x, y)
    h = 0.004 * X + 0.12 * np.abs(Y) + 0.5          # a valley rising inland at 4 m a km, sides at about 7 degrees
    hw = np.full(h.shape, 1.15)
    pr = np.full(nx, ny // 2)
    pc = np.arange(nx)
    sd = pc * dx
    path = pr * nx + pc
    Wx, n = W._reach(h, path, sd, 400.0, 10.0, hw, ec, dx)
    assert 50 < n < nx
    new = W._drown(h, hw, pr, pc, sd, Wx, n, ec, 0.0, -ny // 2 * dx, dx, 0.3)
    assert np.all(new <= h + 1e-9)
    lowest = new[:, 5: n // 2].min(axis=0)           # the low-water channel swings, so take each section's lowest point
    assert (lowest < 0).mean() > 0.9                # ... it lies under mean sea level
    band = new[:, 40]
    assert ((band > 0) & (band <= 1.2)).sum() * dx > 60    # flats and marsh between mean sea level and high water


def test_upstream_of_follows_links():
    from sim.water8 import upstream_of
    # 0 <- 1 <- 2, 3 -> 0 ; 4 <- 5 (separate)
    recv = np.array([-1, 0, 1, 0, -1, 4])
    up = upstream_of(recv, 1)
    assert up.tolist() == [False, True, True, False, False, False]


def test_handover_classes():
    T = dict(h=np.zeros((4, 4)), dx=8.0, x0=0.0, z0=0.0)
    V = np.array([[4, 4, 0.5, 0.3, 1, W.KIND["river"], 0.1],      # 1 m wide: creek
                  [12, 4, 5, 1, 1, W.KIND["river"], 5],            # 10 m wide: river
                  [20, 4, 5, 1, 1, W.KIND["fall"], 5],
                  [28, 4, 3, 1, 0, W.KIND["tidal"], 0]], np.float32)
    lake = np.zeros((4, 4), bool)
    lake[3, 3] = True
    out = W.handover_arrays(T, V, lake, np.zeros((4, 4), bool), dict(channel=dict(creek_max_width_m=3.0)))
    C = W.CHAN_CLASS
    assert out["chan_class"][0].tolist() == [C["creek"], C["river"], C["fall"], C["slough"]]
    assert out["chan_class"][3, 3] == C["lake"]
    assert out["chan_width"][0, 1] == 10.0 and out["chan_centre"][0].all()
