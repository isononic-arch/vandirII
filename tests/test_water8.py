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
