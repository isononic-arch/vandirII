"""The lowland tools: per-province sediment retention at river mouths, and the coastal stipple count."""

from types import SimpleNamespace

import numpy as np

from sim.planet import kept_share
from studies.planet.stipple import stipple


def fake_world(provinces, prov, dx=64):
    return SimpleNamespace(prov=prov, dx=dx, design=SimpleNamespace(provinces=provinces))


def test_kept_share_is_exactly_one_where_nothing_is_set():
    prov = np.zeros((200, 300), np.int16)
    prov[:, 150:] = 1
    k = kept_share(fake_world([{"name": "a"}, {"name": "b"}], prov))
    assert k.dtype == np.float32 and (k == 1).all()


def test_kept_share_blends_at_the_edge_and_is_exactly_one_far_away():
    prov = np.zeros((200, 300), np.int16)
    prov[:, 150:] = 1
    k = kept_share(fake_world([{"name": "a"}, {"name": "delta", "kept_share": 4.0}], prov))
    assert np.allclose(k[:, 215:], 4.0, atol=1e-3)
    assert (k[:, :85] == 1).all()                                        # a few km off: bit-for-bit the usual share
    row = k[100, 130:170]
    assert (np.diff(row) >= 0).all() and 1 < row[20] < 4                  # a smooth rise across the edge, no step


def test_stipple_counts_specks_next_to_the_shore():
    h = -np.ones((200, 200))
    h[:, :100] = 10                                                       # a mainland with a straight coast
    h[50, 105] = 1                                                        # an islet 5 cells (320 m) off it
    h[150, 102:104] = 1                                                   # and a two-cell one
    h[100, 190] = 1                                                       # a speck 5.8 km out: not counted
    h[20, 40] = -1                                                        # a one-cell pool inside the land
    s = stipple(h, 64.0)
    assert s["islets"] == 2 and s["pools"] == 1
    assert 12 < s["coast_km"] < 13.5
