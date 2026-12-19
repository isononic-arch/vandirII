"""The scoured-ground measures read simple shapes right (PROPOSAL study, studies/scoured)."""

import numpy as np

from studies.scoured.measure import knob_shapes, shores


def test_round_lake_has_smooth_shore_and_lobed_one_is_rougher():
    n = 200
    y, x = np.mgrid[:n, :n] - n / 2
    r, th = np.hypot(x, y), np.arctan2(y, x)
    sea = np.zeros((n, n), bool)
    round_ = shores(r < 40, sea)
    lobed = shores(r < 40 * (1 + 0.25 * np.sin(9 * th)), sea)
    assert round_["n"] == 1 and round_["shore_ratio"] < 1.05
    assert lobed["shore_ratio"] > round_["shore_ratio"] + 0.1


def test_elongated_knobs_report_their_bearing():
    n = 400
    y, x = np.mgrid[:n, :n].astype(float)
    h = np.zeros((n, n))
    for cy in range(40, n - 40, 60):
        for cx in range(40, n - 40, 60):
            h += 8 * np.exp(-(((x - cx) / 6.0) ** 2 + ((y - cy) / 2.5) ** 2))     # long east-west
    r = knob_shapes(h, np.zeros((n, n), bool), flow_deg=90)
    assert r["n"] > 10
    assert r["elong_med"] > 1.8
    assert abs(r["bearing_deg"] - 90) < 10 and r["along_flow_share"] > 0.9
