"""Calibrate the soil stage's sub-pixel wall model (sim/soil.bare_share, 'steep') on real ground (PROPOSAL, iteration 6).

    python3 -m studies.iceforms.bare_calib      -> out/iceforms/bare_calib.json

Each real place (studies/iceforms/places.py) is averaged to 64 m cells, the model predicts the share of each 64 m cell
steeper than the wall angle, and the prediction is compared with the true share of its 8 m cells steeper than that angle.
The 8 m truth is itself blurred (the data's native detail is 16 to 62 m), so it is a lower bound on real wall share.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import yaml
from scipy.special import ndtr

from studies.iceforms.places import PLACES
from studies.iceforms.real import load

ROOT = Path(__file__).resolve().parents[2]


def predict(h64, b, hard=1.0, gain=None, crit=None):
    gy, gx = np.gradient(h64, 64.0)
    deg = np.degrees(np.arctan(np.hypot(gx, gy)))
    mu = (gain or b["gain"]) * deg
    sd = b["sd_frac"] * deg + b["sd_min_deg"]
    cr = crit if crit is not None else b["crit_deg"][1] + (b["crit_deg"][0] - b["crit_deg"][1]) * hard
    return ndtr((mu - cr) / sd)


def main(args):
    b = yaml.safe_load((ROOT / "config" / "soil.yaml").read_text())["bare"]
    rows = {}
    for p in PLACES:
        h, sea = load(p["name"])
        n = h.shape[0] // 8 * 8
        h, sea = h[:n, :n], sea[:n, :n]
        land8 = ~sea
        gy, gx = np.gradient(h, 8.0)
        s8 = np.degrees(np.arctan(np.hypot(gx, gy)))
        h64 = h.reshape(n // 8, 8, n // 8, 8).mean((1, 3))
        land64 = land8.reshape(n // 8, 8, n // 8, 8).mean((1, 3)) > 0.99
        true = float((s8[land8] > b["crit_deg"][0]).mean())
        r = dict(true_8m=round(true, 4))
        for gain in (1.0, 1.15):
            for crit in (42, 45, 48):
                r[f"g{gain}_c{crit}"] = round(float(predict(h64, b, gain=gain, crit=crit)[land64].mean()), 4)
        rows[p["name"]] = r
        print(p["name"], r, flush=True)
    keys = [k for k in next(iter(rows.values())) if k != "true_8m"]
    t = np.array([r["true_8m"] for r in rows.values()])
    score = {k: round(float(np.mean(np.abs(np.array([r[k] for r in rows.values()]) - t))), 4) for k in keys}
    bias = {k: round(float(np.mean(np.array([r[k] for r in rows.values()]) - t)), 4) for k in keys}
    out = dict(places=rows, mean_abs_error=score, mean_bias=bias)
    (ROOT / "out" / "iceforms" / "bare_calib.json").write_text(json.dumps(out, indent=1))
    print("mean abs error", score)
    print("mean bias", bias)


if __name__ == "__main__":
    main(sys.argv[1:])
