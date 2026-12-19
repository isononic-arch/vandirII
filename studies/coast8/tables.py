"""The coast tables the lead asked for (19 December): shoreline roughness by exposure, and the cliffed share of the
shore split three ways (cliff, steep rocky shore, low shore), on our tiles, on the 64 m map for the same shore, and on
the real places. PROPOSAL.

    python3 -m studies.coast8.tables out/coast8/L1_harbour4_coast.npz [more tiles]   # -> studies/coast8/tables.json + md

Definitions (the same code on every raster, all at 8 m):

- Cliff: within 80 m of the waterline a face of 35 degrees or more over 16 m, with 5 m or more of rise (its height is
  the ground where the slope eases below 15 degrees). Steep rocky shore: the steepest 16 m within 80 m is 20 to 35
  degrees, or a 35-degree face under 5 m. Low shore: gentler than 20 degrees (beaches, flats, marsh, low ledges).
- Range front: the ground within 1 km inland of the waterline rises to 150 m or more; lowland otherwise.
- Roughness: for each 1 km stretch of waterline, its length walked with a 16 m ruler over its length with a 128 m
  ruler (1.00 is straight). Exposure classes by our mean wave power (config/coast_fine.yaml `exposure.classes_kw`).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from studies.coast8 import measure as M
from studies.coast8 import real as RL

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CLASSES = ("sheltered", "partly", "exposed")


def shares(T, sel, front):
    out = {}
    for name, f in (("all", np.ones(len(sel), bool)), ("range front", front), ("lowland", ~front)):
        m = sel & f
        n = int(m.sum())
        if n < 10:
            out[name] = dict(n=n)
            continue
        cliff = ~np.isnan(T["cliff_h"][m])
        steep = ~cliff & (T["face_deg"][m] >= 20)
        out[name] = dict(n=n, cliff=round(float(cliff.mean()), 3), steep=round(float(steep.mean()), 3),
                         low=round(float((~cliff & ~steep).mean()), 3),
                         cliff_h_median=round(float(np.nanmedian(T["cliff_h"][m])), 1) if cliff.any() else None)
    return out


def front_of(h, sea, T, dx):
    top = ndi.maximum_filter(np.where(sea, -1e9, h), size=2 * int(1000 / dx) + 1)
    return top[T["r"], T["c"]] >= 150.0


def ours(path):
    from sim.coast_fine import load_cfg
    lo, hi = load_cfg()["exposure"]["classes_kw"]
    d = np.load(path, allow_pickle=True)
    dx = float(d["dx"])
    P = d["wave_power_kw"].astype(np.float32)
    cls = np.where(P >= hi, 2, np.where(P >= lo, 1, 0)).astype(np.uint8)
    res = dict(tile=Path(path).name)
    # the 64 m map on the same shore, read on to 8 m
    L = np.load(ROOT / "out" / "planet" / "L0_64.npz")
    ny, nx = d["h"].shape
    c0 = int(round((float(d["x0"]) - float(L["x0"])) / 64))
    r0 = int(round((float(d["z0"]) - float(L["z0"])) / 64))
    h64 = ndi.zoom(L["h"][r0:r0 + ny // 8 + 1, c0:c0 + nx // 8 + 1].astype(np.float32), 8, order=3)[:ny, :nx]
    for key, hh, ss in (("64 m map", h64, h64 < 0),
                        ("8 m ground", d["h_before_coast"].astype(np.float32), d["ocean_before_coast"]),
                        ("8 m after the coast pass", d["h"].astype(np.float32), d["ocean"])):
        T = M.transects(hh, ss, dx)
        lab = cls[T["r"], T["c"]]
        front = front_of(hh, ss, T, dx)
        rr, rl = M.roughness(ss, dx, label=cls)
        res[key] = {}
        for i, cn in enumerate(CLASSES):
            sel = lab == i
            res[key][cn] = dict(shares=shares(T, sel, front),
                                roughness=dict(n=int((rl == i).sum()), median=round(float(np.median(rr[rl == i])), 3) if (rl == i).sum() else None))
        open_ = lab >= 1
        res[key]["open (partly + exposed)"] = dict(shares=shares(T, open_, front),
                                                   roughness=dict(n=int((rl >= 1).sum()), median=round(float(np.median(rr[rl >= 1])), 3) if (rl >= 1).sum() else None))
    return res


def real():
    res = {}
    for p in RL.PLACES:
        f = RL.OUT / f"{p['name']}.npz"
        if not f.exists():
            continue
        msl = p.get("msl", RL.MSL)
        h = np.load(f)["h"].astype(np.float32)
        hm = h - msl
        sea = M.sea_of(hm, RL.flat_water(h) & (np.abs(hm) < 3.0))
        T = M.transects(hm, sea, 8.0, low_water=-msl + 0.05)
        front = front_of(hm, sea, T, 8.0)
        rr, _ = M.roughness(sea, 8.0)
        res[p["name"]] = dict(expo=p["expo"], note=p["note"], shares=shares(T, np.ones(len(T["r"]), bool), front),
                              roughness=dict(n=len(rr), median=round(float(np.median(rr)), 3) if len(rr) else None))
    return res


def main(paths):
    out = dict(real=real(), ours=[ours(p) for p in paths])
    (HERE / "tables.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main(sys.argv[1:])
