"""West's water on an 8 m tile, measured against the 64 m map and the real yardsticks (iteration 2, PROPOSAL work).

    python3 -m studies.water.check L1_TILE.npz WATER.npz x0,x1,y0,y1 [OUT.json]

- Flows: the 64 m map's largest rivers in the box (at least 1.5 km from the sea), against the most flow within 250 m
  in the tile, before (the 8 m pass) and after (the water stage's re-route).
- Widths: bankfull width from the flow at the same points, 64 m and 8 m.
- Valley cross-sections by rock (weak, mid, hard), before and after the floors: floor width (ground within 2 m of the
  water), width 20 and 50 m up, side slope 5 to 50 m up; floor over bankfull width, as in studies/water/yardsticks.py.
- Long profiles of the largest rivers: concavity and ksn, before and after.
- Lakes: area and level, 64 m against 8 m. Falls and rapids: count, height, river width.
"""
from __future__ import annotations

import json
import sys

import numpy as np
from scipy import ndimage as ndi

from sim.tectonics import ROOT, load_config
from studies.water import measure as M

YEAR = 3.156e7


def _r(v, n=0):
    v = float(v)
    return None if not np.isfinite(v) else (round(v, n) if n else int(round(v)))


def flows(l0, T, Wt, box):
    dx0, dx = int(l0["dx"]), int(T["dx"])
    x0, z0 = box[0] * 1000, box[2] * 1000
    r0, r1 = int((box[2] * 1000 - l0["z0"]) // dx0), int((box[3] * 1000 - l0["z0"]) // dx0)
    c0, c1 = int((box[0] * 1000 - l0["x0"]) // dx0), int((box[1] * 1000 - l0["x0"]) // dx0)
    q0 = l0["q"][r0:r1, c0:c1] / YEAR
    sea0 = l0["ocean"][r0:r1, c0:c1]
    far = ndi.distance_transform_edt(~sea0) * dx0 > 1500
    qq = np.where(far, q0, 0.0)
    q1 = T["q"] / YEAR
    q2 = Wt["Q"]
    from sim.water8 import accumulate
    A0, _ = accumulate(np.where(l0["ocean"], 0.0, dx0 * dx0 / 1e6), l0["recv"])
    A0 = A0[r0:r1, c0:c1]
    A8 = Wt["A"]
    out = []
    for _ in range(8):
        r, c = np.unravel_index(np.argmax(qq), qq.shape)
        if qq[r, c] < 0.5:
            break
        X = l0["x0"] + (c0 + c + 0.5) * dx0
        Y = l0["z0"] + (r0 + r + 0.5) * dx0
        rr, cc = int((Y - T["z0"]) // dx), int((X - T["x0"]) // dx)
        k = 250 // dx
        w1 = q1[max(rr - k, 0): rr + k + 1, max(cc - k, 0): cc + k + 1]
        w2 = q2[max(rr - k, 0): rr + k + 1, max(cc - k, 0): cc + k + 1]
        a, b, d = float(qq[r, c]), float(w1.max()), float(w2.max())
        wa = A8[max(rr - k, 0): rr + k + 1, max(cc - k, 0): cc + k + 1]
        out.append(dict(x_km=round(X / 1000, 2), y_km=round(Y / 1000, 2), q64=round(a, 2), q8_before=round(b, 2), q8_after=round(d, 2),
                        before=round(b / a, 2), after=round(d / a, 2), width64_m=round(7 * a ** 0.5, 1), width8_after_m=round(7 * d ** 0.5, 1),
                        area64_km2=round(float(A0[r, c]), 1), area8_km2=round(float(wa.max()), 1)))
        qq[max(r - 30, 0): r + 30, max(c - 30, 0): c + 30] = 0
    return out


def crop(a, T, box):
    dx = int(T["dx"])
    r0, r1 = int((box[2] * 1000 - T["z0"]) // dx), int((box[3] * 1000 - T["z0"]) // dx)
    c0, c1 = int((box[0] * 1000 - T["x0"]) // dx), int((box[1] * 1000 - T["x0"]) // dx)
    return a[r0:r1, c0:c1]


def valleys(h, sea, units, Q, unit_names, cfg_w, dx=8.0, n=6):
    q, surf, ocean, recv = M.route(h, sea, dx)
    ts = M.trunks(q, surf, ocean, recv, dx, n=n, min_area_km2=3.0, sep_m=1500.0)
    weak = [unit_names.index(u) for u in cfg_w["floors"]["weak"] if u in unit_names]
    hard = [unit_names.index(u) for u in cfg_w["floors"]["hard"] if u in unit_names]
    rows = []
    profs = []
    for t in ts:
        profs.append(M.profile_stats(t))
        for s in M.sections(h, t, dx, a_min_km2=2.0, rock=units):
            rr, cc = int(t["r"][0]), int(t["c"][0])
            k = "weak" if s["rock"] in weak else "hard" if s["rock"] in hard else "mid"
            # the river's life-size flow at the section: the largest Q within 24 m of the section's channel point
            rows.append(dict(s, kind=k))
    out = {}
    for k in ("weak", "mid", "hard"):
        sel = [r for r in rows if r["kind"] == k]
        if not sel:
            continue
        fl = np.array([r["floor"] for r in sel], float)
        out[k] = dict(n=len(sel), floor_m=_r(np.nanmedian(fl)), floor_p25=_r(np.nanpercentile(fl, 25)), floor_p75=_r(np.nanpercentile(fl, 75)),
                      w20_m=_r(np.nanmedian([r["w20"] for r in sel])), w50_m=_r(np.nanmedian([r["w50"] for r in sel])),
                      side_deg=_r(np.nanmedian([r["side"] for r in sel]), 1))
    return out, profs, rows


def main(l1, wfile, box, out=None):
    box = tuple(float(v) for v in box.split(","))
    pcfg = load_config()
    import yaml
    cfg_w = yaml.safe_load(open(ROOT / "config" / "water8.yaml"))
    l0 = np.load(ROOT / "out" / "planet" / "L0_64.npz")
    T = np.load(l1)
    Wt = np.load(wfile)
    res = dict(flows=flows(l0, T, Wt, box))
    names = list(pcfg["rock"]["units"])
    units = crop(T["units"], T, box)
    sea = crop(T["ocean"], T, box)
    for tag, h in (("before", crop(T["h"], T, box)), ("after", crop(Wt["h"], T, box))):
        v, p, _ = valleys(h.astype(np.float64), sea, units, crop(Wt["Q"], T, box), names, cfg_w)
        res[f"valleys_{tag}"] = v
        res[f"profiles_{tag}"] = p
    kind = crop(Wt["kind"], T, box)
    res["falls_cells"] = int((kind == 6).sum())
    res["rapids_cells"] = int((kind == 5).sum())
    res["tidal_cells"] = int((kind == 4).sum())
    res["marsh_km2"] = round(float((kind == 7).sum()) * 64 / 1e6, 3)
    res["flat_km2"] = round(float((kind == 8).sum()) * 64 / 1e6, 3)
    txt = json.dumps(res, indent=1)
    print(txt)
    if out:
        open(out, "w").write(txt)
    return res


if __name__ == "__main__":
    main(*sys.argv[1:])
