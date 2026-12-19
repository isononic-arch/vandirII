"""Measures of ice-scoured gentle ground, the same code for real lidar and our 8 m tiles (PROPOSAL work).

    python3 -m studies.scoured.measure real                 -> out/scoured/real_numbers.json and a table
    python3 -m studies.scoured.measure tile FILE.npz [x0,x1,y0,y1]

- knobs (studies.fabric.measure.knobs, the lead's measure): on land gentler than 8 degrees over 250 m, the relief under
  about 300 m with the local tilt removed (knob_hp_m, rms) and closed tops per km2 in a 150 m window.
- plateau lakes (studies.iceforms.measure.plateau, North's measure): lakes per km2 and the share of ground under water
  on the upper 40 % of gentle land. Real lakes are read as flat water in the elevation model.
- shores: for every lake of at least 0.5 ha, the shore length over the length of the same shore smoothed along itself
  with a 100 m window (Gaussian, sigma 100/2.355 m); the median weighted by shore length. 1.0 is a smooth oval; lobed,
  bouldery shores read higher. Both are traced on the 8 m lake mask (marching squares after a 1-cell blur), so the
  pixel staircase is the same for ours and the real ground.
- knob shapes: knobs are connected patches standing above their 150 m surroundings (ground minus its Gaussian of sigma
  75 m above 1.5 m) of 0.3 to 12 ha on gentle land off lakes. For each: the long axis over the short axis from its
  second moments, its equal-area width, and the bearing of its long axis (compass, 0 to 180). Reported: median
  elongation, median width, and the axial mean bearing with its strength (0 = no preferred bearing, 1 = all alike);
  knob spacing is the square root of dry gentle land per knob.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from skimage import measure as skm

from studies.fabric.measure import knobs
from studies.iceforms.measure import flat_lakes, plateau

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "scoured"
DX = 8.0


def gentle_mask(h, sea, dx=DX, max_deg=8.0):
    z = np.where(sea, 0, h).astype(float)
    zs = ndi.gaussian_filter(z, 250 / dx)
    gy, gx = np.gradient(zs, dx)
    return ~sea & (np.degrees(np.arctan(np.hypot(gx, gy))) < max_deg)


def _smooth_closed(xy, sigma_pts):
    return np.stack([ndi.gaussian_filter1d(xy[:, k], sigma_pts, mode="wrap") for k in (0, 1)], 1)


def _length(xy):
    return float(np.hypot(*np.diff(np.vstack([xy, xy[:1]]), axis=0).T).sum())


def shores(lake, sea, dx=DX, min_m2=5000.0, smooth_m=100.0, step_m=4.0):
    """Shore length over smoothed shore length per lake (see the module note)."""
    lab, n = ndi.label(lake & ~sea)
    if not n:
        return dict(n=0)
    rat, wts = [], []
    objs = ndi.find_objects(lab)
    for i, sl in enumerate(objs, 1):
        m = lab[sl] == i
        if m.sum() * dx * dx < min_m2:
            continue
        # a lake cut by the box edge has an artificial straight side: skip it
        if sl[0].start == 0 or sl[1].start == 0 or sl[0].stop == lake.shape[0] or sl[1].stop == lake.shape[1]:
            continue
        mp = np.pad(m.astype(float), 3)
        mp = ndi.gaussian_filter(mp, 0.7)
        cs = skm.find_contours(mp, 0.5)
        if not cs:
            continue
        c = max(cs, key=len) * dx
        # resample at step_m along the line
        seg = np.hypot(*np.diff(c, axis=0).T)
        s = np.concatenate([[0], np.cumsum(seg)])
        L = s[-1]
        if L < 3 * smooth_m:
            continue
        t = np.arange(0, L, step_m)
        xy = np.stack([np.interp(t, s, c[:, 0]), np.interp(t, s, c[:, 1])], 1)
        sm = _smooth_closed(xy, smooth_m / 2.355 / step_m)
        rat.append(_length(xy) / _length(sm))
        wts.append(L)
    if not rat:
        return dict(n=0)
    rat, wts = np.array(rat), np.array(wts)
    o = np.argsort(rat)
    cw = np.cumsum(wts[o]) / wts.sum()
    return dict(n=int(len(rat)), shore_ratio=round(float(rat[o][np.searchsorted(cw, 0.5)]), 3),
                shore_ratio_p25=round(float(np.percentile(rat, 25)), 3), shore_ratio_p75=round(float(np.percentile(rat, 75)), 3))


def knob_shapes(h, sea, lake=None, dx=DX, hp_m=150.0, above_m=1.5, ha=(0.3, 12.0), flow_deg=None):
    """Elongation, width and bearing of knobs (see the module note). flow_deg: compass bearing the ice moved towards."""
    z = np.where(sea, 0, h).astype(float)
    land = gentle_mask(h, sea, dx)
    if lake is not None:
        land &= ~lake
    hp = z - ndi.gaussian_filter(z, hp_m / 2 / dx)
    k = (hp > above_m) & land
    lab, n = ndi.label(k)
    if not n:
        return dict(n=0)
    el, wd, th, ar = [], [], [], []
    for i, sl in enumerate(ndi.find_objects(lab), 1):
        m = lab[sl] == i
        a = m.sum() * dx * dx / 1e4
        if a < ha[0] or a > ha[1]:
            continue
        r, c = np.nonzero(m)
        x, y = c * dx, r * dx                    # x east, y south
        cov = np.cov(np.vstack([x - x.mean(), y - y.mean()]))
        w, v = np.linalg.eigh(cov)
        if w[0] <= 0:
            continue
        el.append(np.sqrt(w[1] / w[0]))
        wd.append(2 * np.sqrt(a * 1e4 / np.pi))
        vx, vy = v[0, 1], v[1, 1]                 # long axis, (east, south)
        th.append(np.degrees(np.arctan2(vx, -vy)) % 180.0)   # compass bearing, axial
        ar.append(a)
    if not el:
        return dict(n=0)
    el, wd, th = np.array(el), np.array(wd), np.array(th)
    # axial mean: double the angles
    C, S = np.cos(np.radians(2 * th)), np.sin(np.radians(2 * th))
    wgt = el - 1.0                               # round knobs say nothing about bearing
    Rb = np.hypot((wgt * C).sum(), (wgt * S).sum()) / max(wgt.sum(), 1e-9)
    mb = (np.degrees(np.arctan2((wgt * S).sum(), (wgt * C).sum())) / 2) % 180.0
    out = dict(n=int(len(el)), elong_med=round(float(np.median(el)), 2), elong_p90=round(float(np.percentile(el, 90)), 2),
               width_med_m=round(float(np.median(wd)), 0), bearing_deg=round(float(mb), 0), bearing_strength=round(float(Rb), 2))
    if flow_deg is not None:
        f = flow_deg % 180.0
        d = np.abs(((th - f + 90) % 180) - 90)    # 0 = along the flow, 90 = across it
        out["along_flow_share"] = round(float((d < 30).mean()), 2)   # 0.33 if bearings were random
        out["mean_off_flow_deg"] = round(float(abs(((mb - f + 90) % 180) - 90)), 0)
    return out


def all_measures(h, sea, lake, dx=DX, flow_deg=None, mask=None):
    if mask is not None:
        sea = sea | ~mask
    r = {}
    r.update(knobs(h, sea, lake, dx))
    p = plateau(h, sea, lake, dx)
    r.update({f"plateau_{k}": round(v, 3) for k, v in p.items()})
    g = gentle_mask(h, sea, dx)
    r["lakes_per_km2_gentle"] = round(float(ndi.label(lake & g)[1] / max(g.sum() * dx * dx / 1e6, 1e-9)), 2)
    r["lake_share_gentle"] = round(float(lake[g].mean()), 3)
    r.update({f"shore_{k}" if not k.startswith("shore") else k: v for k, v in shores(lake & ~sea, sea, dx).items()})
    r.update({f"knob_{k}": v for k, v in knob_shapes(h, sea, lake, dx, flow_deg=flow_deg).items()})
    ga = float((g & ~lake).sum() * dx * dx)
    if r.get("knob_n"):
        r["knob_spacing_m"] = round(float(np.sqrt(ga / r["knob_n"])), 0)     # mean spacing: sqrt(dry gentle area per knob)
    return r


COLS = [("knob_hp_m", "knob relief m"), ("tops_per_km2", "tops/km2"), ("plateau_lakes_per_km2", "lakes/km2"),
        ("plateau_lake_share", "lake share"), ("shore_ratio", "shore ratio"), ("knob_elong_med", "knob long/short"),
        ("knob_width_med_m", "knob width m"), ("knob_along_flow_share", "along flow"), ("knob_bearing_strength", "bearing strength")]


def table(rows):
    w = max(len(k) for k in rows) + 2
    print("".ljust(w) + "".join(c[1].rjust(17) for c in COLS))
    for k, r in rows.items():
        print(k.ljust(w) + "".join(str(r.get(c[0], "-")).rjust(17) for c in COLS))


def main(args):
    if args[0] == "real":
        from studies.scoured.places import PLACES
        from studies.scoured.real import OUT as ROUT, load
        rows = {}
        for p in PLACES:
            if not (ROUT / f"{p['name']}.npz").exists():
                continue
            h, sea = load(p["name"])
            lake = flat_lakes(h, sea)
            rows[p["name"]] = all_measures(h, sea, lake, flow_deg=p.get("flow_deg"))
        OUT.mkdir(parents=True, exist_ok=True)
        (OUT / "real_numbers.json").write_text(json.dumps(rows, indent=1))
        table(rows)
        return rows
    if args[0] == "tile":
        d = np.load(args[1])
        dx = float(d["dx"])
        h, sea = d["h"].astype(float), d["ocean"].astype(bool)
        lake = d["lake"].astype(bool) if "lake" in d else np.zeros(h.shape, bool)
        if len(args) > 2:                      # crop to the box (a mask would put false cliffs at its edge)
            x0, x1, y0, y1 = [float(v) * 1000 for v in args[2].split(",")]
            c0, c1 = (int(round((v - float(d["x0"])) / dx)) for v in (x0, x1))
            r0, r1 = (int(round((v - float(d["z0"])) / dx)) for v in (y0, y1))
            sl = np.s_[max(r0, 0):r1, max(c0, 0):c1]
            h, sea, lake = h[sl], sea[sl], lake[sl]
        r = all_measures(h, sea, lake, dx)
        table({Path(args[1]).stem: r})
        print(json.dumps(r))
        return r


if __name__ == "__main__":
    main(sys.argv[1:])
