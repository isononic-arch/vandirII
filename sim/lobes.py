"""The flank's top few metres laid as lava flow lobes (South-west, 8 m only; PROPOSAL, OFF by default; lead's method of
19 December, 19:12).

A real old shield's fine downslope grain (Haleakala's dry south-west flank, Kohala's west) is mostly the lava itself:
hundreds of thin lobes side by side, each with raised edges and a channel, water only beginning to pick out the lows
between them. Here each lobe starts at a random point high on the old ground and walks down the steepest slope of the
ground as it stands (earlier lobes included, so later ones are steered between them and pack side by side), 30 to
150 m wide and 2 to 6 m thick with levees, until its volume runs out. The stack's long-wave part is taken off, so the
shield keeps its shape and only the grain is added; old lobes are softened. sim/gullies.py then cuts the lows.

Targets at 1.2 km (studies.southwest.measure.grain_lengths, terrarium): Haleakala grain 76 m along the dip against 48 m
across (ratio 1.6), relief across it 2.7 m (sd); Kohala 84/44 (1.9), 3.1 m; Mauna Kea 64/56 (1.1), 1.6 m.

    python3 -m sim.lobes NAME         (rewrites out/southwest/NAME_lava.npz h; the ground before is kept as h_pre_lobes)

Settings: `lobes` in config/southwest.yaml.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parent.parent
CFG = ROOT / "config" / "southwest.yaml"
OUT = ROOT / "out" / "southwest"


def walk(surf, r, c, n_max, rng, inertia=0.6, wobble_deg=6.0, stop=None):
    """A lobe's path: continuous steps of one cell down the steepest slope of `surf` (read from its four neighbours by
    bilinear interpolation), turning gradually (inertia) and wobbling a little; stops on flat ground or at the edge.
    No grid directions: the path follows the true fall line. Returns integer cells, consecutive repeats removed."""
    ny, nx = surf.shape
    y, x = float(r), float(c)
    dy = dxx = 0.0
    out = []

    def at(yy, xx):
        yy, xx = min(max(yy, 0.0), ny - 1.001), min(max(xx, 0.0), nx - 1.001)
        i, j = int(yy), int(xx)
        fy, fx = yy - i, xx - j
        return (surf[i, j] * (1 - fy) * (1 - fx) + surf[i + 1, j] * fy * (1 - fx) + surf[i, j + 1] * (1 - fy) * fx
                + surf[i + 1, j + 1] * fy * fx)

    for _ in range(n_max):
        gy = at(y + 1, x) - at(y - 1, x)
        gx = at(y, x + 1) - at(y, x - 1)
        g = np.hypot(gy, gx)
        if g < 1e-4:
            break
        ny_, nx_ = -gy / g, -gx / g
        if out:
            ny_, nx_ = inertia * dy + (1 - inertia) * ny_, inertia * dxx + (1 - inertia) * nx_
        a = np.radians(wobble_deg) * rng.normal()
        ny_, nx_ = ny_ * np.cos(a) - nx_ * np.sin(a), ny_ * np.sin(a) + nx_ * np.cos(a)
        m = np.hypot(ny_, nx_) + 1e-12
        dy, dxx = ny_ / m, nx_ / m
        y, x = y + dy, x + dxx
        if not (0 <= y < ny - 1 and 0 <= x < nx - 1):
            break
        cell = (int(round(y)), int(round(x)))
        if not out or out[-1] != cell:
            out.append(cell)
            if stop is not None and len(out) > 1 and stop[cell]:        # reached a gully already laid, the sea or a lake
                break
    return np.array(out, np.int64).reshape(-1, 2)


def stack(h, ok, dx, c, seed=0, log=print):
    """Lobe relief (m) on the cells `ok`, before its long-wave part is removed."""
    ny, nx = h.shape
    rng = np.random.default_rng(seed)
    base = ndi.gaussian_filter(h, c["route_smooth_m"] / dx)
    L = np.zeros(h.shape)
    km2 = ok.sum() * dx * dx / 1e6
    wm, tm = c["width_m"], c["thick_m"]
    mean_area = wm[0] * c["length_m"][0] / 1e6
    n = int(c["coverage"] * km2 / mean_area)
    rel = np.zeros(h.shape)
    if ok.any():
        lo, hi = np.percentile(h[ok], [2, 98])
        rel = np.clip((h - lo) / max(hi - lo, 1.0), 0, 1)
    p = (rel ** c["start_bias"]) * ok
    if n == 0 or p.sum() <= 0:
        return L, 0
    starts = rng.choice(h.size, size=n, p=(p / p.sum()).ravel())
    surf = base.copy()
    for s_ in starts:
        r, cc = divmod(int(s_), nx)
        W = float(np.clip(rng.lognormal(np.log(wm[0]), wm[1]), wm[2], wm[3]))
        T = float(np.clip(rng.lognormal(np.log(tm[0]), tm[1]), tm[2], tm[3]))
        Ln = float(rng.lognormal(np.log(c["length_m"][0]), c["length_m"][1]))
        path = walk(surf, r, cc, int(Ln / dx), rng, c.get("inertia", 0.6), c.get("wobble_deg", 6.0))
        if len(path) < 4:
            continue
        pad = int(W / dx) + 3
        r0, r1 = max(path[:, 0].min() - pad, 0), min(path[:, 0].max() + pad + 1, ny)
        c0, c1 = max(path[:, 1].min() - pad, 0), min(path[:, 1].max() + pad + 1, nx)
        sub = np.ones((r1 - r0, c1 - c0), bool)
        sub[path[:, 0] - r0, path[:, 1] - c0] = False
        dist, (ir, ic) = ndi.distance_transform_edt(sub, return_indices=True)
        dist *= dx
        along = np.zeros(sub.shape)
        along[path[:, 0] - r0, path[:, 1] - c0] = np.linspace(0, 1, len(path))
        s_al = along[ir, ic]
        half = 0.5 * W * (0.8 + 0.4 * s_al)                           # widening a little downslope
        e = np.clip(1 - dist / half, 0, 1)                            # 1 on the axis, 0 at the edge
        front = np.clip((1 - s_al) * len(path) * dx / (2 * T / np.tan(np.radians(c["front_deg"]))), 0, 1)
        body = T * np.clip(e / c["edge_share"], 0, 1) ** 0.6 * np.minimum(front, 1.0)
        levee = c["levee"] * T * np.exp(-((e - c["edge_share"]) / 0.12) ** 2)                # raised edges
        chan = -c["channel"] * T * np.clip(1 - e, 0, 1) ** 0 * (e > 0.75) * (s_al < 0.7)     # a channel down the axis
        prof = np.where(dist < half, body + levee + chan, 0.0) * ok[r0:r1, c0:c1]
        L[r0:r1, c0:c1] += prof
        surf[r0:r1, c0:c1] += prof                                    # later lobes are steered by this one
    return L, n


def run(name, cfg=None, log=print):
    cfg = cfg or yaml.safe_load(CFG.read_text())
    c = cfg["lobes"]
    t0 = time.time()
    t = np.load(ROOT / "out" / "region" / f"L1_{name}.npz")
    lv = dict(np.load(OUT / f"{name}_lava.npz"))
    lk = np.load(OUT / f"{name}_lakes.npz")
    dx, x0, z0 = int(lv["dx"]), int(lv["x0"]), int(lv["z0"])
    h = lv.get("h_pre_lobes", lv.get("h_pre_gullies", lv["h"])).astype(np.float64)
    age = lv["age_ka"].astype(np.float64)
    water = lk["lake"] | lk["basin"] | lk["salt_flat"]
    ok = np.isfinite(age) & (age >= c["min_age_ka"]) & ~t["ocean"] & ~water & ~lv["cone"]
    L, n = stack(h, ok, dx, c, seed=(x0 * 31 + z0) % (1 << 30), log=log)
    L = L - ndi.gaussian_filter(L, c["detrend_m"] / dx)               # only the grain: the shield keeps its shape
    A = np.where(np.isfinite(age), age, 0.0)
    sig = c["soften_m"][0] + (c["soften_m"][1] - c["soften_m"][0]) * np.clip(np.log10(np.maximum(A, 1) / 150) / np.log10(1000 / 150), 0, 1)
    L = np.where(sig > 0, ndi.gaussian_filter(L, float(np.median(sig[ok])) / dx if ok.any() else 1.0), L)
    edge = ndi.gaussian_filter(ok.astype(np.float64), 3.0)            # fades out at the edge of old ground
    lv["h_pre_lobes"] = h.astype(np.float32)
    lv["h"] = (h + c["amp"] * L * edge).astype(np.float32)
    lv["lobes_m"] = (c["amp"] * L * edge).astype(np.float32)
    lv.pop("h_pre_gullies", None)                                     # gullies are cut on the lobed ground
    np.savez_compressed(OUT / f"{name}_lava.npz", **lv)
    rep = dict(lobes=n, km2=round(float(ok.sum()) * dx * dx / 1e6, 1), relief_sd_m=round(float((c["amp"] * L)[ok].std()), 2),
               seconds=round(time.time() - t0))
    log("lobes: " + json.dumps(rep))
    return rep


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    run(sys.argv[1])
