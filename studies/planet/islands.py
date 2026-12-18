"""The simulated islands beside the real ones they are modelled on, drawn by the same renderer, and measured.

    python3 -m studies.planet.islands [FILE.npz ...] [--out DIR]
        ->  DIR/islands_vs_real.jpg   side-by-side sheets, simulated beside real
            DIR/island_sizes.csv      each drawn island: written size, simulated size, height, length and width

FILE defaults to out/planet/L0_64.npz (pass out/planet/L0_128.npz for the 128 m run). Region results (L0_64_arc.npz, L0_64_kostati_chain.npz and so on) work too: a panel
is drawn from whichever file covers it. The whole map is about 1/4.2 of real length, so each real frame is 4.2 times
wider than the simulated frame beside it. Real terrain comes from studies/reference/fetch.py (set "C" in places.json).
"""
from __future__ import annotations

import re
import sys
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage as ndi

from sim import maps
from sim.tectonics import Design, load_config
from sim.grid import Grid

ROOT = Path(__file__).resolve().parents[2]
SCALE = 4.2
# Pairs of a real place and the simulated island or land that borrows an idea from it. Real places are inspiration, not
# originals: no simulated island is a copy of its partner, so the titles say which idea is borrowed (from the layout notes in
# studies/layout/double_ring/). The old pairs against the Lesser Antilles (the arc that was replaced) are dropped.
# (real place, simulated centre, simulated frame width in km, heights tinted up to, quarter turns of the real frame, real title, simulated title)
# The centre is a world-km point, or the name of a land ("land:kostati"), or a list of island names from the config
# (chains and stations, as drawn_islands() names them): the frame is centred on their mean position.
PAIRS = [("st_kitts_nevis", ["vincentia_main", "vincentia_tail", "vincentia_cone"], 15.2, 1200, 0, "St Kitts and Nevis (64 km wide)",
          "New Vincentia (15 km wide): a fat volcano, a low peninsula and a cone, an idea from the pair"),
         ("bora_bora", ["atoll_trail_barrier_peak"], 6, 900, 0, "Bora Bora (about 10 km wide island): the peak inside a barrier reef",
          "The atoll trail's barrier-reef island (6 km wide), borrowing the peak-in-a-lagoon idea"),
         ("tahiti", ["atoll_trail_high"], 26, 1500, 0, "Tahiti (60 km wide): two volcanoes joined by a low neck, a fringing reef",
          "The atoll trail's high island (26 km wide), borrowing the fringing reef and the steep valleys"),
         ("skye", (-27.4, 8.9), 18, 1200, 0, "The Isle of Skye (80 km wide): wings and a jagged heart of old lava",
          "The northern middle island (18 km wide), borrowing the wings and the jagged heart"),
         ("mallorca", "land:kostati", 40, 1200, 0, "Mallorca (100 km wide): a wall range dropping to the sea, a hooked cape",
          "The big Kostati island (larger than the frame, which is cut by its right-hand cape), borrowing the wall range and the hooked cape")]


def load(files):
    out = []
    for f in files:
        d = np.load(f)
        out.append(dict(h=d["h"], sed=d["sed"], dx=float(d["dx"]), x0=float(d["x0"]) / 1000, z0=float(d["z0"]) / 1000,
                        land_id=d["land_id"], lands=list(d["lands"]), file=str(f)))
    return out


def covering(res, cx, cy, wk, hk):
    """The first result whose raster holds the whole frame."""
    for r in res:
        ny, nx = r["h"].shape
        if r["x0"] <= cx - wk / 2 and cx + wk / 2 <= r["x0"] + nx * r["dx"] / 1000 and r["z0"] <= cy - hk / 2 and cy + hk / 2 <= r["z0"] + ny * r["dx"] / 1000:
            return r
    return None


def crop(r, cx, cy, wk, hk):
    dx = r["dx"]
    i0, j0 = int((cy - hk / 2 - r["z0"]) * 1000 / dx), int((cx - wk / 2 - r["x0"]) * 1000 / dx)
    return r["h"][i0:i0 + int(hk * 1000 / dx), j0:j0 + int(wk * 1000 / dx)]


def centre_of(spec, res, islands):
    """World km (x, y) of a pair's simulated frame: a point, a land's mean position, or the mean of named islands; None if absent."""
    if isinstance(spec, tuple):
        return spec
    if isinstance(spec, str):
        for r in res:
            if spec[5:] in r["lands"]:
                rr, cc = np.nonzero((r["h"] > 0) & (r["land_id"] == r["lands"].index(spec[5:])))
                if rr.size:
                    return (r["x0"] + (cc.mean() + 0.5) * r["dx"] / 1000, r["z0"] + (rr.mean() + 0.5) * r["dx"] / 1000)
        return None
    pts = [(i["x"], i["y"]) for i in islands if i["name"] in spec]
    return tuple(np.mean(pts, 0)) if pts else None


def sheet(res, out, pairs=PAIRS, islands=None):
    islands = drawn_islands() if islands is None else islands
    pairs = [(p[0], centre_of(p[1], res, islands)) + tuple(p[2:]) for p in pairs]
    fixed = []
    for p in pairs:   # the real crop has a fixed size: the simulated frame is that width / SCALE, so both panels share one scale
        rf = ROOT / "out" / "reference" / f"{p[0]}.npz"
        if rf.exists():
            w = float(np.load(rf)["width_km"]) / SCALE
            p = p[:2] + (w,) + p[3:6] + (re.sub(r"\(\d+(\.\d+)? km wide\)", f"({w:.0f} km wide frame)", p[6]),)
        fixed.append(p)
    pairs = fixed
    rows = [p for p in pairs if p[1] and covering(res, p[1][0], p[1][1], p[2], p[2] * 0.6)]
    fig, ax = plt.subplots(len(rows), 2, figsize=(16, 6.6 * len(rows)), dpi=110, squeeze=False)
    for row, (place, (cx, cy), wk, top, rot, t_real, t_sim) in enumerate(rows):
        rf = ROOT / "out" / "reference" / f"{place}.npz"
        if rf.exists():
            q = np.load(rf)
            rh, rdx = np.rot90(q["height"].astype(float), rot), float(q["cell_m"])
            ax[row, 0].imshow(maps.relief(rh, rh <= 0, rdx, top=top))
            hk = wk * rh.shape[0] / rh.shape[1]
        else:
            hk = wk * 0.7
        ax[row, 0].set_title(textwrap.fill("REAL: " + t_real, 62), fontsize=10.5)
        r = covering(res, cx, cy, wk, hk)
        s = crop(r, cx, cy, wk, hk)
        ax[row, 1].imshow(maps.relief(s, s < 0, r["dx"], top=top / 1.6))
        ax[row, 1].set_title(textwrap.fill("SIMULATED (proposal): " + t_sim, 62), fontsize=10.5)
        for a in ax[row]:
            a.set_xticks([]); a.set_yticks([])
    fig.suptitle(f"Simulated islands beside the real places that gave them an idea (not copies).\nThe whole map is about 1/{SCALE} of real length, so each real frame is {SCALE} times wider than the simulated frame beside it.", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(out, pil_kwargs={"quality": 88})
    plt.close(fig)
    return out


def drawn_islands(cfg=None):
    """Every island drawn by rule, from the design: name, kind, intended centre (world km), written area."""
    d = Design(Grid.load(), cfg or load_config())
    return [i for i in d.islands if i["kind"] != "bank"]


def slope_deg(h, dx):
    gy, gx = np.gradient(h, dx)
    return np.degrees(np.arctan(np.hypot(gx, gy)))


def measure(res, islands):
    """Each drawn island's simulated land: every land cell goes to the nearest drawn island (distance less its radius)."""
    rows = []
    for r in res:
        h, dx = r["h"], r["dx"]
        ny, nx = h.shape
        xk = r["x0"] + (np.arange(nx) + 0.5) * dx / 1000
        yk = r["z0"] + (np.arange(ny) + 0.5) * dx / 1000
        mine = [i for i in islands if xk[0] + 3 < i["x"] < xk[-1] - 3 and yk[0] + 3 < i["y"] < yk[-1] - 3 and not any(i["name"] == q["name"] for q in rows)]
        if not mine:
            continue
        land = h > 0
        rr, cc = np.nonzero(land)
        X, Y = xk[cc], yk[rr]
        best, who = np.full(len(rr), np.inf), np.full(len(rr), -1)
        for k, i in enumerate(mine):
            d = np.hypot(X - i["x"], Y - i["y"]) - np.sqrt(i["area_km2"] / np.pi)
            b = d < best
            best[b], who[b] = d[b], k
        who[best > 2.5] = -1                                          # land far from any drawn island belongs to none
        sl = slope_deg(h, dx)
        for k, i in enumerate(mine):
            m = who == k
            a = m.sum() * dx * dx / 1e6
            top = float(h[rr[m], cc[m]].max()) if m.any() else 0.0
            L = W = 0.0
            if m.sum() > 3:
                P = np.stack([Y[m], X[m]], 1)
                P = P - P.mean(0)
                ev, evec = np.linalg.eigh(np.cov(P.T))
                pr = P @ evec
                L, W = np.ptp(pr[:, 1]) + dx / 1000, np.ptp(pr[:, 0]) + dx / 1000
            rows.append(dict(name=i["name"], kind=i["kind"], written=i["area_km2"], sim=a, top=top, length=L, width=W, file=Path(r["file"]).name))
    return rows


def coast_stats(h, dx, mask):
    """Share of the coast that is cliff (ground steeper than 20 degrees within 200 m) and low (under 5 degrees), as in metrics.py."""
    land = (h > 0) & mask
    coast = land & ndi.binary_dilation(~land, np.ones((3, 3)))
    sl = slope_deg(h, dx)
    disc = np.hypot(*np.mgrid[-3:4, -3:4]) <= 200 / dx
    mx = ndi.maximum_filter(np.where(land, sl, 0), footprint=disc)[coast]
    return float((mx > 20).mean()), float((mx < 5).mean())


def vincentia_report(r):
    h, dx = r["h"], r["dx"]
    m = (h > 0) & (r["land_id"] == r["lands"].index("vincentia"))
    lab, n = ndi.label(m, np.ones((3, 3)))
    sizes = np.bincount(lab.ravel())[1:] * dx * dx / 1e6
    order = np.argsort(-sizes)
    out = dict(pieces=int((sizes > 0.05).sum()), areas=[float(sizes[k]) for k in order[:4]])
    if n >= 2:
        a, b = lab == order[0] + 1, lab == order[1] + 1
        out["channel_km"] = float(ndi.distance_transform_edt(~a)[b].min() * dx / 1000)
        for name, k in (("main", order[0]), ("cone", order[1])):
            rr, cc = np.nonzero(lab == k + 1)
            P = np.stack([rr, cc], 1) * dx / 1000.0
            P = P - P.mean(0)
            ev, evec = np.linalg.eigh(np.cov(P.T))
            pr = P @ evec
            out[name] = dict(area=float(sizes[k]), top=float(h[lab == k + 1].max()), length=float(np.ptp(pr[:, 1]) + dx / 1000), width=float(np.ptp(pr[:, 0]) + dx / 1000))
    out["cliff_share"], out["low_share"] = coast_stats(h, dx, m)
    return out


def classes(res, land_name="arc"):
    """How many islands of each size class a land holds (the arc land: the Kostati chain, its islets and the atoll trail)."""
    edges = [0.05, 0.5, 1, 5, 10, 30, 1e9]
    for r in res:
        if land_name not in r["lands"]:
            continue
        m = (r["h"] > 0) & (r["land_id"] == r["lands"].index(land_name))
        if not m.any():
            continue
        lab, n = ndi.label(m, np.ones((3, 3)))
        a = np.bincount(lab.ravel())[1:] * r["dx"] ** 2 / 1e6
        return {f"{edges[k]}-{edges[k + 1]}": int(((a >= edges[k]) & (a < edges[k + 1])).sum()) for k in range(len(edges) - 1)}, float(a.sum())
    return {}, 0.0


def main(argv):
    out_dir = ROOT / "out" / "planet" / "maps"
    if "--out" in argv:
        k = argv.index("--out")
        out_dir = Path(argv[k + 1])
        argv = argv[:k] + argv[k + 2:]
    files = argv or [str(ROOT / "out" / "planet" / "L0_64.npz")]
    res = load(files)
    out_dir.mkdir(parents=True, exist_ok=True)
    print(sheet(res, out_dir / "islands_vs_real.jpg", islands=drawn_islands()))
    rows = measure(res, drawn_islands())
    lines = ["island, kind, written km2, simulated km2, ratio, top m, length km, width km, file"]
    for q in rows:
        lines.append(f"{q['name']}, {q['kind']}, {q['written']:.2f}, {q['sim']:.2f}, {q['sim'] / max(q['written'], 1e-9):.2f}, {q['top']:.0f}, {q['length']:.1f}, {q['width']:.1f}, {q['file']}")
    (out_dir / "island_sizes.csv").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print("arc size classes (km2):", classes(res))
    for r in res:
        if "vincentia" in r["lands"] and ((r["h"] > 0) & (r["land_id"] == r["lands"].index("vincentia"))).any():
            print("New Vincentia:", vincentia_report(r))
            break


if __name__ == "__main__":
    main(sys.argv[1:])
