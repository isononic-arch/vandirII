"""The simulated islands beside the real ones they are modelled on, drawn by the same renderer, and measured.

    python3 -m studies.planet.islands [FILE.npz ...] [--out DIR]
        ->  DIR/islands_vs_real.jpg   side-by-side sheets, simulated beside real
            DIR/island_sizes.csv      each drawn island: written size, simulated size, height, length and width

FILE defaults to out/planet/L0_64.npz. Region results (L0_64_arc.npz, L0_64_vincentia.npz) work too: a panel
is drawn from whichever file covers it. The world is about 1/4.2 of real length, so each real frame is 4.2 times
wider than the simulated frame beside it. Real terrain comes from studies/reference/fetch.py (set "C" in places.json).
"""
from __future__ import annotations

import sys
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
# real place, simulated frame centre in world km, simulated frame width in km, heights tinted up to, rotate the real
# frame (quarter turns clockwise, so its north points the way the simulated chain runs), titles
PAIRS = [("lesser_antilles", (-4, 88), 196, 1500, -1, "The Lesser Antilles, Grenada (left) to Anguilla, turned so north is to the right (800 km)",
          "The island arc (196 km wide)"),
         ("st_kitts_nevis", (-101.4, -25.0), 15.2, 1200, 0, "St Kitts and Nevis (64 km wide)", "New Vincentia (15 km wide)"),
         ("leeward_north", (52, 76), 54, 1200, 0, "Northern Leewards: Guadeloupe corner to Anguilla (230 km wide)", "The arc's north-east end (54 km wide)"),
         ("grenadines", (-72.5, 84.5), 26, 900, -1, "The Grenadines, turned so north is to the right (110 km)", "The islet swarm (26 km wide)"),
         ("guadeloupe", (17, 94), 33, 1500, 0, "Guadeloupe and Marie-Galante (90 km wide)", "The two-part island (33 km wide)")]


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


def sheet(res, out, pairs=PAIRS):
    rows = [p for p in pairs if covering(res, p[1][0], p[1][1], p[2], p[2] * (0.45 if p[0] == "lesser_antilles" else 0.6))]
    fig, ax = plt.subplots(len(rows), 2, figsize=(16, 6.6 * len(rows)), dpi=110, squeeze=False)
    for row, (place, (cx, cy), wk, top, rot, t_real, t_sim) in enumerate(rows):
        rf = ROOT / "out" / "reference" / f"{place}.npz"
        if rf.exists():
            q = np.load(rf)
            rh, rdx = np.rot90(q["height"].astype(float), rot), float(q["cell_m"])
            ax[row, 0].imshow(maps.relief(rh, rh <= 0, rdx, top=top))
            hk = min(wk * rh.shape[0] / rh.shape[1], 0.45 * wk if place == "lesser_antilles" else 1e9)
        else:
            hk = wk * 0.7
        ax[row, 0].set_title("REAL: " + t_real, fontsize=10.5)
        r = covering(res, cx, cy, wk, hk)
        s = crop(r, cx, cy, wk, hk)
        ax[row, 1].imshow(maps.relief(s, s < 0, r["dx"], top=top / 1.6))
        ax[row, 1].set_title("SIMULATED (proposal): " + t_sim, fontsize=10.5)
        for a in ax[row]:
            a.set_xticks([]); a.set_yticks([])
    fig.suptitle(f"Simulated islands beside their real models. The world is about 1/{SCALE} of real length, so real frames are {SCALE} times wider.", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.985))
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
    """How many islands of each size class the arc holds."""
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
    print(sheet(res, out_dir / "islands_vs_real.jpg"))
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
