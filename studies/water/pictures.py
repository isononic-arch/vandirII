"""Pictures of West's water at 8 m (iteration 2). Every picture is stamped PROPOSAL.

    python3 -m studies.water.pictures map L1.npz WATER.npz OUT.jpg x_km,y_km,width_km [title]
    python3 -m studies.water.pictures pair L0.npz L1.npz WATER.npz OUT.jpg x_km,y_km,width_km [title]
    python3 -m studies.water.pictures real WATER.npz OUT.jpg x_km,y_km,width_km name:row,col[,width_km] ...

One painter for ours and the real places: hillshade (sun from the north-west, 45 degrees up) over one height palette;
water by kind (river, lake, sea, tidal reach, flats, marsh, rapids, falls). The real places' water is the ground at or
under mean sea level (sea and estuary at survey time) and their mapped rivers are not drawn, so the comparison is of
ground and valley shape at the same scale.
"""
from __future__ import annotations

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, LightSource
from scipy import ndimage as ndi

from sim.tectonics import ROOT

LAND = LinearSegmentedColormap.from_list("land", [(0.0, "#6f8f58"), (0.08, "#8fa86a"), (0.25, "#b9b77f"), (0.5, "#a68c6a"),
                                                  (0.8, "#8c7d74"), (1.0, "#e8e6e2")])
WATER = {1: "#2f6db5", 2: "#3d7cc9", 3: "#244f86", 4: "#3a86b8", 5: "#9fd3f0", 6: "#ffffff", 7: "#4e8a78", 8: "#a08a6a", 9: "#6f7f4a", 10: "#ddc99a"}
WNAME = {1: "river", 2: "lake", 3: "sea, low-water channel", 4: "tidal reach", 5: "rapids", 6: "falls", 7: "salt marsh", 8: "mud flats", 9: "fen", 10: "sand flats"}


def stamp(fig, text="PROPOSAL"):
    fig.text(0.995, 0.005, text, ha="right", va="bottom", fontsize=14, color="#b00020", weight="bold", alpha=0.85)


def paint(h, dx, kind=None, vmax=900.0, exag=2.0):
    ls = LightSource(315, 45)
    hs = ls.hillshade(np.nan_to_num(h), vert_exag=exag, dx=dx, dy=dx)
    rgb = LAND(np.clip(h / vmax, 0, 1))[..., :3]
    img = rgb * (0.35 + 0.75 * hs[..., None])
    if kind is not None:
        for k, col in WATER.items():
            m = kind == k
            if m.any():
                c = np.array(matplotlib.colors.to_rgb(col))
                a = 0.85 if k in (7, 8) else 1.0
                img[m] = (1 - a) * img[m] + a * c * (0.85 + 0.25 * hs[m, None])
    return np.clip(img, 0, 1)


def window(T, cx, cy, km):
    dx = int(T["dx"])
    half = km * 500.0
    r0 = int((cy * 1000 - half - T["z0"]) // dx)
    c0 = int((cx * 1000 - half - T["x0"]) // dx)
    n = int(km * 1000 / dx)
    return np.s_[max(r0, 0): r0 + n, max(c0, 0): c0 + n]


def water_kind(Wt, sl, chan_px=True):
    kind = Wt["kind"][sl].copy()
    return kind


def burn_width(Wt, sl, dx, kind):
    """Channels wider than a cell painted at their width from the vectors."""
    V = Wt["V"]
    x0 = float(Wt["x0"]) + sl[1].start * dx
    z0 = float(Wt["z0"]) + sl[0].start * dx
    ny, nx = kind.shape
    m = (V[:, 0] > x0) & (V[:, 0] < x0 + nx * dx) & (V[:, 1] > z0) & (V[:, 1] < z0 + ny * dx)
    V = V[m]
    out = np.where(np.isin(kind, (1, 4, 5, 6)), 0, kind)            # channels are drawn from their 1 m centrelines
    if len(V):
        r = ((V[:, 1] - z0) / dx).astype(int)
        c = ((V[:, 0] - x0) / dx).astype(int)
        for k in range(len(V)):
            w = int(V[k, 2] // dx)
            rr, cc = slice(max(r[k] - w, 0), r[k] + w + 1), slice(max(c[k] - w, 0), c[k] + w + 1)
            sub = out[rr, cc]
            sub[np.isin(sub, (0, 7, 8, 9, 10))] = int(V[k, 5]) if int(V[k, 5]) else 1   # channels over flats and marsh too
    return out


def legend(ax, kinds):
    from matplotlib.patches import Patch
    hs = [Patch(color=WATER[k], label=WNAME[k]) for k in sorted(kinds) if k in WATER]
    if hs:
        ax.legend(handles=hs, loc="lower left", fontsize=7, framealpha=0.8)


def cmd_map(l1, wfile, out, view, title=""):
    T, Wt = np.load(l1), np.load(wfile)
    cx, cy, km = (float(v) for v in view.split(","))
    sl = window(T, cx, cy, km)
    dx = float(T["dx"])
    kind = burn_width(Wt, sl, dx, Wt["kind"][sl])
    fig, ax = plt.subplots(figsize=(9, 9), dpi=100)
    ax.imshow(paint(Wt["h"][sl], dx, kind), interpolation="lanczos")
    ax.set_title(title or f"Water stage, 8 m ({km:g} km across)", fontsize=11)
    ax.set_xticks([])
    ax.set_yticks([])
    legend(ax, np.unique(kind))
    stamp(fig)
    fig.tight_layout()
    fig.savefig(out, pil_kwargs=dict(quality=82))


def cmd_pair(l0f, l1, wfile, out, view, title=""):
    L0, T, Wt = np.load(l0f), np.load(l1), np.load(wfile)
    cx, cy, km = (float(v) for v in view.split(","))
    dx = float(T["dx"])
    sl = window(T, cx, cy, km)
    # 64 m: interpolated ground, its river footprint and lakes
    s0 = window(L0, cx, cy, km)
    h0 = L0["h"][s0].astype(float)
    f = int(L0["dx"]) // int(dx)
    h0u = ndi.zoom(h0, f, order=3)
    k0 = np.zeros(h0.shape, np.int8)
    k0[L0["ocean"][s0]] = 3
    k0[L0["riv_lake"][s0] & ~L0["ocean"][s0]] = 2
    cls = L0["riv_class"][s0] if "riv_class" in L0.files else np.zeros(h0.shape)
    k0[(cls == 1) & (k0 == 0)] = 1
    q0 = L0["q"][s0] / 3.156e7
    k0[(q0 > 0.35) & (k0 == 0)] = 1
    k0u = np.kron(k0, np.ones((f, f), np.int8))
    kind = burn_width(Wt, sl, dx, Wt["kind"][sl])
    n = min(h0u.shape[0], kind.shape[0]), min(h0u.shape[1], kind.shape[1])
    fig, ax = plt.subplots(1, 2, figsize=(16, 8.4), dpi=100)
    ax[0].imshow(paint(h0u[:n[0], :n[1]], dx, k0u[:n[0], :n[1]]), interpolation="lanczos")
    ax[0].set_title(f"64 m whole map, interpolated (rivers over 0.35 m3/s life-size)", fontsize=10)
    ax[1].imshow(paint(Wt["h"][sl][:n[0], :n[1]], dx, kind[:n[0], :n[1]]), interpolation="lanczos")
    ax[1].set_title(f"8 m tile with the water stage", fontsize=10)
    for a in ax:
        a.set_xticks([])
        a.set_yticks([])
    legend(ax[1], np.unique(kind))
    fig.suptitle(title or f"{km:g} km across, centre x {cx:g}, y {cy:g} km", fontsize=12)
    stamp(fig)
    fig.tight_layout()
    fig.savefig(out, pil_kwargs=dict(quality=80))


def cmd_real(wfile, out, view, *reals):
    Wt = np.load(wfile)
    cx, cy, km = (float(v) for v in view.split(","))
    dx = float(Wt["dx"])
    sl = window(Wt, cx, cy, km)
    panels = [("Ours (8 m, water stage)", paint(Wt["h"][sl], dx, burn_width(Wt, sl, dx, Wt["kind"][sl])))]
    for spec in reals:
        name, pos = spec.split(":")
        p = [float(v) for v in pos.split(",")]
        d = np.load(ROOT / "out" / "water" / "real" / f"{name}.npz")
        h = d["h"].astype(float)
        n = int(km * 1000 / 8)
        r0, c0 = int(p[0]) - n // 2, int(p[1]) - n // 2
        r0, c0 = max(min(r0, h.shape[0] - n), 0), max(min(c0, h.shape[1] - n), 0)
        hh = h[r0:r0 + n, c0:c0 + n]
        kind = np.where(hh <= 0.3, 3, 0).astype(np.int8)
        from studies.water.yardsticks import ESTUARIES
        if name in ESTUARIES:                                      # flats and marsh by the same height rule as ours
            hw = ESTUARIES[name]["hw"]
            lab, _ = ndi.label(hh <= hw + 0.05)
            ids = np.unique(lab[kind == 3])
            joined = np.isin(lab, ids[ids > 0]) & (kind == 0)
            kind[joined & (hh > hw - 0.4)] = 7
            kind[joined & (hh <= hw - 0.4)] = 8
        panels.append((f"{name} ({str(d['note']).split(':')[0]})", paint(hh, 8.0, kind)))
    fig, ax = plt.subplots(1, len(panels), figsize=(6.2 * len(panels), 6.6), dpi=90)
    for a, (t, img) in zip(np.atleast_1d(ax), panels):
        a.imshow(img, interpolation="lanczos")
        a.set_title(t, fontsize=9)
        a.set_xticks([])
        a.set_yticks([])
    fig.suptitle(f"Same scale ({km:g} km across), same colours and light", fontsize=11)
    stamp(fig)
    fig.tight_layout()
    fig.savefig(out, pil_kwargs=dict(quality=78))


if __name__ == "__main__":
    a = sys.argv[1:]
    {"map": cmd_map, "pair": cmd_pair, "real": cmd_real}[a[0]](*a[1:])
