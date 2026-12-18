"""Pictures for studies/planet/harbours.py: whole-map score map, fault-strait close-up, New Vanton against its rivals."""
from __future__ import annotations

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LightSource

GROUPS = ["shelter", "depth", "anchorage", "access", "ground", "water", "hinterland", "position", "climate"]


def _relief(g, step=1):
    h = g.h[::step, ::step]
    water = g.water[::step, ::step]
    ls = LightSource(azdeg=315, altdeg=40)
    shade = ls.hillshade(np.where(water, 0, h), vert_exag=6, dx=g.dx * step, dy=g.dx * step)
    img = np.empty(h.shape + (3,), np.float32)
    land = np.clip(0.35 + 0.55 * shade, 0, 1)
    img[..., 0], img[..., 1], img[..., 2] = [land * c for c in (0.93, 0.93, 0.85)]
    d = np.clip(-h / 120.0, 0, 1)
    sea = np.stack([0.62 - 0.42 * d, 0.76 - 0.40 * d, 0.90 - 0.30 * d], -1)
    img[water] = sea[water]
    return img


def _extent(g, step=1):
    x0 = g.x0 / 1000.0
    y0 = g.z0 / 1000.0
    return [x0, x0 + g.nx * g.dx / 1000.0, y0 + g.ny * g.dx / 1000.0, y0]


def make(g, S, R, out):
    os.makedirs(out, exist_ok=True)
    xy = np.c_[S["x"], S["y"]]
    nvi = R["nvi"]
    score = S["score"]
    vmin, vmax = 0.2, 0.75

    # 1. whole map
    fig, ax = plt.subplots(figsize=(11, 11), dpi=120)
    ax.imshow(_relief(g, 2), extent=_extent(g), interpolation="bilinear")
    sc = ax.scatter(S["x"], S["y"], c=score, s=5, cmap="plasma", vmin=vmin, vmax=vmax, linewidths=0)
    for n, i in enumerate(R["top_all"][:25], 1):
        ax.annotate(str(n), (S["x"][i], S["y"][i]), fontsize=8, fontweight="bold", color="white", ha="center", va="center",
                    bbox=dict(boxstyle="circle,pad=0.18", fc="#222", ec="white", lw=0.8))
    ax.plot(*[[v] for v in (S["x"][nvi], S["y"][nvi])], marker="*", ms=16, mfc="#ffd400", mec="k", ls="")
    ax.annotate("New Vanton", (S["x"][nvi], S["y"][nvi]), xytext=(-70, -40), textcoords="offset points", fontsize=9, fontweight="bold",
                arrowprops=dict(arrowstyle="-", lw=0.8))
    ax.set_xlim(-121, 109)
    ax.set_ylim(133, -96)
    ax.set_xlabel("x km east")
    ax.set_ylabel("y km south")
    ax.set_title("Harbour and city-site score of every coast (whole map). Numbers: best 25 sites, 10 km apart", fontsize=11)
    cb = fig.colorbar(sc, ax=ax, shrink=0.5, pad=0.01)
    cb.set_label("overall score (0 to 1)")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "harbours_whole_map.jpg"), pil_kwargs=dict(quality=88))
    plt.close(fig)

    # 2. fault-strait close-up
    box = (-100.0, -35.0, -62.0, -6.0)
    r0, c0 = g.rc(box[0], box[2])
    r1, c1 = g.rc(box[1], box[3])
    sub = _relief(g, 1)[r0:r1, c0:c1]
    ext = [box[0], box[1], box[3], box[2]]
    fig, ax = plt.subplots(figsize=(12, 10), dpi=120)
    ax.imshow(sub, extent=ext, interpolation="bilinear")
    m = (S["x"] > box[0]) & (S["x"] < box[1]) & (S["y"] > box[2]) & (S["y"] < box[3])
    sc = ax.scatter(S["x"][m], S["y"][m], c=score[m], s=16, cmap="plasma", vmin=vmin, vmax=vmax, linewidths=0)
    names = {}
    for n, i in enumerate(R["top_str"][:10], 1):
        names[i] = n
        ax.annotate(str(n), (S["x"][i], S["y"][i]), fontsize=9, fontweight="bold", color="white", ha="center", va="center",
                    bbox=dict(boxstyle="circle,pad=0.2", fc="#222", ec="white", lw=0.8))
    ax.plot([S["x"][nvi]], [S["y"][nvi]], marker="*", ms=20, mfc="#ffd400", mec="k", ls="")
    ax.annotate("New Vanton", (S["x"][nvi], S["y"][nvi]), xytext=(-60, -30), textcoords="offset points", fontsize=10,
                fontweight="bold", arrowprops=dict(arrowstyle="-", lw=0.8))
    sr, scx = S["_key"]["strait"]
    sx, sy = g.xy(sr, scx)
    ax.plot([sx], [sy], marker="P", ms=12, mfc="white", mec="k", ls="")
    ax.annotate("narrowest point of the fault strait", (sx, sy), xytext=(10, -22), textcoords="offset points", fontsize=9)
    ax.set_xlim(box[0], box[1])
    ax.set_ylim(box[3], box[2])
    ax.set_title("Fault-strait region: best 10 sites within 40 km sailing of the strait (numbered), coloured by score", fontsize=11)
    cb = fig.colorbar(sc, ax=ax, shrink=0.6, pad=0.01)
    cb.set_label("overall score (0 to 1)")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "harbours_strait_closeup.jpg"), pil_kwargs=dict(quality=88))
    plt.close(fig)

    # 3. New Vanton against its three strongest rivals, measure by measure
    riv = [i for i in R["top_far"][:3]]
    sites = [nvi] + riv
    labels = ["New Vanton"] + [f"Rival {k + 1} ({S['x'][i]:.0f}, {S['y'][i]:.0f})" for k, i in enumerate(riv)]
    cols = ["#d95f02", "#1b6ca8", "#4a9d8f", "#7a7a7a"]
    fig, ax = plt.subplots(figsize=(10, 6), dpi=120)
    w = 0.2
    pos = np.arange(len(GROUPS))
    for k, (i, lab) in enumerate(zip(sites, labels)):
        v = [S["sc_" + gname][i] for gname in GROUPS]
        ax.barh(pos + (1.5 - k) * w, v, height=w, color=cols[k], label=f"{lab}, total {S['score'][i]:.2f}")
    ax.set_yticks(pos)
    ax.set_yticklabels(GROUPS)
    ax.invert_yaxis()
    ax.set_xlim(0, 1.05)
    ax.set_xlabel("score on the measure (0 to 1)")
    ax.set_title("New Vanton against the three strongest rival sites, measure by measure")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=2, fontsize=8, frameon=False)
    ax.grid(axis="x", alpha=0.25)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "harbours_new_vanton_vs_rivals.jpg"), pil_kwargs=dict(quality=88))
    plt.close(fig)
