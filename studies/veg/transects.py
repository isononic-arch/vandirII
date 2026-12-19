"""Transects: height, the main drivers and the changing community mix along a line across a land.

    python3 -m studies.veg.transects      ->  out/veg/transect_*.jpg
"""

from __future__ import annotations

import numpy as np
from matplotlib.colors import to_rgb
from scipy import ndimage as ndi

from sim import veg

LINES = {   # name: (x0, y0, x1, y1) world km, title
    "west": ((-93, -27, -40, -14), "West: wet north-west coast, over the range, into the rain shadow (Vancouver Island to Sequim, Brittany)"),
    "east": ((-15, -12, 28, 33), "East: the wet mountain front, across the dry basin to the dry-summer south coast (Colchis, eastern Washington, the Meseta)"),
    "southwest": ((-96, 0, -50, 42), "South-west: wet north-west to dry south-east (Madeira's north side to Gran Canaria's south)"),
    "north": ((-92, -72, -36, -42), "North: fjord coast, over the fjell, into the lee (western Norway to the Oslofjord lowland)"),
}


def sample(out, d, line, n=600):
    x0, y0, x1, y1 = line
    xs, ys = np.linspace(x0, x1, n), np.linspace(y0, y1, n)
    dx = float(out["dx"])
    r = (ys * 1000 - float(out["z0"])) / dx - 0.5
    c = (xs * 1000 - float(out["x0"])) / dx - 0.5
    ri, ci = np.round(r).astype(int), np.round(c).astype(int)
    ny, nx = out["shape"]
    cell = ri * nx + ci
    j = np.searchsorted(out["flat"], cell)
    j = np.minimum(j, out["flat"].size - 1)
    ok = out["flat"][j] == cell
    h = ndi.map_coordinates(d["h"], [r, c], order=1)
    dist = np.hypot(xs - x0, ys - y0)
    get = lambda k: np.where(ok, out["drivers"][k][j], np.nan)
    shares = np.where(ok[None, :], out["mix"][:, j].astype(np.float32) / 250.0, 0)
    return dict(dist=dist, h=h, ok=ok, shares=shares, canopy=np.where(ok, out["canopy"][j], np.nan),
                **{k: get(k) for k in ("tw", "tc", "pe", "alpha", "sshare", "fog", "expo", "snowd")})


def plot(name, line, title, out, d, cfg):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    s = sample(out, d, line)
    names = list(out["names"])
    tot = s["shares"].sum(1)
    top = [i for i in np.argsort(tot)[::-1][:12] if tot[i] > 0.5]
    fig, axs = plt.subplots(4, 1, figsize=(13, 10.5), sharex=True, gridspec_kw={"height_ratios": [2.2, 1.2, 1.2, 2.4]}, facecolor="#f6f2e8")
    x = s["dist"]
    ax = axs[0]
    ax.fill_between(x, 0, np.maximum(s["h"], 0), color="#b9a888")
    ax.fill_between(x, np.minimum(s["h"], 0), 0, color="#6fa2c9")
    ax2 = ax.twinx()
    ax2.plot(x, s["canopy"], color="#1f5a2e", lw=1.2)
    ax2.set_ylim(0, 1.05)
    ax2.set_ylabel("tree canopy (green line)", fontsize=8, color="#1f5a2e")
    ax.set_ylabel("height m")
    ax.set_title(title, fontsize=11, loc="left")
    ax = axs[1]
    ax.plot(x, s["tw"], color="#c0392b", label="warmest month C")
    ax.plot(x, s["tc"], color="#2c5fb3", label="coldest month C")
    ax.axhline(10, color="#c0392b", lw=0.5, ls=":")
    ax.legend(fontsize=7, loc="upper right", ncol=2)
    ax.set_ylabel("C")
    ax = axs[2]
    ax.plot(x, s["pe"], color="#2166ac", label="rain + fog drip, m a year")
    ax.plot(x, s["alpha"], color="#8c510a", label="water demand met (alpha)")
    ax.plot(x, s["sshare"], color="#7b3294", label="summer share of rain")
    ax.plot(x, s["fog"], color="#5e8ca8", ls="--", label="fog belt")
    ax.legend(fontsize=7, loc="upper right", ncol=4)
    ax = axs[3]
    cols = [to_rgb(cfg["communities"][names[i]]["colour"]) for i in top]
    other = np.clip(1 - s["shares"][top].sum(0), 0, 1) * s["ok"]
    ax.stackplot(x, *[s["shares"][i] for i in top], other, colors=cols + [(0.85, 0.85, 0.85)],
                 labels=[cfg["communities"][names[i]]["label"] for i in top] + ["other"])
    ax.set_ylim(0, 1)
    ax.set_ylabel("community share")
    ax.set_xlabel("km along the line")
    ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(1.0, 1.0), frameon=False)
    fig.text(0.01, 0.005, "PROPOSAL. Vegetation stage at 64 m; shares of each community along the line.", fontsize=8, color="#444")
    fig.tight_layout(rect=(0, 0.01, 1, 1))
    fig.savefig(veg.OUT / f"transect_{name}.jpg", dpi=110, facecolor=fig.get_facecolor())
    plt.close(fig)


def main():
    cfg = veg.load_cfg()
    out = veg.load(veg.OUT / "veg_64.npz")
    d = np.load(veg.L0)
    for name, (line, title) in LINES.items():
        plot(name, line, title, out, d, cfg)
    print("transects written")


if __name__ == "__main__":
    main()
