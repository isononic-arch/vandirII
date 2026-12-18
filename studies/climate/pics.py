"""Before and after pictures of the climate proposal (PROPOSAL study; see studies/climate/README.md).

    python3 -m studies.climate.pics BEFORE_L0 BEFORE_VEG AFTER_L0 AFTER_VEG [OUT_DIR] [LABEL_AFTER]
        -> OUT_DIR/<area>_<field>.jpg  (default studies/climate/pics)

Fields: rain (with rain lines drawn), annual mean temperature, warmest month, coldest month, snow (days under snow, and
snow that outlasts the summer in red), vegetation. Areas: the whole map, South-west, North, East. Each picture holds
the two runs side by side on the same colour scale, and (except vegetation) the change cell by cell.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

from sim import veg
from studies.veg import maps as vmaps

AREAS = {"whole": (None, "Whole map"), "southwest": ((-98, -40, -7, 48), "South-west"),
         "north": ((-94, -30, -88, -35), "North"), "east": ((-17, 70, -55, 37), "East")}
FIELDS = {
    "rain": ("Rain, m a year", "YlGnBu", 0.1, 5.0, True),
    "temp": ("Annual mean temperature, C", "RdYlBu_r", -6, 28, False),
    "tw": ("Warmest month, C", "RdYlBu_r", 0, 30, False),
    "tc": ("Coldest month, C", "RdYlBu_r", -14, 26, False),
    "snow": ("Days under snow (red: snow that outlasts the summer)", "Blues", 0, 300, False),
}
RAIN_LINES = [0.25, 0.35, 0.5, 0.75, 1.0, 1.5, 2.5]


def field(d, out, key):
    if key in ("rain", "temp"):
        a = d[key].astype(np.float32).copy()
        if key == "temp":
            a[d["ocean"]] = np.nan
        return a
    k = {"snow": "snowd"}.get(key, key)
    a = np.full(tuple(out["shape"]), np.nan, np.float32)
    a.ravel()[out["flat"]] = out["drivers"][k]
    a[d["ocean"]] = np.nan
    return a


def crop_sl(d, box):
    x0, z0, dx = float(d["x0"]) / 1000, float(d["z0"]) / 1000, float(d["dx"]) / 1000
    ny, nx = d["h"].shape
    if box is None:
        return slice(0, ny), slice(0, nx)
    a, b, c, e = box
    return (slice(max(0, int((c - z0) / dx)), min(ny, int((e - z0) / dx))), slice(max(0, int((a - x0) / dx)), min(nx, int((b - x0) / dx))))


def draw(runs, area, key, path, labels):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm, Normalize

    box, title = AREAS[area]
    step = 3 if box is None else 1
    d0 = runs[0][0]
    sl = crop_sl(d0, box)
    dxk = float(d0["dx"]) / 1000 * step
    ext = None
    panels = []
    for d, out in runs:
        if key == "veg":
            cfg = veg.load_cfg()
            img = vmaps.veg_rgb(out, cfg, sl, d, step=step)
            panels.append(("rgb", img, None))
            continue
        a = field(d, out, key)[sl][::step, ::step]
        extra = None
        if key == "snow":
            p = np.full(tuple(out["shape"]), np.nan, np.float32)
            p.ravel()[out["flat"]] = out["drivers"]["perm"]
            extra = p[sl][::step, ::step]
        panels.append(("val", a, extra))
    hgt, wid = panels[0][1].shape[:2]
    x0 = float(d0["x0"]) / 1000 + sl[1].start * float(d0["dx"]) / 1000
    y0 = float(d0["z0"]) / 1000 + sl[0].start * float(d0["dx"]) / 1000
    ext = [x0, x0 + wid * dxk, y0 + hgt * dxk, y0]
    pw = 5.0 if box is not None else 5.4
    ph = pw * hgt / wid
    npan = 2 if key == "veg" else 3
    fig, axs = plt.subplots(1, npan, figsize=(npan * pw + 1.6, ph + 0.9), dpi=110 if box is None else 95)
    name = "Vegetation (shares of every community blended)" if key == "veg" else FIELDS[key][0]
    fig.suptitle(f"{title}: {name}. PROPOSAL", fontsize=11)
    im = None
    for ax, (kind, a, extra), lab in zip(axs, panels, labels):
        if kind == "rgb":
            ax.imshow(a, extent=ext, interpolation="lanczos")
        else:
            _, cmap, lo, hi, log = FIELDS[key]
            norm = LogNorm(lo, hi) if log else Normalize(lo, hi)
            cm = plt.get_cmap(cmap).copy()
            cm.set_bad("#d9d4c7")
            im = ax.imshow(np.ma.masked_invalid(a), extent=ext, cmap=cm, norm=norm, interpolation="nearest")
            if key == "rain":
                cs = ax.contour(np.linspace(ext[0], ext[1], a.shape[1]), np.linspace(ext[3], ext[2], a.shape[0]), a, RAIN_LINES,
                                colors="k", linewidths=0.45)
                ax.clabel(cs, fontsize=6, fmt="%g")
                land = d0["h"][sl][::step, ::step] > 0
                ax.contour(np.linspace(ext[0], ext[1], a.shape[1]), np.linspace(ext[3], ext[2], a.shape[0]), land.astype(float), [0.5],
                           colors="#7a3b00", linewidths=0.5)
            if extra is not None:
                ax.contour(np.linspace(ext[0], ext[1], a.shape[1]), np.linspace(ext[3], ext[2], a.shape[0]), np.nan_to_num(extra), [0.5],
                           colors="red", linewidths=0.8)
        ax.set_title(lab, fontsize=10)
        ax.tick_params(labelsize=7)
        ax.set_xlabel("x km (east)", fontsize=7)
    axs[0].set_ylabel("y km (south)", fontsize=7)
    if im is not None:
        cb = fig.colorbar(im, ax=list(axs[:2]), shrink=0.8, pad=0.01)
        cb.ax.tick_params(labelsize=7)
    if npan == 3:                                                    # the change, cell by cell
        a0, a1 = panels[0][1], panels[1][1]
        ax = axs[2]
        if key == "rain":
            dif, norm, lab = a1 / np.maximum(a0, 1e-3), LogNorm(0.5, 2.0), "After / before"
        else:
            lim = {"snow": 60.0}.get(key, 4.0)
            dif, norm, lab = a1 - a0, Normalize(-lim, lim), "After minus before"
        cm = plt.get_cmap("BrBG" if key == "rain" else ("RdBu" if key == "snow" else "RdBu_r")).copy()
        cm.set_bad("#d9d4c7")
        im2 = ax.imshow(np.ma.masked_invalid(dif), extent=ext, cmap=cm, norm=norm, interpolation="nearest")
        ax.set_title(lab, fontsize=10)
        ax.tick_params(labelsize=7)
        ax.set_xlabel("x km (east)", fontsize=7)
        cb = fig.colorbar(im2, ax=ax, shrink=0.8, pad=0.01)
        cb.ax.tick_params(labelsize=7)
    fig.savefig(path, bbox_inches="tight", pil_kwargs={"quality": 80, "optimize": True})
    plt.close(fig)
    kb = Path(path).stat().st_size / 1024
    if kb > 300:                                                     # keep each picture under about 300 KB
        from PIL import Image
        im = Image.open(path)
        im = im.resize((int(im.width * 0.8), int(im.height * 0.8)), Image.LANCZOS)
        im.save(path, quality=75, optimize=True)
    return Path(path)


def main(a):
    b0, v0, b1, v1 = (Path(x) for x in a[:4])
    outdir = Path(a[4]) if len(a) > 4 else Path(__file__).parent / "pics"
    lab_after = a[5] if len(a) > 5 else "After: climate proposal on"
    outdir.mkdir(parents=True, exist_ok=True)
    runs = [(np.load(b0, allow_pickle=True), veg.load(v0)), (np.load(b1, allow_pickle=True), veg.load(v1))]
    for area in AREAS:
        for key in list(FIELDS) + ["veg"]:
            p = draw(runs, area, key, outdir / f"{area}_{key}.jpg", ["Before: today's climate", lab_after])
            print(p, f"{p.stat().st_size / 1024:.0f} KB")


if __name__ == "__main__":
    main(sys.argv[1:])
