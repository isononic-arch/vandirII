"""Numbers, pictures, seams and the blind line-up for the fine-relief study.

Writes into out/relief/ (not in git): numbers_<tile>.csv and table_<tile>.md, sheet_<tile>.jpg, oblique_<tile>.jpg,
lineup_<tile>.jpg with lineup_key.md, seams.md and seams.jpg, spectra.jpg, patches_<tile>.jpg. Small copies of the chosen
pictures go to studies/relief/pictures/ by hand (see README).
"""

from __future__ import annotations

import csv
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy import ndimage as ndi

from sim import maps
from studies.relief import measure as ms
from studies.relief import real, tiles
from studies.relief.places import places

OUT = tiles.OUT
CANDS = ["start", "A", "B", "C", "D"]
LABEL = {"start": "Start: 64 m upsampled", "A": "A: process only", "B": "B: real detail transfer", "C": "C: hybrid (B, then A)",
         "D": "D: shaped noise"}
KIND = {"west": "west", "north": "north", "east": "east"}
TOP = {"west": 1650.0, "north": 1700.0, "east": 1000.0}


def inner_of(t):
    return tiles.inner(t)


def sources(tile, tag=""):
    """name -> (h, sea, lake or None, label) for the inner square of every candidate run, and the tile's real places."""
    t = tiles.load(tile)
    sl = inner_of(t)
    out = {}
    for c in CANDS:
        p = OUT / f"res_{tile}_{c}{tag}.npz"
        if not p.exists():
            continue
        r = np.load(p)
        h = (r["surf"] if "surf" in r.files else r["h"]).astype(np.float64)[sl]
        lake = r["lake"][sl] if "lake" in r.files else None
        out[c] = (h, t["ocean"][sl], lake, LABEL[c])
    for role in ("yard", "src"):
        for p in places(KIND.get(tile, "west"), role):
            try:
                h, sea = real.load(p["name"])
            except FileNotFoundError:
                continue
            lab = ("Real: " if role == "yard" else "Source: ") + p["name"].replace("_", " ")
            out[p["name"]] = (h.astype(np.float64), sea, None, lab)
    return out, t


def _measure(job):
    name, h, sea, lake = job
    m, curves = ms.measure(h, sea, 8.0, lake)
    return name, m, curves


def numbers(tile, tag=""):
    src, t = sources(tile, tag)
    jobs = [(n, h, s, l) for n, (h, s, l, _) in src.items()]
    with ProcessPoolExecutor(3) as ex:
        res = list(ex.map(_measure, jobs))
    rows, curves = [], {}
    for name, m, cv in res:
        info = OUT / f"res_{tile}_{name}{tag}.json"
        r = dict(source=name, label=src[name][3])
        if info.exists():
            j = json.loads(info.read_text())
            r.update(wall_s=j["wall_s"], peak_rss_mb=j["peak_rss_mb"])
        r.update({k: (round(float(v), 4) if isinstance(v, (float, int, np.floating, np.integer)) else v) for k, v in m.items()})
        rows.append(r)
        curves[name] = cv
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(OUT / f"numbers_{tile}{tag}.csv", "w", newline="") as f:
        w = csv.DictWriter(f, keys)
        w.writeheader()
        w.writerows(rows)
    show = ["label"] + ms.SHOW
    lines = ["| " + " | ".join(show) + " |", "|" + "---|" * len(show)]
    for r in rows:
        lines.append("| " + " | ".join(_fmt(r.get(k)) for k in show) + " |")
    (OUT / f"table_{tile}{tag}.md").write_text("\n".join(lines) + "\n")
    np.save(OUT / f"curves_{tile}{tag}.npy", curves, allow_pickle=True)
    print("\n".join(lines))
    return rows, curves


def _fmt(v):
    if v is None:
        return ""
    if isinstance(v, float):
        return f"{v:.3g}"
    return str(v)


# ---------------------------------------------------------------- pictures

def relief_img(h, sea, top):
    return maps.relief(np.where(sea, np.minimum(h, -0.5), h), sea, 8.0, top=top)


def best_window(h, sea, n, like=None):
    """An n x n window that is all land, with 1 km relief closest to `like` (or the most relief)."""
    land = ~sea
    ii = np.pad(land.cumsum(0).cumsum(1), ((1, 0), (1, 0)))
    step = max(n // 4, 1)
    best, score = None, None
    for r in range(0, h.shape[0] - n + 1, step):
        for c in range(0, h.shape[1] - n + 1, step):
            f = (ii[r + n, c + n] - ii[r, c + n] - ii[r + n, c] + ii[r, c]) / n / n
            if f < 0.98:
                continue
            w = h[r:r + n, c:c + n]
            rel = float(np.percentile(w, 95) - np.percentile(w, 5))
            s = -rel if like is None else abs(rel - like)
            if score is None or s < score:
                best, score = (r, c), s
    return best or (0, 0)


def windows(tile, src):
    """The 4 km and 1 km close-ups: fixed for the simulated tile, matched in relief for each real place."""
    h0 = src.get("A", src.get("start"))[0]
    sea0 = src.get("A", src.get("start"))[1]
    r4, c4 = best_window(h0, sea0, 500, like=None if tile != "north" else None)
    w = h0[r4:r4 + 500, c4:c4 + 500]
    rel4 = float(np.percentile(w, 95) - np.percentile(w, 5))
    r1, c1 = best_window(w, sea0[r4:r4 + 500, c4:c4 + 500], 125)
    out = {}
    for name, (h, sea, _, _) in src.items():
        if name in CANDS:
            out[name] = ((r4, c4), (r4 + r1, c4 + c1))
        else:
            a = best_window(h, sea, 500, rel4)
            b = best_window(h[a[0]:a[0] + 500, a[1]:a[1] + 500], sea[a[0]:a[0] + 500, a[1]:a[1] + 500], 125)
            out[name] = (a, (a[0] + b[0], a[1] + b[1]))
    return out


def sheet(tile, tag=""):
    src, t = sources(tile, tag)
    yards = [p["name"] for p in places(KIND[tile], "yard") if p["name"] in src]
    rows = yards[:2] + [c for c in CANDS if c in src]
    win = windows(tile, src)
    top = TOP[tile]
    fig, ax = plt.subplots(len(rows), 3, figsize=(10.5, 3.6 * len(rows)))
    for i, n in enumerate(rows):
        h, sea, _, lab = src[n]
        (r4, c4), (r1, c1) = win[n]
        img = relief_img(h, sea, top)
        ax[i, 0].imshow(img[::4, ::4], extent=[0, 16, 16, 0])
        ax[i, 0].add_patch(plt.Rectangle((c4 * 8 / 1000, r4 * 8 / 1000), 4, 4, fill=False, ec="r", lw=1))
        sub = relief_img(h[r4:r4 + 500, c4:c4 + 500], sea[r4:r4 + 500, c4:c4 + 500], top)
        ax[i, 1].imshow(sub, extent=[0, 4, 4, 0])
        ax[i, 1].add_patch(plt.Rectangle(((c1 - c4) * 8 / 1000, (r1 - r4) * 8 / 1000), 1, 1, fill=False, ec="r", lw=1))
        sub1 = relief_img(h[r1:r1 + 125, c1:c1 + 125], sea[r1:r1 + 125, c1:c1 + 125], top)
        ax[i, 2].imshow(sub1, extent=[0, 1, 1, 0], interpolation="nearest")
        ax[i, 0].set_ylabel(lab, fontsize=11)
        for a in ax[i]:
            a.set_xticks([]); a.set_yticks([])
    ax[0, 0].set_title("16 km"); ax[0, 1].set_title("4 km (red box at left)"); ax[0, 2].set_title("1 km, 8 m pixels")
    fig.suptitle(f"{tile.capitalize()} tile: real places (top) and candidates, same colours (0 to {top:.0f} m) and light",
                 fontsize=12, y=0.995)
    fig.tight_layout()
    p = OUT / f"sheet_{tile}{tag}.jpg"
    fig.savefig(p, dpi=62, pil_kwargs={"quality": 80})
    plt.close(fig)
    return p


def oblique_sheet(tile, tag=""):
    from studies.planet.oblique import oblique
    src, t = sources(tile, tag)
    win = windows(tile, src)
    yards = [p["name"] for p in places(KIND[tile], "yard") if p["name"] in src]
    names = yards[:1] + [c for c in ("A", "B", "C", "D") if c in src]
    ims = []
    for n in names:
        h, sea, _, lab = src[n]
        (r4, c4), _ = win[n]
        hh = np.where(sea, np.minimum(h, 0), h)[r4:r4 + 500, c4:c4 + 500][::2, ::2]
        ss = sea[r4:r4 + 500, c4:c4 + 500][::2, ::2]
        lo = float(np.percentile(hh, 1))
        rgb = relief_img(hh, ss, TOP[tile])
        im, _ = oblique(hh - lo, np.maximum(hh - lo, 0), rgb, 16.0, from_deg=215, pitch_deg=32, vert=1.0, base_m=-30)
        im = im.resize((int(im.width * 0.62), int(im.height * 0.62)))
        d = ImageDraw.Draw(im)
        d.rectangle([0, 0, im.width, 22], fill=(255, 255, 255))
        d.text((6, 4), f"{lab}  (4 km, true scale, from the south-west)", fill=(0, 0, 0), font=_font(15))
        ims.append(im)
    W = max(i.width for i in ims)
    cols = 2
    rows_ = (len(ims) + 1) // 2
    Hs = [max(ims[k].height for k in range(r * cols, min((r + 1) * cols, len(ims)))) for r in range(rows_)]
    canvas = Image.new("RGB", (W * cols, sum(Hs)), (255, 255, 255))
    y = 0
    for r in range(rows_):
        for c in range(cols):
            k = r * cols + c
            if k < len(ims):
                canvas.paste(ims[k], (c * W, y))
        y += Hs[r]
    p = OUT / f"oblique_{tile}{tag}.jpg"
    canvas.save(p, quality=78)
    return p


def _font(size):
    for f in ("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", "/usr/share/fonts/dejavu/DejaVuSans.ttf"):
        if Path(f).exists():
            return ImageFont.truetype(f, size)
    return ImageFont.load_default()


def lineup(tiles_=("west", "north", "east"), tag=""):
    """One sheet of shuffled 4 km panels per tile (real yardsticks and the four candidates, colour stretched per panel so
    height does not give the answer away); the key goes to a separate file."""
    key = ["# Blind line-up key", "", "Open only after judging `lineup.jpg`. Each panel is 4 x 4 km at 8 m.", ""]
    rows = []
    rng = np.random.default_rng(20261218)
    for tile in tiles_:
        src, t = sources(tile, tag)
        win = windows(tile, src)
        names = [p["name"] for p in places(KIND[tile], "yard") if p["name"] in src] + [c for c in ("A", "B", "C", "D") if c in src]
        rng.shuffle(names)
        panels = []
        for n in names:
            h, sea, _, lab = src[n]
            (r4, c4), _ = win[n]
            hh, ss = h[r4:r4 + 500, c4:c4 + 500], sea[r4:r4 + 500, c4:c4 + 500]
            lo, hi = float(np.percentile(hh[~ss], 1)) if (~ss).any() else 0, float(hh.max())
            img = maps.relief(np.where(ss, -1, np.clip((hh - lo) / max(hi - lo, 1), 0, 1) * 1000), ss, 8.0, top=1000)
            # light from the stretched heights would differ; use the true heights for light
            shade = maps.shade(np.where(ss, 0, hh), 8.0, 1.0)[..., None]
            img = np.where(ss[..., None], img, np.clip(img / np.maximum(maps.shade(np.where(ss, 0, np.clip((hh - lo) / max(hi - lo, 1), 0, 1) * 1000), 8.0, 1.0)[..., None], 0.05) * shade, 0, 1))
            panels.append((n, lab, (np.clip(img, 0, 1) * 255).astype(np.uint8)[::2, ::2]))
        rows.append((tile, panels))
        key.append(f"## {tile.capitalize()}")
        key.append("")
        for k, (n, lab, _) in enumerate(panels, 1):
            key.append(f"- {tile[0].upper()}{k}: {lab}")
        key.append("")
    size = 250
    ncol = max(len(p) for _, p in rows)
    canvas = Image.new("RGB", (ncol * (size + 8) + 8, len(rows) * (size + 34) + 8), (255, 255, 255))
    d = ImageDraw.Draw(canvas)
    for i, (tile, panels) in enumerate(rows):
        for k, (n, lab, img) in enumerate(panels):
            x, y = 8 + k * (size + 8), 8 + i * (size + 34)
            canvas.paste(Image.fromarray(img).resize((size, size)), (x, y + 24))
            d.text((x, y + 2), f"{tile[0].upper()}{k + 1}", fill=(0, 0, 0), font=_font(18))
    p = OUT / f"lineup{tag}.jpg"
    canvas.save(p, quality=80)
    (OUT / f"lineup_key{tag}.md").write_text("\n".join(key) + "\n")
    return p


def spectra(tiles_=("west", "north", "east"), tag=""):
    fig, ax = plt.subplots(2, len(tiles_), figsize=(5.2 * len(tiles_), 8.5))
    col = {"start": "0.5", "A": "#c0392b", "B": "#2471a3", "C": "#8e44ad", "D": "#d68910"}
    for j, tile in enumerate(tiles_):
        p = OUT / f"curves_{tile}{tag}.npy"
        if not p.exists():
            continue
        cv = np.load(p, allow_pickle=True).item()
        yards = {q["name"] for q in places(KIND[tile], "yard")}
        for n, c in cv.items():
            if n not in col and n not in yards:
                continue
            st = dict(color=col.get(n, "k"), lw=2 if n in col else 1.2, ls="-" if n in col else "--", label=LABEL.get(n, "real: " + n))
            k, pw = c["spec_fine"]
            ax[0, j].loglog(1 / k, pw * k ** 2, **st)
            sh = c["slope_hist"]
            ax[1, j].plot(np.arange(0.5, 80), np.cumsum(sh), **st)
        ax[0, j].invert_xaxis()
        ax[0, j].set(title=f"{tile.capitalize()}: height spectrum (x k^2)", xlabel="wavelength (m)")
        ax[1, j].set(title="slope distribution", xlabel="slope (degrees)", ylabel="share of land flatter", xlim=(0, 70))
        ax[0, j].legend(fontsize=7)
    fig.tight_layout()
    out = OUT / f"spectra{tag}.jpg"
    fig.savefig(out, dpi=60, pil_kwargs={"quality": 80})
    plt.close(fig)
    return out


def patches_map(tile, tag=""):
    """Where B's patches came from: one colour per real place, and the rotation each was given."""
    p = OUT / f"res_{tile}_B{tag}.npz"
    if not p.exists():
        return None
    r = np.load(p)
    rec = r["patches"]
    names = [q["name"] for q in places(KIND[tile], "src")]
    t = tiles.load(tile)
    fig, ax = plt.subplots(1, 2, figsize=(13, 6.3))
    cols = plt.cm.tab10(np.arange(len(names)))
    S = 500.0
    for i, j, k, rs, cs, mir, phi in rec:
        x, y = (i * S - t["x0"]) / 1000, (j * S - t["z0"]) / 1000
        ax[0].add_patch(plt.Rectangle((x - 0.25, y - 0.25), 0.5, 0.5, color=cols[int(k)], alpha=0.8))
        ax[0].plot([x, x + 0.2 * np.cos(np.radians(phi))], [y, y + 0.2 * np.sin(np.radians(phi))], "k-", lw=0.5)
    ny, nx = t["h0"].shape
    ax[0].set(xlim=(0, nx * 8 / 1000), ylim=(ny * 8 / 1000, 0), title="Source of each 500 m patch, with its turn", aspect="equal")
    for k, n in enumerate(names):
        ax[0].plot([], [], "s", color=cols[k], label=n)
    ax[0].legend(fontsize=8, loc="lower left")
    ax[1].imshow(r["detail"], cmap="RdBu_r", vmin=-40, vmax=40, extent=[0, nx * 8 / 1000, ny * 8 / 1000, 0])
    ax[1].set_title("Transferred fine band, m (before the unifying pass)")
    fig.tight_layout()
    out = OUT / f"patches_{tile}{tag}.jpg"
    fig.savefig(out, dpi=60, pil_kwargs={"quality": 80})
    plt.close(fig)
    return out


def repeats(tile, tag="", radius_km=16.0):
    """B's patch reuse: pairs of nodes within radius_km that took overlapping windows of the same real place, and the
    worst self-similarity of the output's fine band away from zero shift (real tiles for comparison)."""
    p = OUT / f"res_{tile}_B{tag}.npz"
    if not p.exists():
        return {}
    rec = np.load(p)["patches"]
    S = 0.5
    n_close = 0
    for a in range(len(rec)):
        i, j, k, rs, cs = rec[a, :5]
        same = (rec[a + 1:, 2] == k) & (np.hypot(rec[a + 1:, 3] - rs, rec[a + 1:, 4] - cs) * 8 < 500)
        near = np.hypot(rec[a + 1:, 0] - i, rec[a + 1:, 1] - j) * S < radius_km
        n_close += int((same & near).sum())
    return dict(patches=len(rec), reused_pairs_within_16km=n_close)


def self_similarity(h, sea, dx=8.0):
    """Highest normalised autocorrelation of the fine band at shifts beyond 300 m: a repeated stamp shows as a peak."""
    from studies.relief.common import lowpass_land
    land = ~sea
    f = np.where(land, h - lowpass_land(h, land, 120.0, dx), 0.0)
    f = f[:2048, :2048] if f.shape[0] >= 2048 else f
    F = np.fft.rfft2(f, s=(2 * f.shape[0], 2 * f.shape[1]))
    ac = np.fft.irfft2(np.abs(F) ** 2)[: f.shape[0], : f.shape[1]]
    ac /= ac[0, 0]
    yy, xx = np.mgrid[: ac.shape[0], : ac.shape[1]]
    far = np.hypot(yy, xx) * dx > 300
    far &= (yy < f.shape[0] // 2) & (xx < f.shape[1] // 2)
    return float(ac[far].max())


def seams(tag=""):
    """A, B, C and D on two 8 km tiles that overlap by 4 km: the height mismatch in the overlap."""
    from studies.relief.run import run_cand
    a, b = tiles.load("seam_a"), tiles.load("seam_b")
    lines = ["| Candidate | mean abs diff, m | 99th pct abs diff, m | max abs diff, m | share over 1 m | middle 2 km: mean abs | middle 2 km: max |",
             "|---|---|---|---|---|---|---|"]
    fig, ax = plt.subplots(1, 4, figsize=(16, 4.6))
    for k, c in enumerate(["A", "B", "C", "D"]):
        ra = OUT / f"res_seam_a_{c}{tag}.npz"
        rb = OUT / f"res_seam_b_{c}{tag}.npz"
        ha = np.load(ra)["h"] if ra.exists() else run_cand(c, "seam_a", tag=tag)["h"]
        hb = np.load(rb)["h"] if rb.exists() else run_cand(c, "seam_b", tag=tag)["h"]
        # overlap in world km: x from seam_b's inner start to seam_a's inner end
        box_a, box_b = tiles.TILES["seam_a"][0], tiles.TILES["seam_b"][0]
        x0, x1 = box_b[0], box_a[1]
        ca = int(round((x0 * 1000 - a["x0"]) / 8)), int(round((x1 * 1000 - a["x0"]) / 8))
        cb = int(round((x0 * 1000 - b["x0"]) / 8)), int(round((x1 * 1000 - b["x0"]) / 8))
        n = int(round(tiles.HALO_KM * 1000 / 8))
        rows_ = slice(n, ha.shape[0] - n)
        da = ha[rows_, ca[0]:ca[1]].astype(np.float64) - hb[rows_, cb[0]:cb[1]]
        land = ~a["ocean"][rows_, ca[0]:ca[1]]
        d = np.abs(da[land])
        mid = np.zeros_like(land)
        w = da.shape[1]
        mid[:, w // 4: 3 * w // 4] = True
        dm = np.abs(da[land & mid])
        lines.append(f"| {LABEL[c]} | {d.mean():.2f} | {np.percentile(d, 99):.1f} | {d.max():.1f} | {(d > 1).mean():.1%} | "
                     f"{dm.mean():.2f} | {dm.max():.1f} |")
        im = ax[k].imshow(np.where(land, da, np.nan), cmap="RdBu", vmin=-10, vmax=10, extent=[x0, x1, box_a[3], box_a[2]])
        ax[k].set_title(LABEL[c], fontsize=10)
    fig.colorbar(im, ax=ax, shrink=0.7, label="left tile minus right tile, m")
    fig.suptitle("Seam test: two 8 km tiles of West overlapping by 4 km (world km); 0 everywhere = no seam")
    fig.savefig(OUT / f"seams{tag}.jpg", dpi=60, pil_kwargs={"quality": 80})
    plt.close(fig)
    (OUT / f"seams{tag}.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


def pictures(tiles_):
    for tl in tiles_:
        print(sheet(tl), oblique_sheet(tl), patches_map(tl))
        print(repeats(tl))
    print(lineup(tiles_), spectra(tiles_))
