"""Pictures for the cold north-west island (PROPOSAL). Reads region runs and today's snow from a scratch copy of the
repository where the switch was on (see README.md, "How to rebuild"), and the agreed whole map.

    python3 -m studies.layout.cold_island.pictures RUNS_DIR [BASE_L0]

RUNS_DIR holds L0_64_cold_island_<variant>.npz, their _snow.npz from sim/snow.py and the volcano's _veg.npz.
Writes small JPEGs to studies/layout/cold_island/pictures/.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from scipy import ndimage as ndi

from sim import maps
from sim.climate import cold_sea_cooling
from studies.planet import oblique as OB

HERE = Path(__file__).resolve().parent
PICS = HERE / "pictures"
BOX = (-121.0, -104.0, -96.0, -76.0)                 # the island and its sea, world km (x0, x1, y0, y1)
from studies.layout.cold_island.build import MOVE   # noqa: E402  (the island's place: every position follows the builder)
TONGUE = [{"path_km": [[x + MOVE[0], y + MOVE[1]] for x, y in [[-128, -104], [-116.5, -90.5], [-118.5, -78]]],
           "core_km": 6, "fade_km": 18, "cool_c": 3.5}]
ICE = np.array([0.62, 0.78, 0.92])          # glacier ice: a clear blue, so it does not read as bare rock or a big snowfield
FIRN = np.array([0.97, 0.98, 1.0])
LATE = np.array([0.86, 0.87, 0.88])

OBLIQUE_NOTES = None             # set by the trial pictures: design A as Nick ruled it (old and quiet, little ice)
RELIEF_WHAT = "the ice-capped volcano today"
VARIANTS = [
    ("volcano", "A. Ice-capped volcano (recommended)", "Beerenberg on Jan Mayen, Big Ben on Heard,\nEyjafjallajokull, Kerguelen's Cook ice cap"),
    ("fragment", "B. Alpine fragment of old gneiss", "South Georgia, Lyngen's alps,\nthe Jan Mayen microcontinent"),
    ("tundra", "C. Low tundra table", "Bear Island, Hopen,\nthe Faroes' and Orkney's cliffs"),
    ("volcano_warm", "A without the cold sea (7 C air)", "control: Folgefonna, the Faroes"),
]


def load(runs: Path, tag: str):
    d = np.load(runs / f"L0_64_cold_island_{tag}.npz")
    s = np.load(runs / f"L0_64_cold_island_{tag}_snow.npz")
    rep = json.loads((runs / f"L0_64_cold_island_{tag}_snow.json").read_text())
    return d, s, rep


def load_file(path: Path):
    """A run file and its sim/snow.py result beside it (<stem>_snow.npz, .json)."""
    d = np.load(path)
    s = np.load(path.with_name(path.stem + "_snow.npz"))
    rep = json.loads(path.with_name(path.stem + "_snow.json").read_text())
    return d, s, rep


def crop_sl(d, box):
    dx, x0, z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
    c0, c1 = int((box[0] * 1000 - x0) // dx), int((box[1] * 1000 - x0) // dx)
    r0, r1 = int((box[2] * 1000 - z0) // dx), int((box[3] * 1000 - z0) // dx)
    ny, nx = d["h"].shape
    return slice(max(r0, 0), min(r1, ny)), slice(max(c0, 0), min(c1, nx))


def colours(d, s, sl, units):
    dx = float(d["dx"])
    g = lambda k: d[k][sl]
    rgb = maps.natural(g("h"), g("ocean"), g("rain"), g("temp"), g("q"), g("surf"), dx, sed=g("sed"), units=g("units"),
                       unit_names=units, lat=g("lat"))
    sh = maps.hillshade(g("h"), dx, 1.0)[..., None]
    for key, col, a in (("late", LATE, 0.75), ("perennial", FIRN, 0.9), ("glacier", ICE, 0.92)):
        m = s[key][sl][..., None]
        rgb = np.where(m, (1 - a) * rgb + a * col * (0.62 + 0.38 * sh), rgb)
    return np.clip(rgb, 0, 1)


def stats(d, s, rep):
    dx = float(d["dx"])
    land = ~d["ocean"]
    tw = s["glacier"] & ndi.binary_dilation(d["ocean"], iterations=1)
    return dict(land=land.sum() * dx * dx / 1e6, top=float(d["h"].max()), ice=rep["glacier_km2"], ela=rep["ela_regional_m"][1],
                front=tw.sum() * dx / 1000, t0=float(np.median(d["temp"][land & (d["h"] < 30)])) if (land & (d["h"] < 30)).any() else float("nan"))


def units_list():
    import yaml
    return list(yaml.safe_load(open("config/planet.yaml"))["rock"]["units"])


def fig_where(runs: Path, base: Path, title=None):
    b = np.load(base)
    dx, x0, z0 = float(b["dx"]), float(b["x0"]), float(b["z0"])
    f = 4
    h = b["h"][::f, ::f].astype(np.float32)
    oc = b["ocean"][::f, ::f]
    d, s, _ = load(runs, "volcano")
    # paste the island (where the region run has land) onto the whole map
    sl = crop_sl(b, (float(d["x0"]) / 1000, float(d["x0"] + d["h"].shape[1] * float(d["dx"])) / 1000,
                     float(d["z0"]) / 1000, float(d["z0"] + d["h"].shape[0] * float(d["dx"])) / 1000))
    hi = d["h"][::f, ::f]
    r0, c0 = sl[0].start // f, sl[1].start // f
    sub = (slice(r0, r0 + hi.shape[0]), slice(c0, c0 + hi.shape[1]))
    isl = (~d["ocean"])[::f, ::f]
    h[sub] = np.where(isl, hi, h[sub])
    oc[sub] = np.where(isl, False, oc[sub])
    ice = np.zeros(h.shape, bool)
    ice[sub] = s["glacier"][::f, ::f]
    shade = maps.hillshade(h, dx * f, 2.0)
    land_c = np.array([0.55, 0.62, 0.45])[None, None] * (0.55 + 0.45 * shade[..., None])
    land_c = np.where((h > 700)[..., None], 0.85 * land_c + 0.15 * np.array([0.6, 0.55, 0.5]), land_c)
    sea_c = np.array([0.58, 0.72, 0.85]) * np.clip(1 + h / 3000, 0.55, 1)[..., None]
    img = np.where(oc[..., None], sea_c, land_c)
    img = np.where(ice[..., None], ICE, img)
    cool = cold_sea_cooling(h.shape, dx * f, (x0, z0), TONGUE)
    ext = [x0 / 1000, (x0 + dx * b["h"].shape[1]) / 1000, (z0 + dx * b["h"].shape[0]) / 1000, z0 / 1000]
    fig, ax = plt.subplots(figsize=(9.5, 9.5), dpi=100)
    ax.imshow(np.clip(img, 0, 1), extent=ext)
    yy = np.linspace(ext[3], ext[2], h.shape[0])
    xx = np.linspace(ext[0], ext[1], h.shape[1])
    cs = ax.contour(xx, yy, cool, levels=[0.5, 1.5, 2.5, 3.4], colors=["#2a6fb0"], linewidths=[0.8, 0.8, 0.8, 1.4], linestyles="--")
    ax.clabel(cs, fmt=lambda v: f"-{v:.1f} C", fontsize=8)
    ax.set_xlim(-122, -20); ax.set_ylim(-30, -97)
    # the shortest sea gap from the island to North, measured
    from scipy.spatial import cKDTree
    names = [str(n) for n in b["lands"]]
    lid = b["land_id"][::f, ::f]
    yk_ = (z0 + dx * f * (np.arange(h.shape[0]) + 0.5)) / 1000; xk_ = (x0 + dx * f * (np.arange(h.shape[1]) + 0.5)) / 1000
    im_ = np.zeros(h.shape, bool); im_[sub] = isl
    rN, cN = np.nonzero((lid == names.index("north")) & ~oc)
    rI, cI = np.nonzero(im_)
    PN = np.c_[xk_[cN], yk_[rN]]; PI = np.c_[xk_[cI], yk_[rI]]
    dd, ii = cKDTree(PN).query(PI)
    j = int(dd.argmin()); a_, b_ = PI[j], PN[ii[j]]
    ax.plot([a_[0], b_[0]], [a_[1], b_[1]], color="k", lw=1)
    ax.text((a_[0] + b_[0]) / 2, (a_[1] + b_[1]) / 2 - 1.2, f"{dd[j]:.0f} km on the map\n(about {dd[j] * 4.2:.0f} km real)", fontsize=9, ha="center")
    for x, y, t in ((-104.5 + MOVE[0], -93.5 + MOVE[1], "cold island\n(PROPOSAL)"), (-62, -62, "North"), (-62, -32, "West"), (-108.5, -38.5, "New\nVincentia")):
        ax.text(x, y, t, fontsize=10, ha="center", weight="bold")
    lat = b["lat"]
    for la in (60, 61, 62, 63):
        r = int(np.argmin(np.abs(lat[:, 0] - la)))
        yk = (z0 + dx * r) / 1000
        ax.axhline(yk, color="0.3", lw=0.4, ls=":")
        ax.text(-121.5, yk - 0.3, f"{la} N", fontsize=8, color="0.25")
    ax.set_xlabel("world km east"); ax.set_ylabel("world km south")
    ax.set_title(title or ("PROPOSAL: a small cold island in the far north-west, on the agreed whole map\n"
                 "dashed: the cold tongue's cooling of the air (polar-front water, 3.5 C at its core); North, West and New Vincentia: 0.0 C"),
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(PICS / "where_on_the_map.jpg", dpi=100, pil_kwargs={"quality": 82})
    plt.close(fig)


def fig_relief(runs: Path, src="64 m region run, ice age included"):
    d, s, rep = load(runs, "volcano")
    sl = crop_sl(d, BOX)
    rgb = colours(d, s, sl, units_list())
    h = d["h"][sl]
    st = stats(d, s, rep)
    ext = [BOX[0], BOX[0] + h.shape[1] * float(d["dx"]) / 1000, BOX[2] + h.shape[0] * float(d["dx"]) / 1000, BOX[2]]
    fig, ax = plt.subplots(figsize=(8.5, 9.5), dpi=100)
    ax.imshow(rgb, extent=ext)
    xx = np.linspace(ext[0], ext[1], h.shape[1]); yy = np.linspace(ext[3], ext[2], h.shape[0])
    cs = ax.contour(xx, yy, h, levels=[200, 400, 600, 800, 1000, 1200], colors="0.25", linewidths=0.4)
    ax.clabel(cs, fmt="%d", fontsize=7)
    ax.contour(xx, yy, h, levels=[st["ela"]], colors="#1f5fa0", linewidths=1.2, linestyles="--")
    r, c = np.unravel_index(h.argmax(), h.shape)
    ax.plot(xx[c], yy[r], "k^", ms=7)
    ax.text(xx[c] + 0.4, yy[r] - 0.3, f"summit {h.max():.0f} m (y {OB.y_of(h.max())})", fontsize=9)
    ax.plot([BOX[0] + 1, BOX[0] + 3.38], [BOX[3] - 1, BOX[3] - 1], "k", lw=3)
    ax.text(BOX[0] + 2.2, BOX[3] - 1.4, "2.38 km here = 10 km real", fontsize=8, ha="center")
    ax.set_xlabel("world km east"); ax.set_ylabel("world km south")
    ax.set_title(f"PROPOSAL, variant A: {RELIEF_WHAT} ({src})\n"
                 f"land {st['land']:.0f} km2, summit {st['top']:.0f} m, ice {st['ice']:.1f} km2, snowline about {st['ela']} m (dashed), "
                 f"sea-level air {st['t0']:.1f} C\nblue: glacier; white: lasting snow; grey: snow into August (today's snow: North's snow model)", fontsize=9)
    fig.tight_layout()
    fig.savefig(PICS / "island_relief_ice.jpg", dpi=100, pil_kwargs={"quality": 82})
    plt.close(fig)


def fig_oblique(runs: Path):
    d, s, rep = load(runs, "volcano")
    box = (-119.6 + MOVE[0], -108.6 + MOVE[0], -95.6 + MOVE[1], -82.0 + MOVE[1])
    sl = crop_sl(d, box)
    rgb = colours(d, s, sl, units_list())
    h = d["h"][sl].astype(np.float32)
    top = np.where(d["ocean"][sl], 0.0, np.maximum(d["surf"][sl], h))
    px = 14.0
    z = float(d["dx"]) / px
    h2, top2 = ndi.zoom(h, z, order=1), ndi.zoom(top, z, order=1)
    rgb2 = np.stack([ndi.zoom(rgb[..., k], z, order=1) for k in range(3)], -1)
    im, at = OB.oblique(h2, top2, np.clip(rgb2, 0, 1), px, from_deg=150.0, pitch_deg=32.0, vert=1.0, base_m=-400.0)
    notes = OBLIQUE_NOTES or ["Variant A: a young volcano under an ice cap. Its main glacier runs down the lee (south-east)",
                              "side into an ice-cut bay; the older, low lava tail runs south. Black beaches, sea cliffs.",
                              "Collage: Beerenberg (Jan Mayen), Big Ben (Heard), Eyjafjallajokull, Cook ice cap (Kerguelen)."]
    im = OB.titled(im, "PROPOSAL: the cold island from the south-south-east, true scale",
                   notes + [f"Summit {h.max():.0f} m (y {OB.y_of(h.max())}). View 11 x 14 km of map (about 46 x 57 km real)."])
    im.thumbnail((1500, 1500))
    im.save(PICS / "island_oblique.jpg", quality=82)


def fig_variants(runs: Path):
    units = units_list()
    fig, axs = plt.subplots(1, 4, figsize=(17, 6.2), dpi=90)
    for ax, (tag, title, ana) in zip(axs, VARIANTS):
        d, s, rep = load(runs, tag)
        sl = crop_sl(d, BOX)
        rgb = colours(d, s, sl, units)
        st = stats(d, s, rep)
        ext = [BOX[0], BOX[0] + rgb.shape[1] * float(d["dx"]) / 1000, BOX[2] + rgb.shape[0] * float(d["dx"]) / 1000, BOX[2]]
        ax.imshow(rgb, extent=ext)
        ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(title, fontsize=11)
        ax.text(0.02, 0.02, f"land {st['land']:.0f} km2, summit {st['top']:.0f} m\nice {st['ice']:.1f} km2, snowline ~{st['ela']} m\n"
                f"sea-level air {st['t0']:.1f} C, ice at the sea {st['front']:.1f} km\nlike: {ana}",
                transform=ax.transAxes, fontsize=8, va="bottom", bbox=dict(fc="white", alpha=0.8, lw=0))
    fig.suptitle("PROPOSAL: three cold-island designs and a control, each a 64 m region run with the ice ages and today's snow "
                 "(same frame, 17 x 20 km of map)", fontsize=12)
    fig.tight_layout()
    fig.savefig(PICS / "variants.jpg", dpi=90, pil_kwargs={"quality": 80})
    plt.close(fig)


def main(argv):
    if argv and argv[0] == "trial":                  # trial COLD_L0 AGREED_L0 CROP (CROP: from crop_island, with its _snow files)
        trial_pictures(Path(argv[1]), Path(argv[2]), Path(argv[3]))
        print("written:", sorted(p.name for p in PICS.glob("trial_*.jpg")))
        return
    if argv and argv[0] == "blast":                  # blast PLAIN.npz BLASTED.npz (each with its _snow files)
        fig_blast(Path(argv[1]), Path(argv[2]))
        return
    if argv and argv[0] == "twins":                  # twins BLASTED.npz DEM_DIR
        fig_crater_twins(Path(argv[1]), Path(argv[2]))
        fig_crater_twins(Path(argv[1]), Path(argv[2]), win_km=1.5)
        return
    if argv and argv[0] == "crop":                   # crop COLD_L0 OUT.npz
        print(crop_island(Path(argv[1]), Path(argv[2])))
        return
    runs = Path(argv[0])
    base = Path(argv[1]) if len(argv) > 1 else Path("out/planet/L0_64.npz")
    PICS.mkdir(exist_ok=True)
    fig_where(runs, base)
    fig_relief(runs)
    fig_oblique(runs)
    fig_variants(runs)
    print("written:", sorted(p.name for p in PICS.glob("*.jpg")))



# ------------------------------------------------------------------ the whole-map trial (19 December, design A approved)
STAMP = "APPROVED DESIGN A, first whole-map build, not yet the agreed map"


def crop_island(cold_l0: Path, out: Path, box=(-121.3, -100.0, -96.2, -72.0)):
    """Cut the island's box out of a whole-map run into a small file sim/snow.py can read."""
    d = np.load(cold_l0)
    sl = crop_sl(d, box)
    keep = {k: d[k][sl] for k in d.files if d[k].ndim == 2 and d[k].shape == d["h"].shape}
    dx = float(d["dx"])
    np.savez_compressed(out, **keep, dx=dx, x0=float(d["x0"]) + sl[1].start * dx, z0=float(d["z0"]) + sl[0].start * dx,
                        lands=d["lands"], riv_class_names=d["riv_class_names"] if "riv_class_names" in d.files else np.array([]))
    return out


def trial_pictures(cold_l0: Path, agreed_l0: Path, crop: Path):
    """The four trial pictures: where, relief with ice, oblique, and the difference in ground height outside the island."""
    import shutil
    tmp = PICS.parent / "_trial_tmp"
    tmp.mkdir(exist_ok=True)
    d, s, rep = load_file(crop)
    # 1. the whole map with the island on it (the island as the whole-map build made it)
    for name in ("L0_64_cold_island_volcano.npz", "L0_64_cold_island_volcano_snow.npz", "L0_64_cold_island_volcano_snow.json"):
        src = crop.with_name(crop.stem + name.replace("L0_64_cold_island_volcano", ""))
        shutil.copy(src, tmp / name)
    fig_where(tmp, cold_l0, title="The cold island (design A) on its first whole-map build\n"
              "dashed: the cold tongue's cooling of the air (3.5 C at its core); on North, West and New Vincentia: 0.0 C")
    (PICS / "where_on_the_map.jpg").rename(PICS / "trial_where_on_the_map.jpg")
    global OBLIQUE_NOTES, RELIEF_WHAT
    RELIEF_WHAT = "an old, quiet volcano, snow patches, one small glacier"
    OBLIQUE_NOTES = ["Design A as Nick ruled it: an old, quiet volcano (no steam, no hot ground). Snow patches and one",
                     f"small glacier ({rep['glacier_km2']:.1f} km2, blue) on its shaded upper slopes; no ice cap. The older low lava tail runs",
                     "south. Real twins: Augustine (Cook Inlet), the Faroes, Snaefellsjokull, Jan Mayen's low south end."]
    fig_relief(tmp, src="whole map, 64 m")
    (PICS / "island_relief_ice.jpg").rename(PICS / "trial_island_relief_ice.jpg")
    fig_oblique(tmp)
    (PICS / "island_oblique.jpg").rename(PICS / "trial_island_oblique.jpg")
    shutil.rmtree(tmp)
    for f in ("trial_where_on_the_map.jpg", "trial_island_relief_ice.jpg", "trial_island_oblique.jpg"):
        _stamp(PICS / f)
    # 4. ground height against the agreed map
    a, b = np.load(agreed_l0), np.load(cold_l0)
    dh = b["h"].astype(np.float64) - a["h"].astype(np.float64)
    dx, x0, z0 = float(a["dx"]), float(a["x0"]), float(a["z0"])
    ny, nx = dh.shape
    xk = (x0 + dx * (np.arange(nx) + 0.5)) / 1000.0
    zk = (z0 + dx * (np.arange(ny) + 0.5)) / 1000.0
    inbox = ((xk[None, :] >= -121) & (xk[None, :] <= -100)) & ((zk[:, None] >= -96) & (zk[:, None] <= -72))
    out = np.where(inbox, np.nan, dh)
    f = 4
    small = np.nanmax(np.abs(out).reshape(ny // f, f, nx // f, f), axis=(1, 3)) * np.sign(
        np.nansum(out.reshape(ny // f, f, nx // f, f), axis=(1, 3)))
    land = (a["h"] > 0)[::f, ::f]
    fig, ax = plt.subplots(figsize=(10, 9.6), dpi=90)
    ext = [xk[0], xk[-1], zk[-1], zk[0]]
    ax.imshow(np.where(land, 0.85, 0.97), cmap="gray", vmin=0, vmax=1, extent=ext)
    big = float(np.nanmax(np.abs(out))) if np.isfinite(out).any() else 0.0
    lim = max(big, 1e-6)
    m = np.ma.masked_where(~np.isfinite(small) | (small == 0), small)
    im = ax.imshow(m, cmap="RdBu_r", vmin=-lim, vmax=lim, extent=ext, interpolation="nearest")
    ax.add_patch(plt.Rectangle((-121, -96), 21, 24, fill=False, ec="k", lw=1, ls="--"))
    ax.text(-110.5, -84, "island box\n(left out)", ha="center", fontsize=8)
    plt.colorbar(im, ax=ax, shrink=0.6, label="ground height, island map minus agreed map (m; largest in each 256 m block)")
    n = int(((out != 0) & np.isfinite(out)).sum())
    ax.set_title(f"{STAMP}\nGround height against the agreed map outside the island's box: {n:,} of {np.isfinite(out).sum():,} cells differ, "
                 f"largest {big:.3g} m", fontsize=9)
    ax.set_xlabel("world km east"); ax.set_ylabel("world km south")
    fig.tight_layout()
    fig.savefig(PICS / "trial_height_difference.jpg", dpi=90, pil_kwargs={"quality": 80})
    plt.close(fig)


def _stamp(path: Path):
    from PIL import ImageDraw
    im = Image.open(path).convert("RGB")
    w, h = im.size
    band = Image.new("RGB", (w, 30), (150, 30, 30))
    ImageDraw.Draw(band).text((10, 7), STAMP, fill=(255, 255, 255), font=OB.font(16))
    out = Image.new("RGB", (w, h + 30))
    out.paste(band, (0, 0)); out.paste(im, (0, 30))
    out.save(path, quality=82)



# ------------------------------------------------------------------ the blast (PROPOSAL, on paper; a region run, not the map)
KIND_COL = {1: (0.55, 0.50, 0.47), 2: (0.60, 0.55, 0.50), 3: (0.66, 0.62, 0.55), 4: (0.70, 0.68, 0.62), 5: (0.30, 0.28, 0.27)}   # bare grey ground


def blast_rgb(d, s, sl, units):
    rgb = colours(d, s, sl, units)
    if "blast_kind" in d:
        k = d["blast_kind"][sl]
        sh = maps.hillshade(d["h"][sl], float(d["dx"]), 1.0)[..., None]
        for v, col in KIND_COL.items():
            m = (k == v)[..., None] & ~d["ocean"][sl][..., None]
            rgb = np.where(m, np.array(col) * (0.6 + 0.4 * sh), rgb)
        for key, col, a in (("perennial", FIRN, 0.9), ("glacier", ICE, 0.92)):   # snow stays on top of the bare ground
            m = s[key][sl][..., None]
            rgb = np.where(m, (1 - a) * rgb + a * col * (0.62 + 0.38 * sh), rgb)
    return np.clip(rgb, 0, 1)


def fig_blast(plain: Path, blasted: Path):
    from studies.tile.iso import iso
    units = units_list()
    P, Ps, Pr = load_file(plain)
    Bd, Bs, Br = load_file(blasted)
    brep = json.loads(blasted.with_suffix(".json").read_text())
    box = (-118.6, -108.4, -93.2, -80.0)
    # 1. plan views and the real twins at the same scale
    fig, axs = plt.subplots(1, 3, figsize=(17, 7.2), dpi=90)
    for ax, (d, s, title) in zip(axs[:2], ((P, Ps, "Design A today: old and quiet"), (Bd, Bs, "PROPOSAL: after a blast 15 years ago"))):
        sl = crop_sl(d, box)
        rgb = blast_rgb(d, s, sl, units)
        ext = [box[0], box[0] + rgb.shape[1] * float(d["dx"]) / 1000, box[2] + rgb.shape[0] * float(d["dx"]) / 1000, box[2]]
        ax.imshow(rgb, extent=ext)
        h = d["h"][sl]
        xx = np.linspace(ext[0], ext[1], h.shape[1]); yy = np.linspace(ext[3], ext[2], h.shape[0])
        ax.contour(xx, yy, h, levels=[200, 400, 600, 800], colors="0.25", linewidths=0.4)
        ax.set_title(title, fontsize=11); ax.set_xlabel("world km east")
    axs[0].set_ylabel("world km south")
    axs[1].text(0.02, 0.02, f"summit {brep['old_summit_m']} -> {brep['new_summit_m']} m; crater {brep['crater_cells']} cells (64 m), floor "
                f"{brep['crater_floor_m'][0]}-{brep['crater_floor_m'][1]} m\nslide {brep['slide_on_land_km3']:.3f} km3 laid at the north foot, "
                f"{brep['new_land_km2']:.2f} km2 new land; {brep['lahar_valleys']} mudflow valleys\n"
                "grey: blast crater, breach, slide hummocks, mudflows; white: lasting snow\n"
                "blue: design A's one small glacier (0.5 km2, upper south-west slopes, in both panels);\n"
                "the new blast crater has no glacier, only a few patches of lasting snow",
                transform=axs[1].transAxes, fontsize=8, va="bottom", bbox=dict(fc="white", alpha=0.85, lw=0))
    ax = axs[2]
    ax.set_aspect("equal")
    sq = 1 / 4.2                                                        # real km to map km
    from matplotlib.patches import Ellipse, Rectangle
    ax.add_patch(Ellipse((0, 0), 8 * sq, 11 * sq, fill=False, ec="#444", lw=1.5))
    ax.text(0, 11 * sq / 2 + 0.15, "Augustine island\n8 x 11 km real (1,260 m)", ha="center", fontsize=8)
    ax.add_patch(Ellipse((2.6, 0), 2 * sq, 3.5 * sq, fill=False, ec="#a33", lw=1.5))
    ax.text(2.6, 3.5 * sq / 2 + 0.12, "St Helens' 1980 crater\n2 x 3.5 km real", ha="center", fontsize=8, color="#a33")
    k = Bd["blast_kind"] == 1
    rr, cc = np.nonzero(k)
    dxk = float(Bd["dx"]) / 1000
    ax.scatter(4.6 + (cc - cc.mean()) * dxk, -(rr - rr.mean()) * dxk, s=10, marker="s", c="#777")
    ax.text(4.6, 0.75, "our crater\n(64 m cells)", ha="center", fontsize=8)
    ax.add_patch(Rectangle((-1.4, -2.3), 2.38, 0.06, color="k"))
    ax.text(-0.2, -2.15, "10 km real = 2.38 km of map", fontsize=8, ha="center")
    ax.set_xlim(-1.8, 5.6); ax.set_ylim(-2.6, 2.3); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title("Real twins at the map's scale (outlines from their sizes)", fontsize=11)
    fig.suptitle("PROPOSAL (Nick's thought, not a ruling): the cold island after a sideways blast a decade or two ago. "
                 "Region run at 64 m, drawn by rule; not in the map", fontsize=11)
    fig.tight_layout()
    fig.savefig(PICS / "blast_plan_and_twins.jpg", dpi=90, pil_kwargs={"quality": 80})
    plt.close(fig)
    # 2. isometric views, wide and close, true height (heights in 64 m cells), from the north-east and the north
    tiles = []
    for d, s, label in ((P, Ps, "today"), (Bd, Bs, "after the blast (PROPOSAL)")):
        dx = float(d["dx"])
        for bx, ang, px, what in ((box, 180, 3, "wide"), ((-114.2, -109.8, -91.0, -86.2), 180, 8, "close, the crater")):
            sl = crop_sl(d, bx)
            rgb = blast_rgb(d, s, sl, units) * 255
            h = np.where(d["ocean"][sl], 0.0, d["h"][sl]) / dx
            img = iso(h, rgb.astype(np.float32), d["ocean"][sl], px=px, elev_deg=35, exag=1.0, angle=ang)
            tiles.append((img, f"{label}, {what}"))
    W = max(t[0].shape[1] for t in tiles)
    from PIL import ImageDraw
    rows = []
    for i in range(0, 4, 2):
        a, b = tiles[i], tiles[i + 1]
        hgt = max(a[0].shape[0], b[0].shape[0]) + 26
        canvas = Image.new("RGB", (a[0].shape[1] + b[0].shape[1] + 20, hgt), (214, 222, 232))
        for j, (img, txt) in enumerate((a, b)):
            x = 0 if j == 0 else a[0].shape[1] + 20
            canvas.paste(Image.fromarray(img), (x, 26))
            ImageDraw.Draw(canvas).text((x + 6, 4), txt, fill=(20, 20, 20), font=OB.font(16))
        rows.append(canvas)
    w = max(r.size[0] for r in rows)
    out = Image.new("RGB", (w, sum(r.size[1] for r in rows) + 40), (240, 238, 232))
    ImageDraw.Draw(out).text((8, 8), "PROPOSAL, from the north, true height, 64 m cells. Top: today. "
                             "Bottom: after a blast (drawn by rule)", fill=(20, 20, 20), font=OB.font(18))
    y = 40
    for r in rows:
        out.paste(r, (0, y)); y += r.size[1]
    out.thumbnail((1800, 1800))
    out.save(PICS / "blast_isometric.jpg", quality=78)



# ------------------------------------------------------------------ the crater beside its real twins (Copernicus GLO-30)
TWINS = {   # name: (DEM tile, centre lat, centre lon, what it shows)
    "Mount St Helens": ("Copernicus_DSM_COG_10_N46_00_W123_00_DEM.tif", 46.200, -122.189, "1980 blast, crater open to the north"),
    "Bezymianny": ("Copernicus_DSM_COG_10_N55_00_E160_00_DEM.tif", 55.972, 160.595, "1956 blast, crater open to the east"),
}


def real_patch(dem_dir: Path, name, win_km_map, cell_m_map=64.0, squeeze=4.2):
    """A real place as this map would draw it: widths divided by `squeeze`, heights kept, on cells of cell_m_map."""
    import tifffile
    f, lat0, lon0, _ = TWINS[name]
    a = tifffile.imread(dem_dir / f).astype(np.float32)
    ny, nx = a.shape
    la_top, lo_left = np.floor(lat0) + 1, np.floor(lon0)
    n = int(round(win_km_map * 1000 / cell_m_map))
    real_cell = cell_m_map * squeeze
    off = (np.arange(n) - (n - 1) / 2) * real_cell                      # metres from the centre
    yy, xx = np.meshgrid(-off, off, indexing="ij")                        # rows run south
    lat = lat0 + yy / 111320.0
    lon = lon0 + xx / (111320.0 * np.cos(np.radians(lat0)))
    r = (la_top - lat) * (ny - 1)
    c = (lon - lo_left) * (nx - 1)
    src = ndi.gaussian_filter(a, real_cell / 30.0 / 2.5)                 # smooth to the coarse cell before sampling
    return ndi.map_coordinates(src, [r, c], order=1, mode="nearest")


def fig_crater_twins(blasted: Path, dem_dir: Path, win_km=3.0):
    from studies.tile.iso import iso
    from PIL import ImageDraw
    d, s, _ = load_file(blasted)
    rep = json.loads(blasted.with_suffix(".json").read_text())
    dx = float(d["dx"])
    k = d["blast_kind"] == 1
    rr, cc = np.nonzero(k)
    rc, ccen = int(round(rr.mean())), int(round(cc.mean()))
    n = int(round(win_km * 1000 / dx))
    sl = (slice(rc - n // 2, rc - n // 2 + n), slice(ccen - n // 2, ccen - n // 2 + n))
    panels = []
    rgb = blast_rgb(d, s, sl, units_list()) * 255
    h = np.where(d["ocean"][sl], 0.0, d["h"][sl])
    panels.append((h, rgb, d["ocean"][sl], f"cold_isle after the blast (PROPOSAL)\nrim {h.max():.0f} m, crater floor {rep['crater_floor_m'][0]} to {rep['crater_floor_m'][1]} m"))
    for name in TWINS:
        hr = real_patch(dem_dir, name, win_km, dx)
        shade = maps.hillshade(hr, dx, 1.0)
        base = np.where(hr[..., None] > 1600, np.array([0.62, 0.60, 0.57]), np.array([0.45, 0.50, 0.38]))
        rgbr = base * (0.6 + 0.4 * shade[..., None]) * 255
        panels.append((hr - hr.min(), rgbr, np.zeros(hr.shape, bool), f"{name}, {TWINS[name][3]}\nhighest {hr.max():.0f} m, "
                       f"relief {hr.max() - hr.min():.0f} m in view"))
    imgs = []
    for h, rgb, wet, txt in panels:
        img = iso(h / dx, rgb.astype(np.float32), wet, px=max(8, int(round(380 / h.shape[1]))), elev_deg=35, exag=1.0, angle=180)
        imgs.append((img, txt))
    W = sum(i.shape[1] for i, _ in imgs) + 20 * (len(imgs) - 1)
    H = max(i.shape[0] for i, _ in imgs) + 90
    out = Image.new("RGB", (W, H + 40), (240, 238, 232))
    dr = ImageDraw.Draw(out)
    dr.text((8, 6), f"PROPOSAL: the blast crater beside two real ones, {win_km:g} km windows as this map draws them "
                    "(widths / 4.2, heights true, 64 m)", fill=(20, 20, 20), font=OB.font(17))
    dr.text((8, 28), "Real ground: Copernicus GLO-30 (30 m), shrunk across by 4.2 as every land on the map is", fill=(60, 60, 60), font=OB.font(14))
    x = 0
    for img, txt in imgs:
        out.paste(Image.fromarray(img), (x, 92))
        dr.text((x + 4, 52), txt, fill=(20, 20, 20), font=OB.font(14))
        x += img.shape[1] + 20
    out.thumbnail((1800, 1800))
    out.save(PICS / ("blast_crater_twins.jpg" if win_km == 3.0 else f"blast_crater_twins_{win_km:g}km.jpg"), quality=80)


if __name__ == "__main__":
    main(sys.argv[1:])
