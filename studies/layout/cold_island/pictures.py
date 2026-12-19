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
TONGUE = [{"path_km": [[-128, -104], [-116.5, -90.5], [-118.5, -78]], "core_km": 6, "fade_km": 18, "cool_c": 3.5}]
ICE = np.array([0.80, 0.90, 0.98])
FIRN = np.array([0.97, 0.98, 1.0])
LATE = np.array([0.86, 0.87, 0.88])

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


def fig_where(runs: Path, base: Path):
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
    ax.plot([-111.1, -91.2], [-89.0, -81.4], color="k", lw=1)
    ax.text(-101, -87.6, "21 km on the map\n(about 90 km real)", fontsize=9, rotation=-20, ha="center")
    for x, y, t in ((-104.5, -93.5, "cold island\n(PROPOSAL)"), (-62, -62, "North"), (-62, -32, "West"), (-108.5, -38.5, "New\nVincentia")):
        ax.text(x, y, t, fontsize=10, ha="center", weight="bold")
    lat = b["lat"]
    for la in (60, 61, 62, 63):
        r = int(np.argmin(np.abs(lat[:, 0] - la)))
        yk = (z0 + dx * r) / 1000
        ax.axhline(yk, color="0.3", lw=0.4, ls=":")
        ax.text(-121.5, yk - 0.3, f"{la} N", fontsize=8, color="0.25")
    ax.set_xlabel("world km east"); ax.set_ylabel("world km south")
    ax.set_title("PROPOSAL: a small cold island in the far north-west, on the agreed whole map\n"
                 "dashed: the cold tongue's cooling of the air (polar-front water, 3.5 C at its core); North, West and New Vincentia: 0.0 C",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(PICS / "where_on_the_map.jpg", dpi=100, pil_kwargs={"quality": 82})
    plt.close(fig)


def fig_relief(runs: Path):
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
    ax.set_title(f"PROPOSAL, variant A: the ice-capped volcano today (64 m region run, ice age included)\n"
                 f"land {st['land']:.0f} km2, summit {st['top']:.0f} m, ice {st['ice']:.1f} km2, snowline about {st['ela']} m (dashed), "
                 f"sea-level air {st['t0']:.1f} C\nice blue: glacier and ice cap; white: lasting snow; grey: snow into August", fontsize=9)
    fig.tight_layout()
    fig.savefig(PICS / "island_relief_ice.jpg", dpi=100, pil_kwargs={"quality": 82})
    plt.close(fig)


def fig_oblique(runs: Path):
    d, s, rep = load(runs, "volcano")
    box = (-119.6, -108.6, -95.6, -82.0)
    sl = crop_sl(d, box)
    rgb = colours(d, s, sl, units_list())
    h = d["h"][sl].astype(np.float32)
    top = np.where(d["ocean"][sl], 0.0, np.maximum(d["surf"][sl], h))
    px = 14.0
    z = float(d["dx"]) / px
    h2, top2 = ndi.zoom(h, z, order=1), ndi.zoom(top, z, order=1)
    rgb2 = np.stack([ndi.zoom(rgb[..., k], z, order=1) for k in range(3)], -1)
    im, at = OB.oblique(h2, top2, np.clip(rgb2, 0, 1), px, from_deg=150.0, pitch_deg=32.0, vert=1.0, base_m=-400.0)
    im = OB.titled(im, "PROPOSAL: the cold island from the south-south-east, true scale",
                   ["Variant A: a young volcano under an ice cap. Its main glacier runs down the lee (south-east)",
                    "side into an ice-cut bay; the older, low lava tail runs south. Black beaches, sea cliffs.",
                    "Collage: Beerenberg (Jan Mayen), Big Ben (Heard), Eyjafjallajokull, Cook ice cap (Kerguelen).",
                    f"Summit {h.max():.0f} m (y {OB.y_of(h.max())}). View 11 x 14 km of map (about 46 x 57 km real)."])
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
    runs = Path(argv[0])
    base = Path(argv[1]) if len(argv) > 1 else Path("out/planet/L0_64.npz")
    PICS.mkdir(exist_ok=True)
    fig_where(runs, base)
    fig_relief(runs)
    fig_oblique(runs)
    fig_variants(runs)
    print("written:", sorted(p.name for p in PICS.glob("*.jpg")))


if __name__ == "__main__":
    main(sys.argv[1:])
