"""Map previews of a height raster: the same pictures for simulated ground and for real places.

    natural()   land cover from climate, shaded relief, rivers, lakes, sea depths
    relief()    height tints with shaded relief
    geology()   rock units, with river and lake sediment on top
    rainfall()  annual rain
"""

from __future__ import annotations

import numpy as np
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from scipy import ndimage as ndi

SEA = LinearSegmentedColormap.from_list("sea", ["#0a2342", "#103565", "#1a4d85", "#2c6ea6", "#4f9ac6", "#86cdd6"])
HYPSO = LinearSegmentedColormap.from_list("hypso", ["#3f7a4a", "#6f9c58", "#a9b871", "#d8cf93", "#c9a777", "#a87f5f", "#8f7566", "#b9b2ac", "#f5f5f5"])
RAIN = LinearSegmentedColormap.from_list("rain", ["#f3e6c0", "#d9d79a", "#9ccf8f", "#4fb39a", "#2b83ba", "#2c4f9e", "#3b2a78"])

# Land cover by warmth (rows, deg C) and wetness (columns, rain over potential evaporation).
_T = [-4.0, 0.5, 5.0, 10.0, 16.0, 24.0]
_W = [0.12, 0.30, 0.55, 1.1, 3.0]
_COVER = [
    ["#9b9a97", "#9b9a97", "#a3a29c", "#a8a8a2", "#b0b0ac"],     # frost-shattered rock
    ["#8d8a72", "#8b8d6c", "#7f8c62", "#74875e", "#6d8560"],     # tundra and moor
    ["#a89f72", "#8f9a62", "#5d7f4c", "#3f6a45", "#356244"],     # boreal forest
    ["#c2b17c", "#a3a763", "#5f8f4a", "#3d7541", "#2e6a40"],     # temperate forest
    ["#d6c391", "#b9ae6c", "#7f9a4f", "#4a8440", "#2f743c"],     # warm-temperate, dry-summer scrub to laurel forest
    ["#c9b98c", "#a89c66", "#879050", "#4c7d3b", "#235a30"],     # tropical: thorn scrub and dry forest in the lee, rain forest to windward
]
_COVER = np.array([[to_rgb(c) for c in row] for row in _COVER])


def hillshade(h: np.ndarray, dx: float, exaggerate: float = 1.0, azimuth: float = 315.0, altitude: float = 45.0) -> np.ndarray:
    gy, gx = np.gradient(h * exaggerate, dx)
    az, alt = np.deg2rad(azimuth), np.deg2rad(altitude)
    lx, ly, lz = np.sin(az) * np.cos(alt), -np.cos(az) * np.cos(alt), np.sin(alt)     # rows run south
    n = np.sqrt(gx * gx + gy * gy + 1)
    return np.clip((-gx * lx - gy * ly + lz) / n, 0, 1)


def shade(h, dx, exaggerate):
    """Soft light from three directions, so slopes facing away from the sun still show their shape."""
    return 0.6 * hillshade(h, dx, exaggerate, 315) + 0.2 * hillshade(h, dx, exaggerate, 250) + 0.2 * hillshade(h, dx, exaggerate, 20)


def _exag(dx):
    return float(np.interp(dx, [8, 64, 256, 1024], [1.0, 1.6, 2.6, 4.0]))


def _sea_rgb(h, dx):
    depth = np.clip(-h, 0, None)
    v = 1 - np.clip(np.log1p(depth / 12.0) / np.log1p(1500 / 12.0), 0, 1)
    rgb = SEA(v)[..., :3]
    s = shade(ndi.gaussian_filter(np.minimum(h, 0), 1.5), dx, _exag(dx) * 0.6)[..., None]
    return np.clip(rgb * (0.82 + 0.3 * s), 0, 1)


def natural_flow(q, boost=None):
    """Undo the erosion run's life-size boost (DECISIONS.md, 17 December) to get the flow the rain really supplies.

    boost is the config's run.river_boost dict; q is in m3/yr. Below from_m3s the boost is 1; above it the stored flow is
    qn x min((qn / q0) ^ p, max), which is inverted exactly. The map draws rivers from this, so that what is drawn follows
    the basin and its rain, not the boost.
    """
    if not boost or float(boost.get("power", 0.0)) <= 0 or float(boost.get("great_full_m3s", 0.0)) > 0:
        return q                    # no boost, or a boost kept to a few great rivers: those are drawn as wide as they were built
    q0, p, bmax = float(boost.get("from_m3s", 0.5)) * 3.156e7, float(boost["power"]), float(boost.get("max", 400.0))
    q = np.asarray(q, np.float64)
    qn = np.where(q > q0, q0 * (q / q0) ** (1.0 / (1.0 + p)), q)
    capped = qn > q0 * bmax ** (1.0 / p)
    return np.where(capped, q / bmax, qn)


def _water_overlay(img, q, surf, h, ocean, dx, river_from=None, boost=None):
    """Lakes as flat blue; rivers as blue lines that strengthen with flow.

    With boost given, which rivers show follows the natural flow: a stream shows from about 0.05 m3/s (a basin of a few km2
    in wet country, the density of rivers on a 1:250,000 map of Devon or Brittany). Its drawn width follows the flow it
    was built with (boost included), growing as the square root of flow, as real channel width does (Leopold and Maddock 1953). The line is softened so the cell-to-cell
    path of the erosion run does not show as a staircase.
    """
    lake = (~ocean) & (surf - h > 1.0)
    lake = ndi.binary_opening(lake, iterations=1) if dx <= 64 else lake
    if boost:
        qn = natural_flow(q, boost) / 3.156e7 * (~ocean)                                # m3/s
        a = np.clip(np.log10(np.maximum(qn, 1e-6) / 0.05) / 1.3, 0, 1)
        wpx = np.clip(7.0 * np.sqrt(np.maximum(q / 3.156e7 * (~ocean), 0)) * 1.25 / dx, 0, 3.0)             # drawn half-width in cells: 2.5 times the real width (7 x sqrt(flow)), so only a great river is drawn wider than one line
        wide = np.zeros_like(a)
        for r in (1, 2, 3):
            m = wpx >= r
            if m.any():
                wide = np.maximum(wide, ndi.grey_dilation(a * m, size=2 * r + 1))
        a = np.maximum(a, 0.8 * wide)
        a = np.clip(ndi.gaussian_filter(a, 0.6) * 1.6, 0, 1) * (~ocean)
    else:
        q_min = river_from or 6e6 * (dx / 64.0) ** 0.5
        a = np.clip(np.log10(np.maximum(q, 1.0) / q_min) / 1.6, 0, 1) * (~ocean)
        if dx <= 64:
            a = np.maximum(a, 0.6 * ndi.maximum_filter(a * (a > 0.9), 3))                # the largest rivers get some width
    blue = np.array(to_rgb("#2f6fb3"))
    img = img * (1 - 0.85 * a[..., None]) + blue * 0.85 * a[..., None]
    img[lake] = to_rgb("#4d8fc4")
    return img


def _near(mask, cells):
    return ndi.binary_dilation(mask, iterations=max(1, int(round(cells)))) if mask.any() else mask


def natural(h, ocean, rain, temp, q, surf, dx, river_from=None, sed=None, units=None, unit_names=None, lat=None, boost=None):
    """What the land would look like from above: cover from climate, lit relief, water.

    With sed, units (and their names) and lat it also shows what the coast is made of: sand beaches, coral reef
    crests with clear lagoons behind them, mangrove on sheltered mud, young ash round active vents, and the
    colour of shallow water over sand in warm seas.
    """
    pet = np.maximum(0.25, 0.058 * temp + 0.20)
    wet = np.log(np.clip(rain / pet, _W[0], _W[-1]))
    ti = np.interp(temp, _T, np.arange(len(_T)))
    wi = np.interp(wet, np.log(_W), np.arange(len(_W)))
    rgb = np.stack([ndi.map_coordinates(_COVER[..., c], [ti, wi], order=1, mode="nearest") for c in range(3)], -1)
    gy, gx = np.gradient(h, dx)
    slope = np.hypot(gx, gy)
    bare = np.clip((slope - 0.75) / 0.5, 0, 1)[..., None] * 0.8                       # cliffs and crags show their rock
    rgb = rgb * (1 - bare) + np.array(to_rgb("#8c857c")) * bare
    snow = np.clip((-2.0 - temp) / 2.5, 0, 1)[..., None] * np.clip(1.3 - slope, 0.25, 1)[..., None]
    rgb = rgb * (1 - snow) + np.array([0.97, 0.98, 1.0]) * snow
    uid = {n: i for i, n in enumerate(unit_names or [])}
    warm = np.zeros(h.shape, np.float32) if lat is None else np.clip((29.5 - lat) / 3.0, 0, 1).astype(np.float32)
    px = 1000.0 / dx                                                                    # cells per km
    if units is not None and "ash" in uid:                                              # young ash and lava: bare grey, greening at its edges
        ash = ndi.gaussian_filter((units == uid["ash"]).astype(np.float32), 0.6)[..., None]
        rgb = rgb * (1 - 0.85 * ash) + np.array(to_rgb("#6e655c")) * 0.85 * ash
    if sed is not None:
        coastal = _near(ocean, 1.5) & ~ocean
        low = np.clip((4.0 - h) / 3.0, 0, 1) * np.clip((sed - 0.2) / 0.6, 0, 1)
        flat = np.clip((0.05 - slope) / 0.04, 0, 1)
        # mangrove: warm, wet, flat mud close to sheltered water (little open sea within 1.5 km)
        open_sea = ndi.uniform_filter(ocean.astype(np.float32), max(3, int(1.5 * px) | 1))
        mud = low * flat * warm * np.clip((0.55 - open_sea) / 0.25, 0, 1) * np.clip((rain - 0.8) / 0.5, 0, 1)
        mud *= (_near(ocean, 0.4 * px) & ~ocean)
        rgb = rgb * (1 - 0.8 * mud[..., None]) + np.array(to_rgb("#2f4f2c")) * 0.8 * mud[..., None]
        # beaches: loose sand at the water's edge; white coral sand in warm seas, grey-brown in cold ones
        beach = (coastal * low * (1 - mud))[..., None]
        sand = np.array(to_rgb("#efe6cf")) * warm[..., None] + np.array(to_rgb("#bdb29a")) * (1 - warm[..., None])
        rgb = rgb * (1 - 0.85 * beach) + sand * 0.85 * beach
    if units is not None and "reef" in uid:                                             # coral cays: sand islands
        cay = ((units == uid["reef"]) & ~ocean)[..., None]
        rgb = np.where(cay, np.array(to_rgb("#efe6cf")), rgb)
    s = shade(np.where(ocean, 0, h), dx, _exag(dx))[..., None]
    rgb = np.clip(rgb * (0.48 + 0.80 * s), 0, 1)
    sea = _sea_rgb(h, dx)
    if lat is not None and warm.any():                                                  # warm clear water over white sand
        depth = np.clip(-h, 0, None)
        clear = (np.clip(1 - depth / 45.0, 0, 1) ** 1.2 * warm)[..., None]
        tq = np.array(to_rgb("#2fb7c4")) * (1 - np.clip(depth / 45.0, 0, 1))[..., None] + np.array(to_rgb("#1b6f9a")) * np.clip(depth / 45.0, 0, 1)[..., None]
        tq = tq + (np.array(to_rgb("#a6eee2")) - tq) * np.clip(1 - depth / 4.0, 0, 1)[..., None] * 0.7
        sea = sea * (1 - clear) + tq * clear
        if units is not None and "reef" in uid:                                         # the reef crest: a dark broken line with surf on it
            coral = (units == uid["reef"]) & ocean
            crest = coral & _near(ocean & (h < -8), 0.25 * px)
            crest_f = ndi.gaussian_filter(crest.astype(np.float32), 0.5)[..., None] * warm[..., None]
            sea = sea * (1 - 0.75 * crest_f) + np.array(to_rgb("#5d6b55")) * 0.75 * crest_f
            surf_l = (crest & ~_near(coral & ~crest, 1)).astype(np.float32)
            surf_l = ndi.gaussian_filter(surf_l, 0.5)[..., None] * warm[..., None] * 0.5
            sea = sea * (1 - surf_l) + surf_l
    img = np.where(ocean[..., None], sea, rgb)
    return _coast(_water_overlay(img, q, surf, h, ocean, dx, river_from, boost), ocean)


def relief(h, ocean, dx, top=None, q=None, surf=None):
    top = top or max(600.0, float(np.percentile(h[~ocean], 99.95))) if (~ocean).any() else 1000.0
    rgb = HYPSO(np.clip(h / top, 0, 1) ** 0.8)[..., :3]
    s = shade(np.where(ocean, 0, h), dx, _exag(dx))[..., None]
    img = np.where(ocean[..., None], _sea_rgb(h, dx), np.clip(rgb * (0.4 + 0.9 * s), 0, 1))
    if q is not None:
        img = _water_overlay(img, q, surf, h, ocean, dx)
    return _coast(img, ocean)


def geology(units, sed, h, ocean, dx, colours, alluvium="#fbf3c4"):
    cols = np.array([to_rgb(c) for c in colours])
    rgb = cols[units]
    rgb = np.where((sed > 1.5)[..., None], np.array(to_rgb(alluvium)), rgb)
    s = shade(np.where(ocean, 0, h), dx, _exag(dx))[..., None]
    img = np.where(ocean[..., None], np.array(to_rgb("#dfe8ee")) * np.ones_like(rgb), np.clip(rgb * (0.55 + 0.6 * s), 0, 1))
    return _coast(img, ocean)


def rainfall(rain, h, ocean, dx, top=4.0):
    rgb = RAIN(np.clip(rain / top, 0, 1) ** 0.75)[..., :3]
    s = shade(np.where(ocean, 0, h), dx, _exag(dx))[..., None]
    img = np.where(ocean[..., None], rgb * 0.35 + 0.62, np.clip(rgb * (0.6 + 0.5 * s), 0, 1))
    return _coast(img, ocean)


def _coast(img, ocean):
    edge = ocean & ndi.binary_dilation(~ocean)
    img = img.copy()
    img[edge] = img[edge] * 0.55
    return img


def save(img: np.ndarray, path, title=None, km_per_px=None, lat=None, note=None):
    """Write a map with a title, a scale bar and latitude ticks."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    hpx, wpx = img.shape[:2]
    fw = 13.0
    top = 0.75 if title else 0.1
    fh = fw * 0.92 * hpx / wpx + top + 0.25
    fig = plt.figure(figsize=(fw, fh), dpi=max(72, min(200, int(wpx / (fw * 0.92)) + 1)), facecolor="#f6f2e8")
    ax = fig.add_axes([0.055, 0.2 / fh, 0.92, fw * 0.92 * hpx / wpx / fh])
    ax.imshow(img, interpolation="lanczos")
    ax.set_xticks([])
    if lat is not None:
        ticks = [v for v in range(20, 66, 5) if lat.min() <= v <= lat.max()]
        ax.set_yticks([float(np.interp(v, lat[::-1], np.arange(hpx)[::-1])) for v in ticks])
        ax.set_yticklabels([f"{v}°N" for v in ticks], fontsize=10)
    else:
        ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    if km_per_px:
        nice = [1, 2, 5, 10, 20, 25, 50]
        bar = max(n for n in nice if n / km_per_px < wpx * 0.2)
        x1 = wpx * 0.97
        ax.plot([x1 - bar / km_per_px, x1], [hpx * 0.965] * 2, color="white", lw=3.5, solid_capstyle="butt")
        ax.text(x1 - bar / km_per_px / 2, hpx * 0.955, f"{bar} km", color="white", ha="center", va="bottom", fontsize=11, weight="bold")
    if title:
        fig.text(0.055, 1 - 0.18 / fh, title, fontsize=17, weight="bold", va="top")
    if note:
        fig.text(0.055, 1 - 0.52 / fh, note, fontsize=10.5, va="top", color="#333")
    fig.savefig(path, facecolor=fig.get_facecolor())
    plt.close(fig)
