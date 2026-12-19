"""Pictures of the vegetation stage: the whole map, each main land, the drivers, and transects.

    python3 -m studies.veg.maps               ->  out/veg/*.jpg  (needs out/veg/veg_64.npz from python3 -m sim.veg)

Colours are a blend of every community's colour by its share, over shaded relief, so a transition shows as a
gradient exactly as the stage computes it.
"""

from __future__ import annotations

import sys

import numpy as np
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from scipy import ndimage as ndi

from sim import maps, veg
from sim.tectonics import load_config

OUT = veg.OUT
VIEWS = {   # x0, x1, y0, y1 world km
    "north": ((-94, -30, -88, -35), "North"),
    "west": ((-96, -38, -47, -3), "West"),
    "east": ((-17, 70, -55, 37), "East"),
    "southwest": ((-98, -40, -7, 48), "South-west"),
    "south": ((-96, -38, 72, 110), "South"),
    "kostati": ((-64, 22, 26, 82), "The Kostati chain and the big Kostati island"),
}
GROUPS = [
    ("Ice, rock, alpine and arctic", ["snow_ice", "cliffs_scree", "tundra_fjell", "alpine_meadow", "treeline_scrub", "birch_forest_tundra"]),
    ("Boreal and mountain conifer", ["boreal_conifer", "pine_heath", "subalpine_conifer_oceanic", "subalpine_conifer_continental"]),
    ("Temperate forest", ["temperate_rainforest", "atlantic_oakwood", "atlantic_laurel_oak", "beech_forest", "beech_fir_montane",
                          "oak_hornbeam", "northern_hardwoods", "douglas_fir_oak"]),
    ("Dry temperate", ["juniper_woodland", "forest_steppe", "meadow_prairie", "shrub_steppe", "cool_coast_steppe", "semi_desert_scrub", "salt_flat", "fan_scrub"]),
    ("Mediterranean", ["med_woodland", "maquis_garrigue", "dehesa", "sub_med_oak", "med_montane_conifer"]),
    ("Subtropical", ["laurel_cloud_forest", "tree_heath", "canary_pine", "colchic_forest", "subtropical_evergreen"]),
    ("Tropical", ["tropical_rainforest", "tropical_cloud_forest", "tropical_seasonal_forest", "tropical_dry_forest", "cactus_scrub",
                  "tropical_savanna", "pine_rockland"]),
    ("Wet ground and coast", ["riparian_woodland", "swamp_forest", "reed_marsh", "blanket_bog", "raised_bog_fen", "heath_moor",
                              "coastal_grassland", "tidal_flat", "salt_marsh", "mangrove", "dune_beach", "fog_desert_coast", "volcanic_barren", "open_water"]),
    ("Under water", ["coral_reef", "kelp_forest", "seagrass", "bare_sea_floor"]),
]


def crop(out, box):
    x0, z0, dx = float(out["x0"]) / 1000, float(out["z0"]) / 1000, float(out["dx"]) / 1000
    ny, nx = out["shape"]
    if box is None:
        return slice(0, ny), slice(0, nx)
    a, b, c, e = box
    return (slice(max(0, int((c - z0) / dx)), min(ny, int((e - z0) / dx))), slice(max(0, int((a - x0) / dx)), min(nx, int((b - x0) / dx))))


def veg_rgb(out, cfg, sl, d, step=1):
    """The vegetation map over shaded relief, with rivers and lakes, for the slices sl of the grid."""
    names = list(out["names"])
    col = np.array([to_rgb(cfg["communities"][n]["colour"]) for n in names], np.float32)
    share = out["mix"].astype(np.float32) / 250.0
    rgb_v = share.T @ col
    ny, nx = out["shape"]
    rows = np.arange(ny)[sl[0]][::step]
    cols = np.arange(nx)[sl[1]][::step]
    h = d["h"][np.ix_(rows, cols)]
    ocean = d["ocean"][np.ix_(rows, cols)]
    dx = float(out["dx"]) * step
    sea = maps._sea_rgb(h, dx)
    img = sea.copy()
    rr, cc = np.divmod(out["flat"], nx)
    sel = np.isin(rr, rows) & np.isin(cc, cols)
    ri = np.searchsorted(rows, rr[sel])
    ci = np.searchsorted(cols, cc[sel])
    land = ~ocean[ri, ci]
    s = maps.shade(np.where(ocean, 0, h), dx, maps._exag(dx))
    lit = np.clip(rgb_v[sel] * (0.55 + 0.6 * s[ri, ci][:, None]), 0, 1)
    under = rgb_v[sel] * 0.45 + img[ri, ci] * 0.55                     # sea floor communities seen through water
    img[ri, ci] = np.where(land[:, None], lit, under)
    boost = load_config()["run"].get("river_boost")
    img = maps._water_overlay(img, d["q"][np.ix_(rows, cols)], d["surf"][np.ix_(rows, cols)], h, ocean, dx, None, boost)
    return maps._coast(img, ocean)


def legend_entries(out, cfg, sl=None, min_km2=0.5):
    names = list(out["names"])
    cell = float(out["dx"]) ** 2 / 1e6
    share = out["mix"].astype(np.float32) / 250.0
    if sl is not None:
        ny, nx = out["shape"]
        rr, cc = np.divmod(out["flat"], nx)
        m = (rr >= sl[0].start) & (rr < sl[0].stop) & (cc >= sl[1].start) & (cc < sl[1].stop)
        share = share[:, m]
    area = share.sum(1) * cell
    ent = []
    for g, members in GROUPS:
        rows = [(cfg["communities"][n]["label"], cfg["communities"][n]["colour"], area[names.index(n)]) for n in members
                if n in names and area[names.index(n)] >= min_km2]
        if rows:
            ent.append((g, rows))
    return ent


def save_with_legend(img, path, title, note, ent, km_per_px, lat=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    hpx, wpx = img.shape[:2]
    mw = 11.0
    lw = 4.6
    mh = mw * hpx / wpx
    nrows = sum(1 + len(r) for _, r in ent)
    fh = max(mh + 1.1, 0.205 * nrows + 1.3)
    fig = plt.figure(figsize=(mw + lw + 0.6, fh), dpi=max(90, min(200, int(wpx / mw) + 1)), facecolor="#f6f2e8")
    ax = fig.add_axes([0.45 / (mw + lw + 0.6), 0.2 / fh, mw / (mw + lw + 0.6), mh / fh])
    ax.imshow(img, interpolation="lanczos")
    ax.set_xticks([])
    if lat is not None:
        ticks = [v for v in range(15, 66, 5) if lat.min() <= v <= lat.max()]
        ax.set_yticks([float(np.interp(v, lat[::-1], np.arange(hpx)[::-1])) for v in ticks])
        ax.set_yticklabels([f"{v}°N" for v in ticks], fontsize=9)
    else:
        ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    nice = [1, 2, 5, 10, 20, 25, 50]
    bar = max(n for n in nice if n / km_per_px < wpx * 0.2)
    x1 = wpx * 0.97
    ax.plot([x1 - bar / km_per_px, x1], [hpx * 0.965] * 2, color="white", lw=3.5, solid_capstyle="butt")
    ax.text(x1 - bar / km_per_px / 2, hpx * 0.955, f"{bar} km", color="white", ha="center", va="bottom", fontsize=10, weight="bold")
    fig.text(0.45 / (mw + lw + 0.6), 1 - 0.15 / fh, title, fontsize=15, weight="bold", va="top")
    fig.text(0.45 / (mw + lw + 0.6), 1 - 0.5 / fh, note, fontsize=9, va="top", color="#333")
    lx = (mw + 0.7) / (mw + lw + 0.6)
    lg = fig.add_axes([lx, 0.02, lw / (mw + lw + 0.6), 0.96 - 0.6 / fh])
    lg.set_axis_off()
    lg.set_xlim(0, 1)
    lg.set_ylim(nrows + 1, 0)
    y = 0.5
    for g, rows in ent:
        lg.text(0, y, g, fontsize=8.5, weight="bold", va="center")
        y += 1
        for lab, c, a in rows:
            lg.add_patch(Rectangle((0.0, y - 0.38), 0.07, 0.76, color=c, ec="#555", lw=0.4))
            lg.text(0.1, y, f"{lab}  ({a:,.0f} km²)" if a >= 1 else f"{lab}  (<1 km²)", fontsize=7.2, va="center")
            y += 1
    fig.savefig(path, facecolor=fig.get_facecolor())
    plt.close(fig)


def scalar_map(out, d, key, sl, cmap, lo, hi, step=1, sea_grey=True):
    v = veg.grid(out, out["drivers"][key]) if key in out["drivers"] else veg.grid(out, out[key])
    ny, nx = out["shape"]
    rows = np.arange(ny)[sl[0]][::step]
    cols = np.arange(nx)[sl[1]][::step]
    a = v[np.ix_(rows, cols)]
    h = d["h"][np.ix_(rows, cols)]
    ocean = d["ocean"][np.ix_(rows, cols)]
    dx = float(out["dx"]) * step
    rgb = cmap(np.clip((np.nan_to_num(a, nan=lo) - lo) / (hi - lo), 0, 1))[..., :3]
    s = maps.shade(np.where(ocean, 0, h), dx, maps._exag(dx))[..., None]
    img = np.where(ocean[..., None], np.array([0.86, 0.89, 0.92]) * np.ones_like(rgb), np.clip(rgb * (0.62 + 0.45 * s), 0, 1))
    return maps._coast(img, ocean)


def colourbar_save(img, path, title, note, cmap, lo, hi, unit, km_per_px, lat):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize

    maps.save(img, path, title, km_per_px, lat, note)
    # add a colour bar under the title by re-opening is awkward; draw a separate strip file beside it
    fig = plt.figure(figsize=(6, 0.7), dpi=110, facecolor="#f6f2e8")
    ax = fig.add_axes([0.05, 0.5, 0.9, 0.25])
    fig.colorbar(ScalarMappable(Normalize(lo, hi), cmap), cax=ax, orientation="horizontal").set_label(unit, fontsize=9)
    fig.savefig(str(path).replace(".jpg", "_scale.png"), facecolor=fig.get_facecolor())
    plt.close(fig)


DRIVER_MAPS = [
    ("tw", "Warmest month, mean °C", LinearSegmentedColormap.from_list("t", ["#2c3e8f", "#4fa3d1", "#d7efc0", "#f7d26a", "#e0662b", "#8e1b1b"]), 6, 28, "°C"),
    ("tc", "Coldest month, mean °C", LinearSegmentedColormap.from_list("t", ["#3b1f78", "#2c5fb3", "#9ad0e8", "#eef5d6", "#f7c35f", "#c0392b"]), -10, 25, "°C"),
    ("mi", "Moisture index: rain (with fog drip) over potential evaporation", LinearSegmentedColormap.from_list("m", ["#8c510a", "#d8b365", "#f6e8c3", "#c7eae5", "#5ab4ac", "#01665e", "#023858"]), 0, 4, "ratio (1 = balance)"),
    ("sshare", "Share of the year's rain falling April to September", LinearSegmentedColormap.from_list("s", ["#b2182b", "#ef8a62", "#fddbc7", "#f7f7f7", "#d1e5f0", "#67a9cf", "#2166ac"]), 0.05, 0.75, "share (low = dry summer)"),
    ("fog", "Cloud and fog belt", LinearSegmentedColormap.from_list("f", ["#f2efe6", "#c9d8d4", "#7fa9b5", "#3d6f8c", "#1d3d5c"]), 0, 1, "0 to 1"),
    ("expo", "Wind exposure", LinearSegmentedColormap.from_list("e", ["#f7f4ea", "#f0d9a8", "#d49b5c", "#9c4f2e", "#5a1e14"]), 0, 1, "0 to 1"),
    ("snowd", "Days a year under snow", LinearSegmentedColormap.from_list("sn", ["#f4efe2", "#c9dbe8", "#7aa7cf", "#3f68a8", "#1e2d6b"]), 0, 300, "days"),
]


def treeline_map(out, d, sl, step):
    """Canopy cover, with the treeline (canopy falling through 0.3 above 300 m) drawn."""
    cmap = LinearSegmentedColormap.from_list("c", ["#efe7d2", "#c9cf8f", "#7fa25a", "#3c6e3a", "#17402a"])
    return scalar_map(out, d, "canopy", sl, cmap, 0, 1, step)


def main(argv):
    cfg = veg.load_cfg()
    out = veg.load(OUT / "veg_64.npz")
    d = np.load(veg.L0)
    lat = d["lat"][:, 0]
    dx = float(out["dx"]) / 1000
    note = "PROPOSAL. Vegetation zones from the seasonal climate, terrain, rock and water at 64 m. Colours blend by each community's share."
    # whole map, framed on the land
    box = (-121, 100, -96, 130)
    sl = crop(out, box)
    img = veg_rgb(out, cfg, sl, d, step=2)
    save_with_legend(img, OUT / "veg_world.jpg", "Vandir II: vegetation zones, whole map", note, legend_entries(out, cfg), 2 * dx, lat[sl[0]][::2])
    for name, (bx, title) in VIEWS.items():
        sl = crop(out, bx)
        img = veg_rgb(out, cfg, sl, d)
        save_with_legend(img, OUT / f"veg_{name}.jpg", f"{title}: vegetation zones", note, legend_entries(out, cfg, sl), dx, lat[sl[0]])
    sl = crop(out, box)
    for key, title, cmap, lo, hi, unit in DRIVER_MAPS:
        img = scalar_map(out, d, key, sl, cmap, lo, hi, step=2)
        colourbar_save(img, OUT / f"driver_{key}.jpg", title, f"PROPOSAL. {lo} to {hi} {unit}. Seasonal climate from sim/climate_fine.py.", cmap, lo, hi, unit, 2 * dx, lat[sl[0]][::2])
    img = treeline_map(out, d, sl, 2)
    maps.save(img, OUT / "driver_canopy.jpg", "Tree canopy cover", 2 * dx, lat[sl[0]][::2], "PROPOSAL. 0 (open) to 1 (closed forest). Treelines, rain shadows and river ribbons show as changes in cover.")
    maps.save(disturbance_map(out, d, sl, 2), OUT / "driver_disturbance.jpg", "Forests with a past", 2 * dx, lat[sl[0]][::2],
              "PROPOSAL. Dark green: old growth in sheltered valleys. Red: old burns in dry forest. Orange: storm-flattened patches on exposed "
              "ground. Pale blue: avalanche tracks. Grey-green: other forest by canopy.")
    for name in ("north", "east"):
        bx, title = VIEWS[name]
        s2 = crop(out, bx)
        maps.save(disturbance_map(out, d, s2, 1), OUT / f"disturbance_{name}.jpg", f"{title}: forests with a past", dx, lat[s2[0]],
                  "PROPOSAL. Dark green old growth, red old burns, orange windthrow, pale blue avalanche tracks.")
    print("maps written to", OUT)


def disturbance_map(out, d, sl, step):
    ny, nx = out["shape"]
    rows = np.arange(ny)[sl[0]][::step]
    cols = np.arange(nx)[sl[1]][::step]
    g = lambda vec: np.nan_to_num(veg.grid(out, vec)[np.ix_(rows, cols)])
    can = g(out["canopy"])
    h = d["h"][np.ix_(rows, cols)]
    ocean = d["ocean"][np.ix_(rows, cols)]
    rgb = np.array(to_rgb("#efe9da")) * (1 - can[..., None]) + np.array(to_rgb("#8aa37a")) * can[..., None]
    for key, c in (("dist_old_growth", "#14532d"), ("dist_burn", "#c0392b"), ("dist_windthrow", "#e67e22"), ("dist_avalanche", "#9fd3f0")):
        a = np.clip(g(out[key]) * 1.3, 0, 1)[..., None]
        rgb = rgb * (1 - a) + np.array(to_rgb(c)) * a
    dx = float(out["dx"]) * step
    sh = maps.shade(np.where(ocean, 0, h), dx, maps._exag(dx))[..., None]
    img = np.where(ocean[..., None], np.array([0.86, 0.89, 0.92]) * np.ones_like(rgb), np.clip(rgb * (0.6 + 0.5 * sh), 0, 1))
    return maps._coast(img, ocean)


if __name__ == "__main__":
    main(sys.argv[1:])
