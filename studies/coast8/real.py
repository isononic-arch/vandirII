"""Real coasts at 8 m for the coast yardsticks (PROPOSAL, 19 December 2026).

    python3 -m studies.coast8.real [name ...]   ->  out/coast8/real/<name>.npz, real.json

Source: USGS 3DEP (bare-earth lidar, 1 to 3 m, where flown; else about 10 m), through the National Map's
exportImage service, read at 2 m and averaged to 8 m. The terrarium tiles were tried first and rejected here: on
these coasts their sea-floor blend runs over the beach and smears the shoreline. Canadian places are left out (no
3DEP). Each place is a window sampled at 8 m, our cell size, and measured with
studies/coast8/measure.py exactly as our tiles are. `expo` is the place's wave exposure as judged from the map
(open Pacific swell, partly sheltered, sheltered), used to compare like with like.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

from studies.coast8 import measure as M

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "coast8" / "real"

PLACES = [
    # open Pacific coasts (wave power 30 to 50 kW/m)
    dict(name="cape_perpetua", lat=44.285, lon=-124.105, km=6, expo="exposed", note="Oregon: basalt headlands, coves, low cliffs, Devils Churn"),
    dict(name="cannon_beach", lat=45.880, lon=-123.965, km=6, expo="exposed", note="Oregon: wide sand beach, Haystack Rock, Tillamook Head"),
    dict(name="la_push", lat=47.905, lon=-124.630, km=6, expo="exposed", note="Olympic coast: Rialto and First Beach, James Island, sea stacks"),
    dict(name="kalaloch", lat=47.640, lon=-124.390, km=6, expo="exposed", note="Olympic coast: beaches under till bluffs, Ruby Beach to the north"),
    dict(name="otter_rock", lat=44.750, lon=-124.065, km=6, expo="exposed", note="Oregon: Devils Punchbowl, cliffs of sandstone and basalt, Beverly Beach"),
    # drowned hilly and steep rocky coasts, nearer West's own kind of coast than Oregon's marine terraces
    dict(name="acadia", lat=44.315, lon=-68.190, km=6, expo="exposed", msl=0.1, note="Maine: Mount Desert Island's Otter Cliffs and Sand Beach, granite, drowned coast, spring range about 3.8 m"),
    dict(name="schoodic", lat=44.345, lon=-68.055, km=6, expo="exposed", msl=0.1, note="Maine: Schoodic Point, granite ledges, coves"),
    dict(name="big_sur", lat=36.230, lon=-121.800, km=6, expo="exposed", msl=0.9, note="California: Big Sur near Pfeiffer, mountains straight into the sea"),
    # range coasts: mountains meeting an open ocean (asked for by the lead, 19 December)
    dict(name="olympic_north", lat=48.235, lon=-124.690, km=6, expo="exposed", note="Olympic coast north: Point of Arches and Shi Shi, stacks"),
    dict(name="lost_coast", lat=40.100, lon=-124.080, km=6, expo="exposed", msl=0.9, note="California: Lost Coast under the King Range"),
    dict(name="vancouver_island", lat=48.700, lon=-124.830, km=8, expo="exposed", src="terrarium", msl=0.0,
         note="Vancouver Island's west coast: Carmanah to Pachena, under the coast range (CDEM, about 20 m)"),
    dict(name="paparoa", lat=-42.110, lon=171.335, km=8, expo="exposed", src="terrarium", msl=0.0,
         note="New Zealand: Paparoa coast at Punakaiki, limestone and granite under a range (LINZ, about 8 to 15 m)"),
    # bay-head deltas at river mouths (the lead's yardsticks for New Vanton's river mouth; Canadian ones on CDEM)
    dict(name="goldstream", lat=48.480, lon=-123.552, km=4, expo="sheltered", src="terrarium", msl=0.0, note="Goldstream estuary at the head of Saanich Inlet"),
    dict(name="cowichan", lat=48.768, lon=-123.625, km=6, expo="sheltered", src="terrarium", msl=0.0, note="Cowichan Bay: the Cowichan and Koksilah delta"),
    dict(name="nanaimo_estuary", lat=49.137, lon=-123.890, km=6, expo="sheltered", src="terrarium", msl=0.0, note="Nanaimo River estuary"),
    dict(name="squamish", lat=49.690, lon=-123.165, km=6, expo="sheltered", src="terrarium", msl=0.0, note="Squamish estuary at the head of Howe Sound"),
    dict(name="skokomish", lat=47.350, lon=-123.115, km=6, expo="sheltered", msl=1.2, note="Skokomish delta at the head of Hood Canal (lidar)"),
    dict(name="nisqually", lat=47.090, lon=-122.705, km=6, expo="sheltered", msl=1.2, note="Nisqually delta, Puget Sound (lidar)"),
    # partly sheltered (strait of Juan de Fuca: swell much reduced, local wind sea)
    dict(name="dungeness", lat=48.160, lon=-123.140, km=10, expo="partly", note="Dungeness Spit, 8 km, under till bluffs 30 to 60 m"),
    # sheltered, with tide flats and marsh
    dict(name="willapa", lat=46.500, lon=-123.950, km=12, expo="sheltered", note="Willapa Bay: tide flats and salt marsh, spring range about 2.7 m"),
    dict(name="padilla_bay", lat=48.500, lon=-122.500, km=8, expo="sheltered", note="Padilla Bay, Puget Sound: wide flats, spring range about 3 m"),
]


URL3DEP = ("https://elevation.nationalmap.gov/arcgis/rest/services/3DEPElevation/ImageServer/exportImage?"
           "bbox={x0},{y0},{x1},{y1}&bboxSR={epsg}&imageSR={epsg}&size={n},{n}&format=tiff&pixelType=F32"
           "&interpolation=RSP_BilinearInterpolation&f=image")


def fetch_terrarium(p, cell_m=8.0):
    """Outside the United States: the raw high-zoom terrarium tiles (studies/reference/fetch.py), 2 x 2 supersampled,
    with no sea-floor fill (the fill smears the shore). Coarser than lidar: CDEM about 20 m, LINZ about 8 to 15 m."""
    from studies.reference import fetch
    z = fetch.choose_zoom(abs(p["lat"]), cell_m)
    q = dict(name=p["name"], lat=p["lat"], lon=p["lon"], width_km=p["km"], height_km=p["km"], cell_m=cell_m)
    nx, ny, lon, lat = fetch.grid_lonlat(q, 2)
    LON, LAT = np.meshgrid(lon, lat)
    v, _, _ = fetch.sample_zoom(lambda zz: fetch.merc_px(LON, LAT, zz), z, 6, fetch.Stats())
    h = v.reshape(ny, 2, nx, 2).mean(axis=(1, 3)).astype(np.float32)
    return h, dict(native_res_m=fetch.native_res(abs(p["lat"]), z))


def fetch_place(p, cell_m=8.0, sub_m=2.0):
    if p.get("src") == "terrarium":
        return fetch_terrarium(p, cell_m)
    """USGS 3DEP (lidar where flown, 1 to 3 m; 1/3 arc-second, about 10 m, elsewhere), read at `sub_m` in the place's UTM zone
    and block-averaged to `cell_m`. The source holds the sea at 0 m, so the sea is ground at or below `SEA_M` joined
    to a large water body; the sea floor is not measured. Pieces of 1,000 px are fetched and cached."""
    import urllib.request
    import pyproj
    import tifffile
    epsg = 32600 + int((p["lon"] + 180) // 6) + 1                      # the place's own UTM zone
    tr = pyproj.Transformer.from_crs(4326, epsg, always_xy=True)
    cx, cy = tr.transform(p["lon"], p["lat"])
    half = p["km"] * 500.0
    npx = int(round(2 * half / sub_m))
    piece = 1000
    full = np.zeros((npx, npx), np.float32)
    cache = OUT / "cache"
    cache.mkdir(parents=True, exist_ok=True)
    for i in range(0, npx, piece):
        for j in range(0, npx, piece):
            x0 = cx - half + j * sub_m
            y1 = cy + half - i * sub_m
            f = cache / f"{p['name']}_{i}_{j}_{sub_m}.tif"
            if not f.exists():
                url = URL3DEP.format(epsg=epsg, x0=x0, y0=y1 - piece * sub_m, x1=x0 + piece * sub_m, y1=y1, n=piece)
                req = urllib.request.Request(url, headers={"User-Agent": "terrain-reference-fetch"})
                for attempt in range(6):
                    try:
                        f.write_bytes(urllib.request.urlopen(req, timeout=300).read())
                        break
                    except Exception:
                        if attempt == 5:
                            raise
                        time.sleep(5 * 2 ** attempt)
            a = tifffile.imread(f).astype(np.float32)
            a = np.where(np.isfinite(a) & (np.abs(a) < 1e4), a, 0.0)
            full[i:i + piece, j:j + piece] = a[: npx - i, : npx - j]
    k = int(round(cell_m / sub_m))
    m = npx // k * k
    h = full[:m, :m].reshape(m // k, k, m // k, k).mean(axis=(1, 3))
    return h, dict(native_res_m=sub_m)


# Mean sea level above NAVD88 (the data's zero): about 1.1 m on Oregon's and Washington's outer coast and 1.2 m in
# Puget Sound, about 0.1 m in Maine and 0.9 m at Big Sur (per place, `msl`) (memory, NOAA tidal datums at Newport, Toke Point, Port Townsend). The data's own water surface (0 m) is
# whatever the tide was when the lidar was flown, often near low water, so ground between 0 m and mean sea level is
# measured as intertidal (inter_w), not as land.
MSL = 1.1


def flat_water(h, top_m=4.0):
    """Hydro-flattened water in the lidar: ground held exactly level (each water body at its own value, not always
    0 m) and low. Flat to 2 cm over 24 m."""
    from scipy import ndimage as ndi
    hh = h.astype(np.float64)
    m = ndi.uniform_filter(hh, 3)
    v = ndi.uniform_filter(hh * hh, 3) - m * m
    flat = (v < 0.02 ** 2) & (h < top_m)
    # survey patches hold their water at slightly different levels; the seams between them are not land
    w = ndi.binary_closing(flat, iterations=3, border_value=1)
    lab, n = ndi.label(~w)
    if n:
        sz = np.bincount(lab.ravel())
        sz[0] = 1 << 30
        w |= sz[lab] < 300                       # specks of 'land' under 0.02 km2 inside water are seams or bars
    return w & (h < top_m)


def main(names):
    OUT.mkdir(parents=True, exist_ok=True)
    res = {}
    jp = OUT / "real.json"
    if jp.exists():
        res = json.loads(jp.read_text())
    for p in PLACES:
        if names and p["name"] not in names:
            continue
        f = OUT / f"{p['name']}.npz"
        if f.exists():
            d = np.load(f)
            h = d["h"]
            native = float(d["native_res_m"])
        else:
            h, r = fetch_place(p)
            native = float(r["native_res_m"])
            np.savez_compressed(f, h=h, native_res_m=native)
        msl = p.get("msl", MSL)
        hm = h - msl
        sea = M.sea_of(hm, flat_water(h) & (np.abs(hm) < 3.0))
        T = M.transects(hm, sea, 8.0, low_water=-msl + 0.05)
        s = M.summary(T)
        s.update(expo=p["expo"], note=p["note"], tile_res_m=round(native, 1))
        res[p["name"]] = s
        print(p["name"], json.dumps(s))
    jp.write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(sys.argv[1:])
