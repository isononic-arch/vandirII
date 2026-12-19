"""Sharp karst yardsticks: USGS 3DEP 1 m bare-earth lidar DEMs, averaged to 8 m (PROPOSAL, iteration 7; the lead's review).

    python3 -m studies.east.lidar fetch          # downloads two 10 x 10 km tiles into out/east/lidar/ (about 420 MB, not in git)
    python3 -m studies.east.lidar measure        # doline numbers at 8 m, for the karst table

Places (both semi-arid karst):
  kaibab     Kaibab Plateau north of the Grand Canyon, Arizona: Kaibab limestone, sinkhole plain, about 0.5 m of rain
  gypsum     the Gypsum Plain east of the Guadalupe Mountains, Culberson County, Texas: Castile gypsum karst, 0.3 m of rain
Source: USGS 3DEP 1 m DEM (public domain), found through the National Map API (tnmaccess.nationalmap.gov), files on
prd-tnm.s3.amazonaws.com. Neither is a source of transferred detail.
"""

from __future__ import annotations

import sys
import urllib.request
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "east" / "lidar"
TILES = {
    "kaibab": "https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/1m/Projects/AZ_NorthKaibabNF_2019_B19/TIFF/"
              "USGS_1M_12_x38y404_AZ_NorthKaibabNF_2019_B19.tif",
    "gypsum": None,                                   # found by the API query below (TX_Pecos_Dallas_2018_D19, x55y353)
}
QUERY = {"gypsum": ("-104.40,31.85,-104.15,32.05", "TX_Pecos_Dallas_2018_D19", "x55y353")}


def url_of(name):
    if TILES.get(name):
        return TILES[name]
    import json
    bb, proj, xy = QUERY[name]
    q = ("https://tnmaccess.nationalmap.gov/api/v1/products?datasets=Digital%20Elevation%20Model%20(DEM)%201%20meter"
         f"&bbox={bb}&max=40&prodFormats=GeoTIFF")
    items = json.loads(urllib.request.urlopen(q, timeout=120).read())["items"]
    return next(it["downloadURL"] for it in items if proj in it["downloadURL"] and xy in it["downloadURL"])


def fetch(name):
    OUT.mkdir(parents=True, exist_ok=True)
    tif = OUT / f"{name}.tif"
    if not tif.exists():
        u = url_of(name)
        print("downloading", u, flush=True)
        tmp = tif.with_suffix(".part")
        with urllib.request.urlopen(u, timeout=600) as r, open(tmp, "wb") as f:
            while True:
                b = r.read(1 << 22)
                if not b:
                    break
                f.write(b)
        tmp.replace(tif)
    return tif


def to8(name):
    """The 1 m tile averaged to 8 m (nodata cells left out). Saved as out/east/lidar/<name>_8m.npz (h, valid)."""
    import tifffile
    p = OUT / f"{name}_8m.npz"
    if p.exists():
        d = np.load(p)
        return d["h"], d["valid"]
    a = tifffile.imread(fetch(name)).astype(np.float32)
    valid = np.isfinite(a) & (a > -1000)
    ny, nx = (a.shape[0] // 8) * 8, (a.shape[1] // 8) * 8
    a, valid = a[:ny, :nx], valid[:ny, :nx]
    s = np.where(valid, a, 0).reshape(ny // 8, 8, nx // 8, 8).sum(axis=(1, 3))
    n = valid.reshape(ny // 8, 8, nx // 8, 8).sum(axis=(1, 3))
    h = np.where(n > 32, s / np.maximum(n, 1), np.nan).astype(np.float32)
    np.savez_compressed(p, h=h, valid=n > 32)
    return h, n > 32


def measure():
    from studies.east.landforms import dolines
    rows = {}
    for name in ("kaibab", "gypsum"):
        h, v = to8(name)
        hh = np.where(v, h, np.nanmin(h))
        rows[name] = dolines(hh, ~v, 8.0)
        print(name, {k: (round(x, 3) if isinstance(x, float) else x) for k, x in rows[name].items()}, flush=True)
    return rows


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "measure"
    if what == "fetch":
        for n in ("kaibab", "gypsum"):
            print(fetch(n))
    else:
        measure()
