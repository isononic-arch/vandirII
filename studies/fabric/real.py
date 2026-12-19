"""Fetch the real rock walls of the rock-fabric study and put them on an 8 m grid.

    python3 -m studies.fabric.real [name ...]   ->  out/fabric/real/<name>.npz (h at 8 m, h2 at 2 m where fetched, src)

Kartverket (Norway, CC BY 4.0), USGS 3DEP (public domain) and NRCan HRDEM (Canada, OGL-Canada) are fetched at 2 m from their national 1 m models and
block-averaged to 8 m, so the 8 m grid holds true detail down to its own cell. New Zealand and Scotland come from the
terrarium tiles of studies/reference (LINZ 8 m DEM; EU-DEM 25 m) and are honest only above about 16 m and 50 m.
Downloads and rasters stay out of git (out/ is ignored).
"""

from __future__ import annotations

import io
import sys
import urllib.request
from pathlib import Path

import numpy as np

from studies.fabric.places import PLACES

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "fabric" / "real"

KV = ("https://wcs.geonorge.no/skwms1/wcs.hoyde-dtm-nhm-25833?service=WCS&request=GetCoverage&version=1.0.0"
      "&coverage=nhm_dtm_topo_25833&crs=EPSG:25833&bbox={x0},{y0},{x1},{y1}&width={n}&height={n}&format=GeoTIFF")
USGS = ("https://elevation.nationalmap.gov/arcgis/rest/services/3DEPElevation/ImageServer/exportImage?"
        "bbox={x0},{y0},{x1},{y1}&bboxSR={epsg}&imageSR={epsg}&size={n},{n}&format=tiff&pixelType=F32&noData=-9999"
        "&interpolation=RSP_BilinearInterpolation&f=image")


def _get(url):
    import tifffile
    for k in range(4):
        try:
            with urllib.request.urlopen(url, timeout=180) as r:
                return tifffile.imread(io.BytesIO(r.read())).astype(np.float32)
        except Exception as e:                      # noqa: BLE001 - retried, then raised
            err = e
    raise err


def fetch_metric(p, cell=2.0, piece_m=2000):
    """A square box of side p['km'] at `cell` m from a national WCS/ImageServer, in pieces of piece_m."""
    from pyproj import Transformer
    if p["src"] == "kv":
        epsg, tmpl = 25833, KV
    else:
        zone = int((p["lon"] + 180) // 6) + 1
        epsg, tmpl = 26900 + zone, USGS          # NAD83 / UTM zone
    t = Transformer.from_crs(4326, epsg, always_xy=True)
    cx, cy = t.transform(p["lon"], p["lat"])
    L = p["km"] * 1000.0
    x0, y1 = cx - L / 2, cy + L / 2
    m = int(L // piece_m)
    n = int(piece_m / cell)
    out = np.zeros((m * n, m * n), np.float32)
    for i in range(m):              # rows from the north
        for j in range(m):
            a = _get(tmpl.format(x0=x0 + j * piece_m, x1=x0 + (j + 1) * piece_m, y0=y1 - (i + 1) * piece_m,
                                 y1=y1 - i * piece_m, n=n, epsg=epsg))
            out[i * n:(i + 1) * n, j * n:(j + 1) * n] = a[:n, :n]
    out[out < -100] = np.nan
    return out, epsg


STAC = "https://datacube.services.geo.ca/stac/api/search?collections=hrdem-mosaic-1m&bbox={b}&limit=5"


def fetch_hrdem(p, cell=2.0):
    """Canada's HRDEM 1 m lidar terrain model (Natural Resources Canada, Open Government Licence - Canada), read as a
    window of its cloud GeoTIFF mosaic (EPSG:3979) found through the STAC catalogue, averaged to `cell` m."""
    import json as _json
    import rasterio
    from pyproj import Transformer
    from rasterio.enums import Resampling
    from rasterio.windows import from_bounds
    d = 0.03
    b = f"{p['lon'] - d},{p['lat'] - d},{p['lon'] + d},{p['lat'] + d}"
    with urllib.request.urlopen(STAC.format(b=b), timeout=60) as r:
        feats = _json.load(r)["features"]
    t = Transformer.from_crs(4326, 3979, always_xy=True)
    cx, cy = t.transform(p["lon"], p["lat"])
    L = p["km"] * 1000.0
    n = int(L / cell)
    for f in feats:
        with rasterio.open(f["assets"]["dtm"]["href"]) as src:
            win = from_bounds(cx - L / 2, cy - L / 2, cx + L / 2, cy + L / 2, src.transform)
            a = src.read(1, window=win, out_shape=(n, n), resampling=Resampling.average, boundless=True, fill_value=-9999).astype(np.float32)
        a[a < -100] = np.nan
        if np.isfinite(a).mean() > 0.5:                  # the sea is nodata in this model
            return a, 3979
    raise RuntimeError(f"HRDEM: no tile covers {p['name']}")


SRSP = "https://srsp-open-data.s3.eu-west-2.amazonaws.com/lidar/outer-hebrides/2019/dtm/50cm/27700/gridded/{t}_50CM_DTM_OUTERHEBRIDES2019.tif"


def fetch_srsp(p, cell=2.0):
    """Scotland's Outer Hebrides lidar (2019, 50 cm terrain model, Scottish Remote Sensing Portal, Open Government
    Licence), one 5 km Ordnance Survey quarter-square named in p['os'], a box of p['km'] round p['os_xy'] (EPSG:27700)."""
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.windows import from_bounds
    cx, cy = p["os_xy"]
    L = p["km"] * 1000.0
    n = int(L / cell)
    with rasterio.open(SRSP.format(t=p["os"])) as src:
        win = from_bounds(cx - L / 2, cy - L / 2, cx + L / 2, cy + L / 2, src.transform)
        a = src.read(1, window=win, out_shape=(n, n), resampling=Resampling.average, boundless=True, fill_value=-9999).astype(np.float32)
    a[a < -100] = np.nan
    return a, 27700


IGN = ("https://servicios.idee.es/wcs-inspire/mdt?service=WCS&request=GetCoverage&version=2.0.1&coverageId=Elevacion4258_5"
       "&subset=Lat({la0},{la1})&subset=Long({lo0},{lo1})&format=image/tiff")


def fetch_ign(p, cell=8.0):
    """Spain's national terrain model at 5 m (IGN, MDT05, CC BY 4.0, WCS at servicios.idee.es; whole metres), read in
    latitude and longitude and resampled (area mean, then bilinear) to `cell` m on a local square grid."""
    L = p["km"] * 1000.0
    dlat = L / 2 / 110540.0
    dlon = L / 2 / (111320.0 * np.cos(np.radians(p["lat"])))
    la0, la1, lo0, lo1 = p["lat"] - dlat * 1.05, p["lat"] + dlat * 1.05, p["lon"] - dlon * 1.05, p["lon"] + dlon * 1.05
    a = _get(IGN.format(la0=la0, la1=la1, lo0=lo0, lo1=lo1)).astype(np.float32)
    ny, nx = a.shape
    n = int(L / cell)
    t = (np.arange(n) + 0.5) * cell - L / 2
    lat = p["lat"] - t / 110540.0
    lon = p["lon"] + t / (111320.0 * np.cos(np.radians(p["lat"])))
    rows = (la1 - lat) / (la1 - la0) * ny - 0.5
    cols = (lon - lo0) / (lo1 - lo0) * nx - 0.5
    RR, CC = np.meshgrid(rows, cols, indexing="ij")
    from scipy import ndimage as _ndi
    a = _ndi.uniform_filter(a, max(1, int(round(cell / 5.0))))
    return _ndi.map_coordinates(a, [RR, CC], order=1, mode="nearest")


def block_mean(a, f):
    ny, nx = (a.shape[0] // f) * f, (a.shape[1] // f) * f
    return np.nanmean(a[:ny, :nx].reshape(ny // f, f, nx // f, f), axis=(1, 3))


def fetch(p):
    if p["src"] == "ign":
        h = fetch_ign(p)
        sea = h <= 0.5
        return dict(h=h.astype(np.float32), sea=sea, src="ign", cell_src=5.0)
    if p["src"] in ("kv", "usgs", "hrdem", "srsp"):
        h2, epsg = {"hrdem": fetch_hrdem, "srsp": fetch_srsp}.get(p["src"], fetch_metric)(p)
        h = block_mean(h2, 4)
        sea = ~np.isfinite(h) | (h <= 0.5)
        h = np.where(np.isfinite(h), h, 0.0)
        return dict(h=h.astype(np.float32), sea=sea, h2=np.nan_to_num(h2).astype(np.float32), src=p["src"], epsg=epsg, cell_src=2.0)
    from studies.relief.real import fetch_place
    h, sea, r = fetch_place(dict(name=p["name"], lat=p["lat"], lon=p["lon"]), size_km=p["km"], cell_m=8.0)
    return dict(h=h, sea=sea, src="tz", zoom=r["zoom"], cell_src=float(r["native_res_m"]))


def load(name):
    d = np.load(OUT / f"{name}.npz")
    return d["h"].astype(np.float64), d["sea"]


def main(names):
    OUT.mkdir(parents=True, exist_ok=True)
    for p in PLACES:
        if names and p["name"] not in names:
            continue
        f = OUT / f"{p['name']}.npz"
        if f.exists():
            continue
        r = fetch(p)
        np.savez_compressed(f, **r)
        h = r["h"]
        print(f"{p['name']}: {h.shape} {np.nanmin(h):.0f}..{np.nanmax(h):.0f} m, sea {r['sea'].mean():.0%}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
