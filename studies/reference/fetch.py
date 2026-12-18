"""Fetch real-world elevation for the reference places and regrid it to a metric grid.

Source: Mapzen/Tilezen "terrarium" tiles on AWS (256 px PNG, Web Mercator XYZ),
height_m = R*256 + G + B/256 - 32768. Tiles are cached under out/reference/tiles/.

For each place in places.json this writes out/reference/<name>.npz with
  height  float32 metres, negative below sea level, row 0 = north, col 0 = west
  cell_m, lat0, lon0, zoom (plus native_res_m, supersample, width_km, height_km)
  sea_filled  bool, cells whose sea floor came from the coarse zoom-10/9 model or from
              interpolation across the coastal band (see FILL_ZOOMS below)
and a quick-look hillshade at out/reference/quicklook/<name>.png (sea blue, land by height).
Per-place statistics are collected in out/reference/summary.json.

Usage:  python studies/reference/fetch.py [name ...] [--workers 8]
"""

from __future__ import annotations

import argparse
import io
import json
import math
import os
import ssl
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
OUT = REPO / "out" / "reference"
TILES = OUT / "tiles"
QUICK = OUT / "quicklook"

URL = "https://s3.amazonaws.com/elevation-tiles-prod/terrarium/{z}/{x}/{y}.png"
USER_AGENT = "terrain-reference-fetch"
MAX_ZOOM = 15
M_PER_DEG_LON_EQ = 111320.0
M_PER_DEG_LAT = 110574.0
EQ_RES = 156543.03  # metres per pixel at zoom 0 on the equator (256 px tiles)


def ssl_context() -> ssl.SSLContext:
    bundle = Path.home() / ".ccr" / "ca-bundle.crt"
    cafile = os.environ.get("SSL_CERT_FILE") or (str(bundle) if bundle.exists() else None)
    return ssl.create_default_context(cafile=cafile)


CTX = ssl_context()


def choose_zoom(lat: float, cell_m: float) -> int:
    """Coarsest zoom whose ground resolution is at or finer than cell_m."""
    for z in range(MAX_ZOOM + 1):
        if EQ_RES * math.cos(math.radians(lat)) / 2**z <= cell_m:
            return z
    return MAX_ZOOM


def native_res(lat: float, z: int) -> float:
    return EQ_RES * math.cos(math.radians(lat)) / 2**z


# ---------------------------------------------------------------- tiles

class Stats:
    def __init__(self):
        self.fetched = 0
        self.cached = 0
        self.bytes = 0
        self.missing: list[tuple[int, int, int]] = []


def decode(data: bytes) -> np.ndarray:
    a = np.asarray(Image.open(io.BytesIO(data)).convert("RGB"), dtype=np.float64)
    if a.shape[:2] != (256, 256):
        raise ValueError(f"unexpected tile shape {a.shape}")
    return (a[..., 0] * 256.0 + a[..., 1] + a[..., 2] / 256.0 - 32768.0).astype(np.float32)


def get_tile(z: int, x: int, y: int, stats: Stats, retries: int = 6) -> np.ndarray | None:
    path = TILES / str(z) / str(x) / f"{y}.png"
    if path.exists():
        try:
            arr = decode(path.read_bytes())
            stats.cached += 1
            return arr
        except Exception:
            path.unlink()  # corrupt cache entry: refetch
    url = URL.format(z=z, x=x, y=y)
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    delay = 1.0
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(req, context=CTX, timeout=60) as r:
                data = r.read()
            arr = decode(data)
            path.parent.mkdir(parents=True, exist_ok=True)
            tmp = path.with_suffix(".part")
            tmp.write_bytes(data)
            tmp.replace(path)
            stats.fetched += 1
            stats.bytes += len(data)
            return arr
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):
                stats.missing.append((z, x, y))
                return None
            err = e
        except Exception as e:  # network, proxy, truncated PNG
            err = e
        if attempt == retries - 1:
            print(f"  tile {z}/{x}/{y} failed: {err}", file=sys.stderr)
            stats.missing.append((z, x, y))
            return None
        time.sleep(delay)
        delay *= 2
    return None


# ---------------------------------------------------------------- geometry

def merc_px(lon: np.ndarray, lat: np.ndarray, z: int) -> tuple[np.ndarray, np.ndarray]:
    """Global pixel coordinates at zoom z, as continuous indices of pixel centres."""
    n = 256 * 2**z
    px = (lon + 180.0) / 360.0 * n
    phi = np.radians(lat)
    py = (1.0 - np.arcsinh(np.tan(phi)) / math.pi) / 2.0 * n
    return px - 0.5, py - 0.5  # pixel i covers [i, i+1); its centre is i+0.5


def grid_lonlat(p: dict, ss: int):
    """Lon/lat of supersampled cell centres; row 0 north, col 0 west."""
    cell = float(p["cell_m"])
    nx = int(round(p["width_km"] * 1000 / cell))
    ny = int(round(p["height_km"] * 1000 / cell))
    sub = cell / ss
    # sub-sample centres measured from the grid centre, metres east / south
    xs = (np.arange(nx * ss) + 0.5) * sub - nx * cell / 2
    ys = (np.arange(ny * ss) + 0.5) * sub - ny * cell / 2
    lat0, lon0 = p["lat"], p["lon"]
    lon = lon0 + xs / (M_PER_DEG_LON_EQ * math.cos(math.radians(lat0)))
    lat = lat0 - ys / M_PER_DEG_LAT
    return nx, ny, lon, lat


def sample_zoom(px_fn, z: int, workers: int, stats: Stats):
    """Fetch the tiles covering the sample points at zoom z and sample them bilinearly."""
    px, py = px_fn(z)
    n = 2**z
    tx0 = max(int(math.floor((px.min() - 1) / 256)), 0)
    tx1 = min(int(math.floor((px.max() + 2) / 256)), n - 1)
    ty0 = max(int(math.floor((py.min() - 1) / 256)), 0)
    ty1 = min(int(math.floor((py.max() + 2) / 256)), n - 1)
    jobs = [(z, x, y) for y in range(ty0, ty1 + 1) for x in range(tx0, tx1 + 1)]
    with ThreadPoolExecutor(max_workers=workers) as ex:
        tiles = list(ex.map(lambda j: get_tile(*j, stats), jobs))
    mosaic = np.full(((ty1 - ty0 + 1) * 256, (tx1 - tx0 + 1) * 256), np.nan, np.float32)
    for (_, x, y), t in zip(jobs, tiles):
        if t is not None:
            r, c = (y - ty0) * 256, (x - tx0) * 256
            mosaic[r:r + 256, c:c + 256] = t
    # despike the raw mosaic: pits more than SPIKE_M below their 7x7 median (junk in the source)
    med = ndimage.median_filter(mosaic, size=7, mode="nearest")
    pits = (mosaic < -20) & (mosaic < med - SPIKE_M)
    mosaic = np.where(pits, med, mosaic)
    coords = np.stack([py - ty0 * 256, px - tx0 * 256])
    vals = ndimage.map_coordinates(mosaic, coords, order=1, mode="nearest", prefilter=False)
    return vals, len(jobs), int(pits.sum())


# Sea floor. In several regions (Japan, Norway, the US coasts) the source switches at higher
# zooms to land models that set the sea to ~0 m (flat zero plus 0.5-2 m blobs), while lower
# zooms still carry the coarse sea-floor model (ETOPO1 / regional relief, ~0.5-2 km true
# resolution). Where a place shows that flat-zero sea, near-zero water is replaced by the
# depth from zoom 10, or zoom 9 where zoom 10 is also flat. Real high-resolution bathymetry
# patches (clearly below sea level at the chosen zoom) are kept.
FILL_ZOOMS = (10, 9)
NEAR_ZERO_M = 1.0      # |h| below this, where the coarse model is sea, counts as "no data" water
BAND_ZERO_M = 0.5      # |h| below this, near the coarse sea, is the unfilled coastal band
BAND_MAX_M = 1500.0    # the coastal band reaches at most this far from coarse-filled sea
COARSE_SEA_M = -0.5    # the coarse model counts as sea below this
BLOB_MAX_M = 8.0      # isolated low flat patches in filled sea below this are artefacts
SPIKE_M = 150.0        # a sea cell this far below its local median is a spike


def laplace_fill(h: np.ndarray, unknown: np.ndarray) -> np.ndarray:
    """Replace h on `unknown` cells by the harmonic interpolation of the surrounding known cells."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve

    idx = -np.ones(h.shape, np.int64)
    cells = np.argwhere(unknown)
    idx[unknown] = np.arange(len(cells))
    rows, cols, vals = [], [], []
    b = np.zeros(len(cells))
    ny, nx = h.shape
    for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        ii, jj = cells[:, 0] + di, cells[:, 1] + dj
        ok = (ii >= 0) & (ii < ny) & (jj >= 0) & (jj < nx)
        k = np.arange(len(cells))[ok]
        ii, jj = ii[ok], jj[ok]
        rows.append(k); cols.append(k); vals.append(np.ones(len(k)))  # diagonal (degree)
        nb = idx[ii, jj]
        un = nb >= 0
        rows.append(k[un]); cols.append(nb[un]); vals.append(-np.ones(un.sum()))
        np.add.at(b, k[~un], h[ii[~un], jj[~un]])
    A = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                   shape=(len(cells), len(cells))).tocsr()
    out = h.copy()
    out[unknown] = spsolve(A, b)
    return out


def build(p: dict, workers: int, stats: Stats) -> dict:
    z = choose_zoom(p["lat"], p["cell_m"])
    res = native_res(p["lat"], z)
    ss = max(1, math.ceil(p["cell_m"] / res - 1e-9))  # 2 when native is finer than the cell
    if res < p["cell_m"]:
        ss = max(ss, 2)
    nx, ny, lon, lat = grid_lonlat(p, ss)
    LON, LAT = np.meshgrid(lon, lat)
    px_fn = lambda zz: merc_px(LON, LAT, zz)
    missing_before = len(stats.missing)
    fine, n_tiles, n_pits = sample_zoom(px_fn, z, workers, stats)

    coarse = np.full_like(fine, np.nan)
    for fz in FILL_ZOOMS:
        if fz >= z:
            continue  # the fill must come from a coarser zoom than the data itself
        c, n2, k = sample_zoom(px_fn, fz, workers, stats)
        n_tiles += n2
        n_pits += k
        coarse = np.where(np.isnan(coarse) & (c < COARSE_SEA_M), c, coarse)
    coarse_sea = ~np.isnan(coarse)

    # despike: the high-zoom tiles hold junk pits (seen down to -21 km) and one-pixel streaks
    # along tile edges. A value more than SPIKE_M deeper than the deepest coarse depth within
    # ~1 km is junk; it is replaced by the coarse depth, or by 0 where the coarse model is land.
    win = max(3, int(round(1000 / (p["cell_m"] / ss))) | 1)
    cref = ndimage.minimum_filter(np.nan_to_num(coarse, nan=0.0), size=win, mode="nearest")
    spikes = (fine < -20) & (fine < cref - SPIKE_M)
    fine = np.where(spikes, np.nan_to_num(coarse, nan=0.0), fine)
    flat_zero = (np.abs(fine) < 0.05) & coarse_sea
    use_fill = flat_zero.sum() > 0.01 * max(coarse_sea.sum(), 1)
    filled = np.zeros_like(fine, dtype=bool)
    if use_fill:
        filled = (np.abs(fine) < NEAR_ZERO_M) & coarse_sea
        fine = np.where(filled, coarse, fine)
    height = fine.reshape(ny, ss, nx, ss).mean(axis=(1, 3)).astype(np.float32)
    sea_filled = filled.reshape(ny, ss, nx, ss).any(axis=(1, 3))
    if sea_filled.any():
        # Within ~0.1-1 km of the coast the coarse model still reads above sea level (land
        # blurred out to sea), leaving a near-zero band between the coast and the filled sea
        # floor. Interpolate smoothly across that band.
        # limited in distance so that low ground inland (marsh, reclaimed land) is not drowned
        dist = ndimage.distance_transform_edt(~sea_filled) * p["cell_m"]
        zero = (np.abs(height) < BAND_ZERO_M) & ~sea_filled & (dist <= BAND_MAX_M)
        # Low flat "blobs" (source artefacts, 3-6 m high, smooth) standing alone in filled sea
        # are water too: a patch below BLOB_MAX_M whose surrounding ring is >= 90% filled sea.
        pos = (height > 0) & ~sea_filled
        plab, npos = ndimage.label(pos)
        if npos:
            ids = np.arange(1, npos + 1)
            pmax = ndimage.maximum(height, plab, ids)
            ring = ndimage.binary_dilation(pos) & ~pos
            rlab = ndimage.grey_dilation(plab, size=3) * ring
            ring_sea = ndimage.mean(sea_filled, rlab, ids)
            blob_ids = ids[(pmax < BLOB_MAX_M) & (ring_sea >= 0.9)]
            zero |= np.isin(plab, blob_ids)
        lab, _ = ndimage.label(zero | sea_filled)
        keep = np.isin(lab, np.unique(lab[sea_filled]))
        band = zero & keep
        if band.any():
            height = laplace_fill(height.astype(np.float64), band).astype(np.float32)
            height[band] = np.minimum(height[band], 0.0)
            sea_filled |= band
    n_spikes = int(spikes.sum()) + n_pits

    return dict(
        height=height, cell_m=np.float32(p["cell_m"]), lat0=np.float64(p["lat"]),
        lon0=np.float64(p["lon"]), zoom=np.int32(z), native_res_m=np.float32(res),
        supersample=np.int32(ss), width_km=np.float32(p["width_km"]),
        height_km=np.float32(p["height_km"]),
        sea_filled=sea_filled, n_spikes=n_spikes,
        n_tiles=n_tiles, n_missing=len(stats.missing) - missing_before,
    )


# ---------------------------------------------------------------- quick-look

def quicklook(h: np.ndarray, cell: float, path: Path) -> None:
    hh = np.nan_to_num(h, nan=0.0)
    gy, gx = np.gradient(hh, cell)
    # sun from the north-west, 45 degrees up; rows run south so north is -y
    az, alt = math.radians(315), math.radians(45)
    sx, sy, sz = math.sin(az) * math.cos(alt), math.cos(az) * math.cos(alt), math.sin(alt)
    nx_, ny_, nz_ = -gx, gy, np.ones_like(hh)  # surface normal with y pointing north
    norm = np.sqrt(nx_**2 + ny_**2 + 1.0)
    shade = np.clip((nx_ * sx + ny_ * sy + nz_ * sz) / norm, 0, 1)
    land = hh > 0
    top = max(float(hh.max()), 1.0)
    # land: hillshade tinted from green-grey (low) to light brown (high); sea: blue by depth
    t = np.clip(hh / top, 0, 1)
    base_land = np.stack([0.55 + 0.35 * t, 0.62 + 0.15 * t, 0.45 + 0.25 * t], -1)
    d = np.clip(-hh / max(float(-hh.min()), 1.0), 0, 1)
    base_sea = np.stack([0.35 - 0.25 * d, 0.55 - 0.3 * d, 0.85 - 0.25 * d], -1)
    base = np.where(land[..., None], base_land, base_sea)
    light = (0.35 + 0.65 * shade)[..., None]
    rgb = base * light
    rgb[np.isnan(h)] = (1.0, 0.0, 1.0)  # voids in magenta
    img = Image.fromarray((np.clip(rgb, 0, 1) * 255).astype(np.uint8))
    path.parent.mkdir(parents=True, exist_ok=True)
    img.save(path)


# ---------------------------------------------------------------- main

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("names", nargs="*", help="places to fetch (default: all)")
    ap.add_argument("--workers", type=int, default=8, help="concurrent downloads (max 8)")
    args = ap.parse_args(argv)
    workers = max(1, min(args.workers, 8))

    places = json.loads((HERE / "places.json").read_text())["places"]
    if args.names:
        unknown = set(args.names) - {p["name"] for p in places}
        if unknown:
            ap.error(f"unknown places: {sorted(unknown)}")
        places = [p for p in places if p["name"] in args.names]

    OUT.mkdir(parents=True, exist_ok=True)
    summary_path = OUT / "summary.json"
    summary = json.loads(summary_path.read_text()) if summary_path.exists() else {}
    t_all = time.time()
    total = Stats()
    failed = []
    for p in places:
        t0 = time.time()
        st = Stats()
        try:
            r = build(p, workers, st)
        except Exception as e:
            print(f"{p['name']}: FAILED {e}")
            failed.append(p["name"])
            continue
        h = r.pop("height")
        n_tiles, n_missing, n_spikes = r.pop("n_tiles"), r.pop("n_missing"), r.pop("n_spikes")
        np.savez_compressed(OUT / f"{p['name']}.npz", height=h, **r)
        quicklook(h, p["cell_m"], QUICK / f"{p['name']}.png")
        voids = int(np.isnan(h).sum())
        info = dict(
            shape=list(h.shape), zoom=int(r["zoom"]), native_res_m=round(float(r["native_res_m"]), 1),
            supersample=int(r["supersample"]), min_m=round(float(np.nanmin(h)), 1),
            max_m=round(float(np.nanmax(h)), 1),
            sea_filled_frac=round(float(r["sea_filled"].mean()), 3),
            exact_zero_frac=round(float((h == 0).mean()), 3), land_frac=round(float((h > 0).mean()), 3),
            tiles=n_tiles, tiles_missing=n_missing, spike_samples=n_spikes, void_cells=voids,
            downloaded_bytes=st.bytes, seconds=round(time.time() - t0, 1),
        )
        summary[p["name"]] = info
        print(f"{p['name']:24s} {info}")
        for k in ("fetched", "cached", "bytes"):
            setattr(total, k, getattr(total, k) + getattr(st, k))
        total.missing += st.missing
    summary_path.write_text(json.dumps(summary, indent=1))
    print(f"tiles fetched {total.fetched}, from cache {total.cached}, missing {len(total.missing)}, "
          f"downloaded {total.bytes / 1e6:.1f} MB, {time.time() - t_all:.0f} s")
    if failed:
        print("failed:", ", ".join(failed))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
