"""Fetch the real places of the fine-relief study at 8 m, and measure how fine their data truly is.

    python3 -m studies.relief.real [name ...]      ->  out/relief/real/<name>.npz, out/relief/real/<name>.png, real.csv

The fetcher is studies/reference/fetch.py (Mapzen terrarium tiles, cached under out/reference/tiles/). The source's native
resolution differs by country, so each place reports `native_m`: the shortest wavelength (m) at which its height spectrum
still follows the power law fitted between 64 and 512 m. Data resampled from a coarser model loses power quickly below its
own cell size, so a place sampled from 25 m data shows native_m near 50 m, a 10 m model near 20 m.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np

from studies.reference import fetch
from studies.relief.places import PLACES

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "relief" / "real"


def radial_spectrum(z, dx, nb=30):
    """Mean power in log-spaced wavenumber bins of a detrended, Hann-windowed square raster. Returns k (1/m), power."""
    ny, nx = z.shape
    yy, xx = np.mgrid[:ny, :nx]
    A = np.c_[xx.ravel(), yy.ravel(), np.ones(z.size)]
    z = z - (A @ np.linalg.lstsq(A, z.ravel(), rcond=None)[0]).reshape(z.shape)
    w = np.outer(np.hanning(ny), np.hanning(nx))
    P = np.abs(np.fft.rfft2(z * w)) ** 2
    ky = np.fft.fftfreq(ny, dx)[:, None]
    kx = np.fft.rfftfreq(nx, dx)[None, :]
    K = np.hypot(kx, ky)
    edges = np.logspace(np.log10(1 / (nx * dx / 2)), np.log10(0.5 / dx), nb + 1)
    kc = np.sqrt(edges[1:] * edges[:-1])
    idx = np.digitize(K.ravel(), edges) - 1
    ok = (idx >= 0) & (idx < nb)
    s = np.bincount(idx[ok], P.ravel()[ok], nb)
    n = np.bincount(idx[ok], minlength=nb)
    return kc, np.where(n > 0, s / np.maximum(n, 1), np.nan)


def native_m(h, dx):
    """Shortest wavelength still on the power law fitted between 64 and 512 m (falls more than 3 times below it)."""
    k, p = radial_spectrum(np.nan_to_num(h), dx)
    fit = (k >= 1 / 512) & (k <= 1 / 64) & np.isfinite(p)
    b, a = np.polyfit(np.log10(k[fit]), np.log10(p[fit]), 1)
    ratio = p / 10 ** (a + b * np.log10(k))
    short = (k > 1 / 64) & np.isfinite(ratio)
    below = np.where(short & (ratio < 1 / 3))[0]
    return float(1 / k[below[0]]) if below.size else float(2 * dx)


def load(name):
    d = np.load(OUT / f"{name}.npz")
    return d["h"].astype(np.float64), d["sea"]


def fetch_place(p, size_km=16.0, cell_m=8.0):
    q = dict(name=p["name"], lat=p["lat"], lon=p["lon"], width_km=size_km, height_km=size_km, cell_m=cell_m)
    r = fetch.build(q, 6, fetch.Stats())
    h = r["height"].astype(np.float32)
    sea = r["sea_filled"] | (h <= 0.0)
    # fjord water in the source is held at about 0 m; anything connected to the filled sea, or flat at 0 m, is sea
    return h, sea, r


def main(names):
    from sim import maps
    import matplotlib.pyplot as plt

    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for p in PLACES:
        if names and p["name"] not in names:
            continue
        h, sea, r = fetch_place(p)
        nat = native_m(np.where(sea, 0, h), 8.0)
        np.savez_compressed(OUT / f"{p['name']}.npz", h=h, sea=sea, zoom=r["zoom"], native_res_m=r["native_res_m"], native_m=nat)
        img = maps.relief(np.where(sea, np.minimum(h, -0.5), h), sea, 8.0, top=float(max(np.nanmax(h), 600)))
        plt.imsave(OUT / f"{p['name']}.png", img[::2, ::2])
        row = dict(name=p["name"], kind=p["kind"], role=p["role"], zoom=int(r["zoom"]), tile_res_m=round(float(r["native_res_m"]), 1),
                   native_m=round(nat), land=round(float((~sea).mean()), 2), top_m=round(float(np.nanmax(h))), voids=int(np.isnan(h).sum()))
        rows.append(row)
        print(row, flush=True)
    if rows:
        path = OUT / "real.csv"
        old = {}
        if path.exists():
            with open(path) as f:
                old = {r["name"]: r for r in csv.DictReader(f)}
        old.update({r["name"]: r for r in rows})
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, list(rows[0]))
            w.writeheader()
            w.writerows(old.values())


if __name__ == "__main__":
    main(sys.argv[1:])
