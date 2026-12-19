"""Relief band by band on gentle scoured ground, ours against real lidar (PROPOSAL work).

    python3 -m studies.scoured.bands TILE.npz cx,cy km      ours (8 m) beside Lewis, south-east Lewis, the Vidda (2 m and 8 m)

For a square: the ground minus its Gaussian of sigma 100 m (the part under about 300 m), Hann-windowed; for each octave
band of wavelength, the rms relief (m, Parseval, corrected for the window) and the anisotropy (power in the strongest
15-degree sector of wave direction over the mean sector: 1 = no grain, 2 = a clear grain), with the compass bearing of
the crests in that sector. Bands under 16 m cannot exist on an 8 m grid.

    python3 -m studies.scoured.bands ledges TILE.npz cx,cy km crest_deg

ledges: profiles across the grain (40 lines, 1.5 km long); a ledge is a rise or fall of 0.8 m or more within 6 m (one
cell at 8 m), after removing the 100 m trend. Reported: the median spacing between ledges and their median height.
"""

from __future__ import annotations

import json
import sys

import numpy as np
from scipy import ndimage as ndi

BANDS = [(8, 16), (16, 32), (32, 64), (64, 128), (128, 256)]


def bands(z, dx):
    n = min(z.shape)
    z = z[:n, :n].astype(float)
    z = z - ndi.gaussian_filter(z, 100 / dx)
    w = np.hanning(n)
    zw = z * w[:, None] * w[None, :]
    F = np.fft.fftshift(np.fft.fft2(zw))
    P = np.abs(F) ** 2 / (n * n) ** 2 / (w ** 2).mean() ** 2         # Parseval: sum(P) = mean(z^2)
    k = np.fft.fftshift(np.fft.fftfreq(n, dx))
    KX, KY = np.meshgrid(k, k)
    kr = np.hypot(KX, KY)
    ang = np.degrees(np.arctan2(KY, KX)) % 180          # wave vector angle from east, y south
    out = {}
    for lo, hi in BANDS:
        if lo < 2 * dx:
            continue
        b = (kr >= 1 / hi) & (kr < 1 / lo)
        sec = np.array([P[b & (ang >= a) & (ang < a + 15)].sum() for a in range(0, 180, 15)])
        a = int(np.argmax(sec)) * 15 + 7.5
        # wave vector at angle a (east, south) -> its compass bearing is (90 + a) % 180; crests run across it
        crest = ((90 + a) + 90) % 180
        out[f"{lo}-{hi}"] = dict(rms_m=round(float(np.sqrt(P[b].sum())), 3), aniso=round(float(sec.max() / sec.mean()), 2),
                                 crest_deg=round(crest))
    return out


def ledges(z, dx, crest_deg, step_min=0.8, run_m=1500.0):
    b = np.radians((crest_deg + 90) % 180)
    ux, uy = np.sin(b), -np.cos(b)                       # compass bearing -> (east, south)
    n = z.shape[0]
    c = n / 2
    zz = z - ndi.gaussian_filter(z, 50 / dx)
    t = np.arange(-run_m / 2, run_m / 2, dx)
    sp, hs = [], []
    k = max(int(6 / dx), 1)
    for off in np.linspace(-run_m / 3, run_m / 3, 40):
        p = ndi.map_coordinates(zz, [c + (t * uy + off * ux) / dx, c + (t * ux - off * uy) / dx], order=1)
        d = p[k:] - p[:-k]
        st = np.abs(d) >= step_min
        lab, m = ndi.label(st)
        if m < 2:
            continue
        pos = np.array(ndi.center_of_mass(st, lab, range(1, m + 1)))[:, 0] * dx
        sp += list(np.diff(pos))
        hs += list(ndi.maximum(np.abs(d), lab, range(1, m + 1)))
    if not sp:
        return dict(n=0)
    return dict(n=len(sp), spacing_med_m=round(float(np.median(sp))), height_med_m=round(float(np.median(hs)), 2))


def main(args):
    if args[0] == "ledges":
        d = np.load(args[1])
        dx = float(d["dx"])
        cx, cy = (float(v) for v in args[2].split(","))
        n = int(float(args[3]) * 1000 / dx)
        c = int((cx * 1000 - float(d["x0"])) / dx)
        r = int((cy * 1000 - float(d["z0"])) / dx)
        out = ledges(d["h"][r - n // 2:r + n // 2, c - n // 2:c + n // 2].astype(float), dx, float(args[4]))
        print(out)
        return out
    from studies.scoured.real import OUT
    path, (cx, cy), km = args[0], (float(v) for v in args[1].split(",")), float(args[2])
    d = np.load(path)
    dx = float(d["dx"])
    n = int(km * 1000 / dx)
    c = int((cx * 1000 - float(d["x0"])) / dx) - n // 2
    r = int((cy * 1000 - float(d["z0"])) / dx) - n // 2
    rows = {"ours": bands(np.where(d["lake"], d["surf"], d["h"])[r:r + n, c:c + n], dx)}
    if "h_before_scoured" in d.files:
        rows["ours before"] = bands(d["h_before_scoured"][r:r + n, c:c + n], dx)
    for name in ("lewis", "erisort", "vidda"):
        e = np.load(OUT / f"{name}.npz")
        for key, ddx in (("h2", 2.0), ("h", 8.0)):
            z = e[key].astype(float)
            m = int(km * 1000 / ddx)
            o = (z.shape[0] - m) // 2
            rows[f"{name} {ddx:g} m"] = bands(z[o:o + m, o:o + m], ddx)
    for k, v in rows.items():
        print(k.ljust(16), "  ".join(f"{b}: {x['rms_m']:.2f} m x{x['aniso']:.1f} @{x['crest_deg']}" for b, x in v.items()))
    return rows


if __name__ == "__main__":
    main(sys.argv[1:])
