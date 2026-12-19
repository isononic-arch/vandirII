"""The numbers the rock-fabric study is judged by, the same code for real walls and for our 8 m ground.

    python3 -m studies.fabric.measure real            -> out/fabric/real_numbers.json (and a table on screen)
    python3 -m studies.fabric.measure TILE.npz [box]  -> the same numbers for a tile (box: x0,x1,y0,y1 world km)

Wall cells are land steeper than 30 degrees at 8 m.
- spectrum: wall relief between 16 and 256 m. Windows of 512 m that are at least 60 % wall; each loses its mean
  plane, is Hann-windowed and transformed; the radial power is averaged over windows. Reported: the log-log slope
  of power against wavenumber between 16 and 256 m wavelength, and the level (rms relief, m) in that band.
- sharpness: the share of wall cells within 16 m of a break of slope larger than 15 degrees (the North session's
  definition, sim/iceforms.sharpness on branch claude/m3-north, copied so both read alike).
- steep48: the steepest 48 m of wall, as the 95th percentile over wall cells of the slope over a 48 m run down the
  fall line (6 cells at 8 m), and the North session's trough-section version where a trough exists.
- ledges: along fall lines on walls, benches (runs of at least 16 m under 25 degrees between steeper ground):
  their spacing down the wall and the height of the step above each.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "fabric"
DX = 8.0


def slope_deg(h, dx=DX):
    gy, gx = np.gradient(h, dx)
    return np.degrees(np.arctan(np.hypot(gx, gy)))


def sharpness(h, sea, dx=DX, wall_deg=30.0, break_deg=15.0, r_m=16.0):
    s = slope_deg(np.where(sea, 0, h), dx)
    n = int(2 * r_m / dx) + 1
    brk = (ndi.maximum_filter(s, n) - ndi.minimum_filter(s, n)) > break_deg
    wall = (s > wall_deg) & ~sea
    return float(brk[wall].mean()) if wall.any() else float("nan")


def wall_spectrum(h, sea, dx=DX, win_m=512.0, min_wall=0.6, mask=None):
    """Mean radial power of wall windows. Returns (k, P, n_windows)."""
    s = slope_deg(np.where(sea, 0, h), dx)
    wall = (s > 30) & ~sea
    if mask is not None:
        wall &= mask
    n = int(win_m / dx)
    step = n // 2
    yy, xx = np.mgrid[:n, :n]
    A = np.c_[xx.ravel(), yy.ravel(), np.ones(n * n)]
    w = np.outer(np.hanning(n), np.hanning(n))
    ky = np.fft.fftfreq(n, dx)[:, None]
    kx = np.fft.rfftfreq(n, dx)[None, :]
    K = np.hypot(kx, ky)
    edges = np.logspace(np.log10(1 / 512), np.log10(1 / 16), 13)
    idx = np.digitize(K.ravel(), edges) - 1
    ok = (idx >= 0) & (idx < 12)
    acc = np.zeros(12)
    cnt = 0
    for i in range(0, h.shape[0] - n + 1, step):
        for j in range(0, h.shape[1] - n + 1, step):
            if wall[i:i + n, j:j + n].mean() < min_wall or sea[i:i + n, j:j + n].any():
                continue
            z = h[i:i + n, j:j + n].astype(float)
            z = z - (A @ np.linalg.lstsq(A, z.ravel(), rcond=None)[0]).reshape(n, n)
            P = np.abs(np.fft.rfft2(z * w)) ** 2
            acc += np.bincount(idx[ok], P.ravel()[ok], 12) / np.maximum(np.bincount(idx[ok], minlength=12), 1)
            cnt += 1
    kc = np.sqrt(edges[1:] * edges[:-1])
    return kc, (acc / cnt if cnt else np.full(12, np.nan)), cnt


def spectrum_numbers(k, P, n, dx=DX, win_m=512.0):
    if not n:
        return dict(spec_slope=np.nan, band_rms_m=np.nan, windows=0)
    band = (k >= 1 / 256) & (k <= 1 / 16)
    b = np.polyfit(np.log10(k[band]), np.log10(P[band]), 1)[0]
    # rms of the band from the per-bin mean power: scale by the Hann window's power loss and the FFT norm
    N = int(win_m / dx)
    norm = (N * N) ** 2 * np.mean(np.outer(np.hanning(N), np.hanning(N)) ** 2)
    ky = np.fft.fftfreq(N, dx)[:, None]
    kx = np.fft.rfftfreq(N, dx)[None, :]
    K = np.hypot(kx, ky)
    edges = np.logspace(np.log10(1 / 512), np.log10(1 / 16), 13)
    nb = np.bincount(np.clip(np.digitize(K.ravel(), edges) - 1, -1, 12) + 1, minlength=14)[1:13]
    var = 2 * np.sum((P * nb)[band]) / norm                        # rfft holds half the plane
    return dict(spec_slope=round(float(b), 2), band_rms_m=round(float(np.sqrt(var)), 2), windows=int(n))


def steep48(h, sea, dx=DX, run_m=48.0, pct=95):
    """Slope over a run of run_m down the fall line from each wall cell, the pct-th percentile over wall cells."""
    s = slope_deg(np.where(sea, 0, h), dx)
    hs = ndi.gaussian_filter(h, 1.0)
    gy, gx = np.gradient(hs, dx)
    g = np.hypot(gx, gy) + 1e-9
    r = run_m / 2
    yy, xx = np.mgrid[:h.shape[0], :h.shape[1]].astype(float)
    up = ndi.map_coordinates(h, [yy + gy / g * r / dx, xx + gx / g * r / dx], order=1, mode="nearest")
    dn = ndi.map_coordinates(h, [yy - gy / g * r / dx, xx - gx / g * r / dx], order=1, mode="nearest")
    a = np.degrees(np.arctan((up - dn) / run_m))
    wall = (s > 30) & ~sea
    m = ndi.binary_erosion(~sea, iterations=4) & wall
    return float(np.percentile(a[m], pct)) if m.sum() > 50 else float("nan")


def ledges(h, sea, dx=DX, bench_deg=25.0, min_bench_m=16.0, wall_deg=35.0, n_lines=400, seed=0):
    """Walk down the fall line from random high wall cells; record benches between steeper ground.
    Returns median spacing (m along the descent, vertical) and median step height above a bench (m)."""
    s = slope_deg(np.where(sea, 0, h), dx)
    hs = ndi.gaussian_filter(h, 2.0)
    gy, gx = np.gradient(hs, dx)
    g = np.hypot(gx, gy) + 1e-9
    rng = np.random.default_rng(seed)
    cand = np.argwhere((s > wall_deg) & ~sea & ndi.binary_erosion(np.ones_like(sea), iterations=8))
    if len(cand) == 0:
        return dict(ledge_spacing_m=np.nan, ledge_step_m=np.nan, ledges_per_100m=np.nan)
    gaps, steps, per = [], [], []
    for (i, j) in cand[rng.choice(len(cand), min(n_lines, len(cand)), replace=False)]:
        y, x = float(i), float(j)
        prof = []
        for _ in range(400):
            iy, ix = int(round(y)), int(round(x))
            if not (0 <= iy < h.shape[0] and 0 <= ix < h.shape[1]) or sea[iy, ix]:
                break
            prof.append(ndi.map_coordinates(h, [[y], [x]], order=1)[0])
            y -= gy[iy, ix] / g[iy, ix] * 0.5
            x -= gx[iy, ix] / g[iy, ix] * 0.5
        prof = np.array(prof)
        if len(prof) < 40:
            continue
        # slope along the profile over 8 m (2 half-cell steps = 8 m)
        d = (prof[:-2] - prof[2:]) / dx
        ang = np.degrees(np.arctan(d))
        flat = ang < bench_deg
        lab, nlab = ndi.label(flat)
        if nlab == 0:
            continue
        sizes = ndi.sum(flat, lab, np.arange(1, nlab + 1)) * dx / 2
        steep_between = []
        zb = []
        for k in range(1, nlab + 1):
            if sizes[k - 1] < min_bench_m:
                continue
            ii = np.where(lab == k)[0]
            zb.append(prof[ii[0]])
        zb = np.array(zb)
        drop = prof[0] - prof[-1]
        if drop < 100:
            continue
        per.append(len(zb) / drop * 100)
        if len(zb) >= 2:
            gaps.extend(-np.diff(zb))
        # step above a bench: the rise from the bench to the next bench up (or the start)
        if len(zb) >= 1:
            steps.extend(-np.diff(np.r_[prof[0], zb]))
    gaps = np.array(gaps)
    steps = np.array(steps)
    return dict(ledge_spacing_m=round(float(np.median(gaps)), 1) if len(gaps) else np.nan,
                ledge_step_m=round(float(np.median(steps)), 1) if len(steps) else np.nan,
                ledges_per_100m=round(float(np.mean(per)), 2) if per else np.nan)


def measure(h, sea, dx=DX, mask=None):
    k, P, n = wall_spectrum(h, sea, dx, mask=mask)
    res = spectrum_numbers(k, P, n, dx)
    hh, ss = h, sea
    if mask is not None:
        ss = sea | ~mask
    s = slope_deg(np.where(sea, 0, h), dx)
    res.update(sharp=round(sharpness(hh, ss, dx), 3), steep48_p95=round(steep48(hh, ss, dx), 1),
               wall_share=round(float(((s > 30) & ~ss).mean()), 3), median_wall_deg=round(float(np.median(s[(s > 30) & ~ss])), 1))
    res.update(ledges(hh, ss, dx))
    res["_P"] = [float(x) for x in P]
    res["_k"] = [float(x) for x in k]
    return res


def main(args):
    if args and args[0] == "real":
        from studies.fabric.places import PLACES
        from studies.fabric.real import load, OUT as ROUT
        rows = {}
        for p in PLACES:
            if not (ROUT / f"{p['name']}.npz").exists():
                continue
            h, sea = load(p["name"])
            r = measure(h, sea)
            r.update(rock=p["rock"], kind=p["kind"], src=p["src"])
            rows[p["name"]] = r
            print(p["name"], {k: v for k, v in r.items() if not k.startswith("_")}, flush=True)
        OUT.mkdir(parents=True, exist_ok=True)
        (OUT / "real_numbers.json").write_text(json.dumps(rows, indent=1))
        return
    d = np.load(args[0])
    h = d["h"].astype(float)
    sea = d["ocean"].astype(bool)
    mask = None
    if len(args) > 1:
        x0, x1, y0, y1 = [float(v) * 1000 for v in args[1].split(",")]
        dx = float(d["dx"])
        xc = float(d["x0"]) + (np.arange(h.shape[1]) + 0.5) * dx
        zc = float(d["z0"]) + (np.arange(h.shape[0]) + 0.5) * dx
        mask = ((zc[:, None] >= y0) & (zc[:, None] < y1) & (xc[None, :] >= x0) & (xc[None, :] < x1))
    r = measure(h, sea, float(d["dx"]), mask)
    print({k: v for k, v in r.items() if not k.startswith("_")})


if __name__ == "__main__":
    main(sys.argv[1:])


BANDS = [(16, 32), (32, 64), (64, 128), (128, 256)]


def band_power(h, sea, dx=DX, mask=None):
    """Mean wall power in four octave bands of wavelength (m), from the same windows as wall_spectrum."""
    k, P, n = wall_spectrum(h, sea, dx, mask=mask)
    out = {}
    for a, b in BANDS:
        m = (1 / k >= a) & (1 / k < b)
        out[f"{a}-{b}"] = float(np.mean(P[m])) if n else float("nan")
    return out


def couloirs(h, sea, dx=DX, n_lines=300, length_m=2000.0, smooth_m=150.0, min_depth=5.0, wall_deg=35.0, seed=1):
    """Traverses along the contour of the wall smoothed over smooth_m, starting at random steep cells: couloirs are the
    low points between two buttresses, deeper than min_depth below the lower buttress. Returns the spacings (m) and
    depths (m, below the lower of the two buttresses beside) of all couloirs found."""
    hs = ndi.gaussian_filter(np.where(sea, 0, h), smooth_m / dx / 2)
    gy, gx = np.gradient(hs, dx)
    g = np.hypot(gx, gy) + 1e-9
    tx, ty = -gy / g, gx / g                      # along the contour (cols, rows)
    s = np.degrees(np.arctan(g))
    rng = np.random.default_rng(seed)
    inner = np.zeros(h.shape, bool)
    b = int(400 / dx)
    inner[b:-b, b:-b] = True
    cand = np.argwhere((s > wall_deg) & ~sea & inner)
    sp, dp = [], []
    if not len(cand):
        return np.array(sp), np.array(dp)
    step = dx / 2
    for (i, j) in cand[rng.choice(len(cand), min(n_lines, len(cand)), replace=False)]:
        y, x = float(i), float(j)
        prof, z0 = [], hs[i, j]
        for _ in range(int(length_m / step)):
            iy, ix = int(round(y)), int(round(x))
            if not (0 <= iy < h.shape[0] and 0 <= ix < h.shape[1]) or sea[iy, ix] or s[iy, ix] < 25:
                break
            # stay on the smoothed contour: step along it, then pull back to height z0 down the gradient
            y += ty[iy, ix] * step / dx
            x += tx[iy, ix] * step / dx
            iy, ix = int(round(y)), int(round(x))
            if not (0 <= iy < h.shape[0] and 0 <= ix < h.shape[1]):
                break
            dz = hs[iy, ix] - z0
            y -= gy[iy, ix] / g[iy, ix] ** 2 * dz / dx
            x -= gx[iy, ix] / g[iy, ix] ** 2 * dz / dx
            prof.append(ndi.map_coordinates(h, [[y], [x]], order=1)[0])
        prof = np.array(prof)
        if len(prof) * step < 400:
            continue
        # buttresses: maxima over 24 m; couloirs: minima between two buttresses
        r = max(1, int(12 / step))
        mx = np.where(prof == ndi.maximum_filter1d(prof, 2 * r + 1))[0]
        last = None
        for a_, b_ in zip(mx[:-1], mx[1:]):
            if b_ - a_ < 2:
                continue
            k = a_ + int(np.argmin(prof[a_:b_ + 1]))
            d = min(prof[a_], prof[b_]) - prof[k]
            if d >= min_depth:
                dp.append(d)
                if last is not None:
                    sp.append((k - last) * step)
                last = k
    return np.array(sp), np.array(dp)


def knobs(h, sea, lake=None, dx=DX, win_m=150.0, trend_m=600.0, max_deg=8.0, min_area_km2=1.0):
    """Knock-and-lochan relief that sees knobs, not long waves (the lead's measure): on gentle land (slope under max_deg
    over 250 m), the relief inside a win_m window after taking out the trend_m trend (rms, m), and the count of closed
    tops per km2 (cells highest within win_m, standing 3 m or more above the lowest point of that window)."""
    land = ~sea if lake is None else ~sea & ~lake
    z = np.where(sea, 0, h).astype(float)
    zs = ndi.gaussian_filter(z, 250 / dx)
    gy, gx = np.gradient(zs, dx)
    gentle = land & (np.degrees(np.arctan(np.hypot(gx, gy))) < max_deg)
    gentle &= ndi.binary_erosion(gentle, iterations=int(win_m / dx))
    area = gentle.sum() * dx * dx / 1e6
    if area < min_area_km2:
        return dict(area_km2=round(float(area), 2))
    d = z - ndi.gaussian_filter(z, trend_m / dx / 2)
    n = int(win_m / dx) | 1
    loc = ndi.maximum_filter(d, n) - ndi.minimum_filter(d, n)
    tops = (z == ndi.maximum_filter(z, n)) & ((z - ndi.minimum_filter(z, n)) >= 3.0) & gentle
    hp = z - ndi.gaussian_filter(z, 50 / dx)            # knob-scale relief (under about 300 m), free of local tilt
    return dict(area_km2=round(float(area), 2), knob_rms_m=round(float(d[gentle].std()), 2), knob_hp_m=round(float(hp[gentle].std()), 2),
                relief_150_m=round(float(np.median(loc[gentle])), 2), tops_per_km2=round(float(tops.sum() / area), 1))


def ribs_measure(h2, sea2, dx=2.0, win_m=512.0, band=(8.0, 80.0), max_deg=12.0):
    """Low rock ribs on scoured gentle ground, from fine (2 m) data: in windows of win_m on gentle land, the band-passed
    relief (between band metres) gives rib height (rms, and the 90th percentile of crest-to-trough over 30 m); its 2D
    spectrum gives the dominant spacing (peak of power x wavenumber in the band), the grain (direction of the crests)
    and the anisotropy (power across the grain over power along it)."""
    z = np.where(sea2, np.nan, h2).astype(float)
    land = np.isfinite(z)
    zf = np.where(land, z, np.nanmedian(z))
    zs = ndi.gaussian_filter(zf, 60 / dx)
    gy, gx = np.gradient(zs, dx)
    gentle = land & (np.degrees(np.arctan(np.hypot(gx, gy))) < max_deg)
    hb = ndi.gaussian_filter(zf, 1.0) - ndi.gaussian_filter(zf, band[1] / 2.5 / dx)
    n = int(win_m / dx)
    ky = np.fft.fftfreq(n, dx)[:, None]
    kx = np.fft.fftfreq(n, dx)[None, :]
    K = np.hypot(kx, ky)
    ang = np.degrees(np.arctan2(ky, kx)) % 180                       # direction of the wave vector (across the crests)
    inb = (K >= 1 / band[1]) & (K <= 1 / band[0])
    w = np.outer(np.hanning(n), np.hanning(n))
    rows = []
    for i in range(0, z.shape[0] - n + 1, n // 2):
        for j in range(0, z.shape[1] - n + 1, n // 2):
            g = gentle[i:i + n, j:j + n]
            if g.mean() < 0.8:
                continue
            a = hb[i:i + n, j:j + n]
            P = np.abs(np.fft.fft2((a - a.mean()) * w)) ** 2
            # spacing: wavelength of the peak of power x k in the band
            kb = np.logspace(np.log10(1 / band[1]), np.log10(1 / band[0]), 16)
            idx = np.digitize(K, kb)
            pk = np.array([(P * K)[idx == q].mean() if (idx == q).any() else 0 for q in range(1, 16)])
            kc = np.sqrt(kb[1:] * kb[:-1])
            spacing = 1 / kc[int(np.argmax(pk))]
            # grain: direction bins of in-band power
            ab = np.linspace(0, 180, 19)
            pa = np.array([P[inb & (ang >= ab[q]) & (ang < ab[q + 1])].sum() for q in range(18)])
            q = int(np.argmax(pa))
            across = 0.5 * (ab[q] + ab[q + 1])
            perp = pa[(q + 9) % 18]
            rows.append(dict(spacing_m=spacing, rms_m=float(a[g].std()),
                             relief_p90_m=float(np.percentile((ndi.maximum_filter(a, int(30 / dx)) - ndi.minimum_filter(a, int(30 / dx)))[g], 90)),
                             crest_az_deg=float((90 - across + 90) % 180), aniso=float(pa[q] / max(perp, 1e-9))))
    if not rows:
        return dict(windows=0)
    f = lambda k: round(float(np.median([r[k] for r in rows])), 2)
    return dict(windows=len(rows), spacing_m=f("spacing_m"), rms_m=f("rms_m"), relief30_p90_m=f("relief_p90_m"),
                crest_az_deg=f("crest_az_deg"), aniso=f("aniso"))


def rib_crests(h2, sea2, crest_az_deg, dx=2.0, band=(4.0, 40.0), max_deg=12.0, prom=0.5, n_lines=300, seed=3):
    """Rib spacing and height by counting crests: profiles across the grain (perpendicular to crest_az_deg, the crests'
    compass direction) on gentle land, through the relief band-passed between band metres; a crest stands at least prom
    above the lower of the troughs on either side. Returns median and quartiles of spacing and height (m)."""
    from scipy.signal import find_peaks
    z = np.where(sea2 | ~np.isfinite(h2), np.nan, h2).astype(float)
    land = np.isfinite(z)
    zf = np.where(land, z, np.nanmedian(z))
    hb = ndi.gaussian_filter(zf, band[0] / 4 / dx) - ndi.gaussian_filter(zf, band[1] / 2.5 / dx)
    zs = ndi.gaussian_filter(zf, 60 / dx)
    gy, gx = np.gradient(zs, dx)
    gentle = land & (np.degrees(np.arctan(np.hypot(gx, gy))) < max_deg)
    a = np.deg2rad(crest_az_deg)
    ux, uy = np.cos(a), np.sin(a)                     # across the crests (compass: crest along (sin a, -cos a))
    rng = np.random.default_rng(seed)
    L = int(400 / dx)
    sp, ht = [], []
    cand = np.argwhere(gentle[L:-L, L:-L]) + L
    for (i, j) in cand[rng.choice(len(cand), min(n_lines, len(cand)), replace=False)]:
        t = np.arange(-L, L)
        rr, cc = i - t * uy, j + t * ux
        prof = ndi.map_coordinates(hb, [rr, cc], order=1)
        ok = ndi.map_coordinates(gentle.astype(float), [rr, cc], order=0) > 0.5
        if ok.mean() < 0.9:
            continue
        pk, pr = find_peaks(prof, prominence=prom)
        if len(pk) >= 2:
            sp.extend(np.diff(pk) * dx)
            ht.extend(pr["prominences"])
    sp, ht = np.array(sp), np.array(ht)
    if not len(sp):
        return dict(crests=0)
    q = lambda a: [round(float(x), 1) for x in np.percentile(a, [25, 50, 75])]
    return dict(crests=int(len(ht)), spacing_m_q=q(sp), height_m_q=q(ht))
