"""Does the 8 m detail hang on the 64 m valley skeleton? (PROPOSAL, iteration 7; the lead's review of tile 1)

Three measures, the same code for our tiles and real places (for a real place the "64 m map" is its own ground averaged
to 64 m cells):

  kept_channels   share of 64 m channel cells (drainage over 1 km2) that are still valley bottoms at 8 m: an 8 m cell
                  draining at least 0.1 km2 within 75 m
  reach_trunk     share of 8 m land whose steepest-descent path (strictly downhill, no filling) reaches a 64 m trunk
                  (drainage over 1 km2, within 75 m), the sea or the edge before it stops in a hollow
  Rb, Rl          Horton's bifurcation and length ratios of the 8 m channel network (channels from 0.02 km2, Strahler
                  orders 1 to 4): how many streams of one order feed one of the next, and how much longer each order is

    python3 -m studies.east.skeleton east_dry              -> numbers for B, A, and Diablo, John Day and the 3DEP dry places
"""

from __future__ import annotations

import json
import sys

import numpy as np
from scipy import ndimage as ndi

from studies.planet import metrics as mt


def _fields(h, sea, dx):
    mt.DX = float(dx)
    return mt.fields(np.where(sea, np.minimum(h, 0.0), h), sea)


def strahler(rec, area, ch):
    """Strahler order of channel cells (ch mask), and per-order counts and mean lengths (cells) of stream segments."""
    n = rec.size
    idx = np.flatnonzero(ch.ravel())
    idx = idx[np.argsort(area.ravel()[idx], kind="stable")]          # upstream (smaller area) first
    order = np.zeros(n, np.int16)
    top = np.zeros(n, np.int16)                                      # highest donor order seen
    ntop = np.zeros(n, np.int16)                                     # how many donors carry it
    r = rec.ravel()
    chf = ch.ravel()
    for i in idx:
        o = top[i]
        o = 1 if o == 0 else (o + 1 if ntop[i] >= 2 else o)
        order[i] = o
        j = r[i]
        if j >= 0 and chf[j]:
            if o > top[j]:
                top[j], ntop[j] = o, 1
            elif o == top[j]:
                ntop[j] += 1
    # segments: a channel cell starts a segment if no donor has its order
    start = ch.ravel() & (top != order)
    counts, lengths = {}, {}
    for k in range(1, 6):
        counts[k] = int((start & (order == k)).sum())
        lengths[k] = float((order == k).sum()) / max(counts[k], 1)
    return order.reshape(ch.shape), counts, lengths


def horton(counts, lengths, kmax=4):
    rb = [counts[k] / counts[k + 1] for k in range(1, kmax) if counts.get(k + 1, 0) > 0]
    rl = [lengths[k + 1] / lengths[k] for k in range(1, kmax) if counts.get(k + 1, 0) > 0 and lengths[k] > 0]
    return (float(np.exp(np.mean(np.log(rb)))) if rb else np.nan, float(np.exp(np.mean(np.log(rl)))) if rl else np.nan)


def measure(h8, sea8, dx, h64=None, sea64=None):
    """h64, sea64: the 64 m ground on its own 64 m cells covering the same window (None: block-average h8)."""
    f = int(64 / dx)
    ny, nx = (h8.shape[0] // f) * f, (h8.shape[1] // f) * f
    h8, sea8 = h8[:ny, :nx], sea8[:ny, :nx]
    if h64 is None:
        h64 = h8.reshape(ny // f, f, nx // f, f).mean(axis=(1, 3))
        sea64 = sea8.reshape(ny // f, f, nx // f, f).mean(axis=(1, 3)) > 0.5
    F64 = _fields(h64, sea64, 64.0)
    trunk64 = F64["land"] & (F64["area"] >= 1.0)
    F8 = _fields(h8, sea8, dx)
    A8 = F8["area"]
    near = int(round(75 / dx))
    yy, xx = np.mgrid[-near:near + 1, -near:near + 1]
    disk = (xx * xx + yy * yy) <= near * near
    vb = ndi.binary_dilation(A8 >= 0.1, structure=disk)
    rr, cc = np.nonzero(trunk64)
    r8, c8 = np.clip(rr * f + f // 2, 0, ny - 1), np.clip(cc * f + f // 2, 0, nx - 1)
    kept = float(vb[r8, c8].mean()) if rr.size else np.nan
    # reach a trunk: strictly downhill steepest descent on the raw ground
    z = F8["z"]
    zp = np.pad(z, 1, mode="edge")
    best = np.zeros(z.shape)
    rec = np.arange(z.size).reshape(z.shape)
    ids = rec.copy()
    for dy, dx_ in mt.OFF:
        g = (z - zp[1 + dy:1 + dy + ny, 1 + dx_:1 + dx_ + nx]) / np.hypot(dy, dx_)
        m = g > best
        best[m] = g[m]
        rec[m] = (ids + dy * nx + dx_)[m]
    t8 = np.zeros((ny, nx), bool)
    t8[r8, c8] = True
    t8 = ndi.binary_dilation(t8, structure=disk)
    goal = t8 | sea8
    goal[0], goal[-1], goal[:, 0], goal[:, -1] = True, True, True, True
    r = rec.ravel().copy()
    r[goal.ravel()] = np.flatnonzero(goal.ravel())
    for _ in range(int(np.ceil(np.log2(z.size))) + 2):
        r = r[r]
    land = ~sea8.ravel()
    reach = float(goal.ravel()[r][land].mean())
    ch = F8["land"] & (A8 >= 0.02) & (F8["rec"] >= 0)
    _, counts, lengths = strahler(F8["rec"], A8, ch)
    rb, rl = horton(counts, lengths)
    return dict(kept_channels=kept, reach_trunk=reach, Rb=rb, Rl=rl, n_trunk64=int(rr.size),
                order_counts=[counts[k] for k in range(1, 6)])


def kept_vs(h_new, h_ref, sea, dx=8.0, min_km2=0.1, near_m=75.0):
    """Share of the reference ground's own channels (drainage over min_km2) that are still valley bottoms (an 8 m cell
    draining at least min_km2 within near_m) in the new ground: does C keep A's network down to small valleys?"""
    Fr, Fn = _fields(h_ref, sea, dx), _fields(h_new, sea, dx)
    near = int(round(near_m / dx))
    yy, xx = np.mgrid[-near:near + 1, -near:near + 1]
    vb = ndi.binary_dilation(Fn["area"] >= min_km2, structure=(xx * xx + yy * yy) <= near * near)
    ch = Fr["land"] & (Fr["area"] >= min_km2)
    return float(vb[ch].mean())


def main(tile):
    from studies.east.report import load_tile
    from studies.east.real import load as load_real
    from studies.east.places import places
    from sim.tectonics import ROOT
    rows = {}
    l0 = np.load(ROOT / "out" / "planet" / "L0_64.npz")
    for tag, label in (("", "ours C"), ("_B", "ours B"), ("_A", "ours A")):
        try:
            d, s = load_tile(tile, tag)
        except FileNotFoundError:
            continue
        h8, sea8 = d["h"][s].astype(np.float64), d["ocean"][s]
        x0 = float(d["x0"]) + s[1].start * 8
        z0 = float(d["z0"]) + s[0].start * 8
        c0, r0 = int((x0 - float(l0["x0"])) / 64), int((z0 - float(l0["z0"])) / 64)
        n64y, n64x = h8.shape[0] // 8, h8.shape[1] // 8
        h64 = l0["h"][r0:r0 + n64y, c0:c0 + n64x].astype(np.float64)
        sea64 = l0["ocean"][r0:r0 + n64y, c0:c0 + n64x]
        rows[label] = measure(h8, sea8, 8.0, h64, sea64)
        print(label, rows[label], flush=True)
    for p in places("east_dry", "yard"):
        h, sea = load_real(p["name"])
        rows["real: " + p["name"]] = measure(h, sea, 8.0)
        print(p["name"], rows["real: " + p["name"]], flush=True)
    (ROOT / "out" / "east" / f"skeleton_{tile}.json").write_text(json.dumps(rows, indent=1, default=float))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "east_dry")
