"""The cone test for the kernel's axis bias (PROPOSAL, grid-grain study, 19 December 2026).

A perfectly round cone, the 8 m relief settings, 60,000 years, random roughness; then the diagonal over axis power by
wavelength band of what grew on it (the final ground minus the smooth cone). Terms of the kernel are switched off one at
a time to find the one that favours the grid axes.

    python3 -m studies.grain.cone [case ...]        ->  out/grain/cone_<case>.npz, a table on stdout

Cases are named in CASES. Each is a set of changes to the full relief settings.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

from sim.lem import Params, step
from studies.grain.measure import axis_ratio, BANDS, straight_share

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "grain"

DX = 8.0
N = 896                 # 7.2 km
R = 3000.0              # cone radius, m
H = 900.0               # cone height, m (17 degrees)
YEARS, DT = 60000, 500
K0 = 1.6e-5 * 0.9 * 10  # greywacke x the 8 m speed-up (relief.k_factor)
SC = np.tan(np.radians(39.0))

FULL = dict(kd=0.005, nl_creep=1.0, a_ch=2000.0, a_lat=0.3, k_lat=Params().k_lat, g=Params().g, kw=0.0, keep=0.0, seed=0)
# keep=0: river sand that reaches the sea is carried off (the delta walker round a round shore costs minutes and has no
# bearing on hillslope grain)

CASES = {
    "full": {},
    "no_creep": dict(kd=0.0),
    "linear_creep": dict(nl_creep=0.0),
    "no_failure": dict(_sc=10.0),
    "no_lateral": dict(k_lat=0.0),
    "no_deposit": dict(g=0.0),
    "no_rivers": dict(_k=0.0),
    "creep_only": dict(_k=0.0, _sc=10.0),
    "failure_only": dict(_k=0.0, kd=0.0),
    "rivers_only": dict(kd=0.0, _sc=10.0),
    # the fixes (sim/lem.c, grain bits)
    "iso": dict(grain=1),
    "nine": dict(grain=2),
    "iso_nine": dict(grain=3),
    "linear_nine": dict(nl_creep=0.0, grain=2),
    # a gentle cone (6 degrees), like East's dry hills: rivers rather than failure shape it
    "gentle": dict(_H=300.0),
    "gentle_iso": dict(_H=300.0, grain=1),
    "gentle_iso_nine": dict(_H=300.0, grain=3),
    "gentle_rivers_only": dict(_H=300.0, kd=0.0, _sc=10.0),
}


def cone(height=None):
    c = (np.arange(N) + 0.5) * DX - N * DX / 2
    r = np.hypot(c[None, :], c[:, None])
    h0 = np.where(r < R, 5 + (height or H) * (1 - r / R), -20.0 - 0.01 * (r - R))
    return h0, r


def roughness(seed=1, amp=1.5):
    rng = np.random.default_rng(seed)
    return amp * rng.standard_normal((N, N))


def run(case, extra=None):
    """case[@seed]: the seed changes both the starting roughness and the kernel's draws."""
    base, _, sd = case.partition("@")
    seed = int(sd) if sd else 1
    ch = dict(CASES.get(base, {}), **(extra or {}))
    ch.setdefault("seed", 0 if seed == 1 else seed)
    kk, sc, height = ch.pop("_k", K0), ch.pop("_sc", SC), ch.pop("_H", None)
    par = Params(**{**FULL, **ch})
    h0, r = cone(height)
    h = h0 + roughness(seed) * (r < R - 50)
    sed = np.zeros(h.shape, np.float32)
    wave = np.zeros(h.shape, np.float32)
    U = np.zeros(h.shape, np.float32)
    K = np.full(h.shape, kk, np.float32)
    P = np.full(h.shape, 1.5, np.float32)
    Sc = np.full(h.shape, sc, np.float32)
    expo = np.zeros(h.shape, np.float32)
    t0 = time.time()
    q, surf, ocean, recv = step(h, sed, wave, U, K, P, Sc, expo, DX, int(YEARS / DT), DT, 0.0, par, origin=(0, 0), salt=0)
    sec = time.time() - t0
    OUT.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(OUT / f"cone_{case}.npz", h=h.astype(np.float32), q=q.astype(np.float32), seconds=sec)
    return h, h0, r, sec


def measure(h, h0, r):
    """Ratios on the ground that grew on the cone: final minus smooth cone, inside an annulus clear of tip and shore."""
    res = h - h0
    win = (r > 400) & (r < R - 300)
    res = np.where(win, res, 0.0)
    return axis_ratio(res, DX)


def slope_bias(h, r):
    """Mean slope on cells whose fall line faces an axis over those facing a diagonal (East's 0.98)."""
    gy, gx = np.gradient(h, DX)
    s = np.hypot(gx, gy)
    th = np.degrees(np.arctan2(np.abs(gy), np.abs(gx)))
    win = (r > 400) & (r < R - 300)
    ax = ((th < 15) | (th > 75)) & win
    dg = (np.abs(th - 45) < 15) & win
    return float(s[dg].mean() / s[ax].mean())


def main(cases):
    rows = {}
    for c in cases or ["full"]:
        h, h0, r, sec = run(c)
        rat = measure(h, h0, r)
        rows[c] = dict(seconds=round(sec, 1), slope_diag_over_axis=round(slope_bias(h, r), 3),
                       **{f"{lo}-{hi} m": round(v, 3) for (lo, hi), v in rat.items()})
        print(c, json.dumps(rows[c]), flush=True)
    return rows


if __name__ == "__main__":
    main(sys.argv[1:])
