"""The engine track (PROPOSAL, iteration 7): can our own kernel make East's dry hills if it is taught rare desert floods?

The fine-relief study found our kernel (its candidate A) gives too little relief on East's dry hills: with 0.04 m a year of
runoff its rivers have almost no power (drainage density 3.2 against 5.3 to 6.2 real). Real dry country is cut by rare
big floods on bare ground. This study adds, in a copy of the kernel (studies/east/floods/lem_storm.c, to be ported into
sim/lem.c behind parameters that are off by default):

- storms: the year's runoff passes in floods 1/storm_share times the mean flow, running storm_share of the time
- a threshold: the bed moves only where the flood's stream power passes theta (Tucker and Bras 2000; Lague, Hovius and
  Davy 2005), so hillsides under the threshold stay, and channels above it cut
- bare ground: erodibility k_bare times the 64 m value where the land is dry (Langbein and Schumm 1958: sediment yield
  peaks near 0.3 m of effective rain, where plant cover is thin), and channel heads at a_ch_m2 (badlands: 100 to 500 m2)

    python3 -m studies.east.floods prepare                  # the study's East tile (x 24..40, y -12..4) and an 8 km corner
    python3 -m studies.east.floods run F east8k [k=v ...]   # one candidate (A, F = floods, B = real detail) on a tile
    python3 -m studies.east.floods measure east8k           # numbers against the real dry places
"""

from __future__ import annotations

import ctypes
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from sim import lem
from studies.relief import candidates as cd
from studies.relief import tiles as rt

HERE = Path(__file__).resolve().parent
OUT = rt.ROOT / "out" / "east" / "floods"
_LIB = None

rt.TILES.setdefault("east8k", ((24.0, 32.0, -12.0, -4.0), "East's dry hills, the south-west quarter of the study's tile"))


def _lib():
    global _LIB
    if _LIB is None:
        src, so = HERE / "floods" / "lem_storm.c", HERE / "floods" / "_lem_storm.so"
        if not so.exists() or so.stat().st_mtime < src.stat().st_mtime:
            subprocess.run(["gcc", "-O3", "-march=native", "-shared", "-fPIC", "-o", str(so), str(src), "-lm"], check=True)
        lib = ctypes.CDLL(str(so))
        base = lem._lib().lem.argtypes
        lib.lem.argtypes = list(base) + [ctypes.c_double, ctypes.c_double]
        lib.lem.restype = None
        _LIB = lib
    return _LIB


def step(h, sed, wave, U, K, P, Sc, expo, dx, iters, dt, sea, par, kept=None, origin=None, salt=0, storm=0.0, theta=0.0):
    """sim.lem.step with the two flood settings."""
    ny, nx = h.shape
    c = lambda a: np.ascontiguousarray(a, np.float32)
    q, surf = np.zeros_like(h), np.zeros_like(h)
    ocean, recv = np.zeros(h.shape, np.uint8), np.zeros(h.shape, np.int32)
    kept = np.ones(h.shape, np.float32) if kept is None else c(np.broadcast_to(kept, h.shape))
    _lib().lem(h, sed, wave, c(U), c(K), c(P), c(Sc), c(expo), kept, q, surf, ocean, recv, nx, ny, float(dx), int(iters), float(dt), float(sea),
               par.m, par.p0, par.k_sed, par.g, par.s_dep, par.kd, par.kw, par.k_ref, par.eps, par.keep,
               par.sed_ratio, par.k_lat, par.a_lat, par.k_coast, par.berm, par.dean, par.closure, par.c_sand, par.b0, float(par.seed),
               par.boost_from * 3.156e7, par.boost_power, par.boost_max, par.boost_load, par.boost_cut,
               par.great_from * 3.156e7, par.great_full * 3.156e7, par.a_ch, par.nl_creep,
               -1 if origin is None else int(origin[1]), -1 if origin is None else int(origin[0]), float(salt), int(par.wave_sub),
               float(storm), float(theta))
    return q, surf, ocean.astype(bool), recv


def cand_f(t, fl, log=print):
    """Our kernel as an 8 m refinement (the study's A) with rare floods, a threshold and bare-ground erodibility."""
    from sim import transfer as tr
    rc = tr.CFG["recipe"]
    dry = tr.smoothstep((rc["runoff_wet"] - t["P"]) / (rc["runoff_wet"] - rc["runoff_dry"]))
    t2 = dict(t)
    t2["K"] = (t["K"] * (1 + (float(fl["k_bare"]) - 1) * dry)).astype(np.float32)
    orig = cd.run_process.__globals__["step"] if "step" in cd.run_process.__globals__ else None
    # run_process imports sim.lem.step inside; swap the kernel for this call
    saved = lem.step
    lem.step = lambda *a, **k: step(*a, **k, storm=float(fl["storm_share"]), theta=float(fl["theta"]))
    try:
        from studies.relief.common import CFG as RCFG
        extra = {k: float(v) for k, v in fl.items() if k in RCFG["process"]}      # kd, k_factor, years: trials
        out = cd.cand_a(t2, log=log, cfg={"a_ch_m2": float(fl["a_ch_m2"]), **extra})
    finally:
        lem.step = saved
    del orig
    return out


def run(cand, tile, sets):
    from sim import transfer as tr
    t = rt.load(tile)
    fl = dict(tr.CFG["floods"], **sets)
    t0 = time.time()
    if cand == "A":
        out = cd.cand_a(t)
    elif cand == "F":
        out = cand_f(t, fl)
    elif cand == "B":
        srcs = [cd.Source(p.name, *_src(p.name)) for p in tr.pool("east_dry").sources]
        out = cd.cand_b(t, srcs)
    elif cand == "start":
        out = dict(h=t["h0"].astype(np.float32))
    else:
        raise SystemExit(cand)
    tag = "_".join(f"{k}{v}" for k, v in sorted(sets.items()))
    OUT.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(OUT / f"{tile}_{cand}{('_' + tag) if tag else ''}.npz", **{k: v for k, v in out.items() if k != "patches"})
    info = dict(cand=cand, tile=tile, sets=sets, seconds=round(time.time() - t0))
    print(json.dumps(info), flush=True)


def _src(name):
    from studies.east.real import load
    return load(name)


def measure(tile, names=None):
    from studies.east.landforms import long_profiles
    from studies.east.real import load
    from studies.relief.measure import measure as ms
    from studies.east.places import places
    t = rt.load(tile)
    isl = rt.inner(t)
    rows = {}
    for p in sorted(OUT.glob(f"{tile}_*.npz")):
        d = np.load(p)
        h = d["h"][isl].astype(np.float64)
        sea = t["ocean"][isl]
        m, _ = ms(h, sea, 8.0, d["lake"][isl] if "lake" in d.files else None)
        m.update(long_profiles(h, sea, 8.0))
        rows[p.stem[len(tile) + 1:]] = m
    for p in places("east_dry", "yard"):
        h, sea = load(p["name"])
        m, _ = ms(h, sea, 8.0)
        m.update(long_profiles(h, sea, 8.0))
        rows["real:" + p["name"]] = m
    keys = ["slope_med", "slope_p90", "beta", "beta_fine", "dd_fine", "hilltop_curv", "valley_b", "valley_floor_m", "theta",
            "ksn_med", "concavity", "relief1_med"]
    (OUT / f"numbers_{tile}.json").write_text(json.dumps({k: {kk: v.get(kk) for kk in keys} for k, v in rows.items()}, indent=1, default=float))
    print("cand".ljust(34) + "".join(k[:11].rjust(12) for k in keys))
    for k, v in rows.items():
        print(k[:33].ljust(34) + "".join(f"{v.get(kk, np.nan):12.4g}" for kk in keys))


def pictures(tile, km=4.0):
    """B beside the desert-flood engine (F) and our kernel as it is (A), whole tile and a 4 km window, with two real
    dry places at the same scale and light."""
    from studies.east import draw as dr
    from studies.east.real import load
    t = rt.load(tile)
    isl = rt.inner(t)
    files = {"start: 64 m upsampled": f"{tile}_start", "A: our kernel": f"{tile}_A",
             "F: our kernel + desert floods": f"{tile}_F_a_ch_m2400.0_k_bare8.0_kd0.004_theta3.0", "B: real detail": f"{tile}_B"}
    have = {k: np.load(OUT / f"{v}.npz")["h"][isl] for k, v in files.items() if (OUT / f"{v}.npz").exists()}
    sea = t["ocean"][isl]
    lo, hi = np.percentile(t["h0"][isl], 2), np.percentile(t["h0"][isl], 99.8)
    whole = [dr.label(dr.panel(h, sea, 8.0, lo, hi)[::3, ::3], k + " (16 km)") for k, h in have.items()]
    half = int(km * 1000 / 16)
    n = sea.shape[0]
    r, c = int(n * 0.62), int(n * 0.38)
    win = [dr.label(dr.panel(h[r - half: r + half, c - half: c + half], sea[r - half: r + half, c - half: c + half], 8.0), k + " (4 km)")
           for k, h in have.items()]
    for name in ("tabernas", "john_day"):
        h, sr = load(name)
        m = h.shape[0] // 2
        win.append(dr.label(dr.panel(h[m - half: m + half, m - half: m + half], sr[m - half: m + half, m - half: m + half], 8.0), f"real: {name.replace('_', ' ')} (4 km)"))
    out = rt.ROOT / "out" / "east" / f"floods_{tile}.jpg"
    dr.save(dr.grid(whole, 4), out.with_name(f"floods_{tile}_whole.jpg"), "East's dry hills: our kernel, with desert floods, and real detail (PROPOSAL)")
    dr.save(dr.grid(win, 3), out, "4 km windows: our kernel, with desert floods, real detail, and two real places (PROPOSAL)",
            "Same sun and colour rule. F = bare-ground erodibility x8, channel heads 400 m2, creep 0.004 m2/yr, floods 1% of the time, threshold 3.")
    for f in (out, out.with_name(f"floods_{tile}_whole.jpg")):
        dr.small(f, rt.ROOT / "studies" / "east" / "pictures" / f.name, 1600)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "prepare":
        for n in a[1:] or ["east8k", "east"]:
            rt.prepare(n)
    elif a[0] == "run":
        sets = {k: float(v) for k, v in (s.split("=") for s in a[3:])}
        run(a[1], a[2], sets)
    elif a[0] == "measure":
        measure(a[1])
    elif a[0] == "pictures":
        pictures(a[1])
