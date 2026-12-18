"""The surface chain: soil, coast and vegetation run in nature's order, each reading the others' real results.

PROPOSAL, 18 December 2026. The order and what each step takes from which are in studies/chain/README.md:

    1. planet      out/planet/L0_64.npz (not rerun here)
    2. ice age     sim.soil.glacial: ice-age cover, marine clay below the raised shoreline (reads the planet only)
    3. tides       sim.tides (read from out/coast/tides_64.npz; --tides solves it again, about 8 minutes)
    4. coast       sim.coast: waves and coast types; reads the ice-age step and the coldest-month sea (with the cold current)
    5. soil        sim.soil.build: reads the coast's beaches, shingle, dunes, flats, marsh, mangrove and raised beaches
    6. vegetation  sim.veg.run: reads the soil (depth, texture, drainage, pH, fertility, materials) and the coast (exposure, sea bed)
    7. capability  sim.soil.apply_water_balance: land capability judged from the vegetation stage's water balance

No step reads a later one, so there is no loop. Every stage still runs alone with its stand-ins.

    python3 -m sim.chain                       # whole map, writes out/{coast,soil,veg}/ (VANDIR_OUT moves them)
    python3 -m sim.chain --from soil           # re-run from one step on (ice, tides, coast, soil, veg, capability)
    python3 -m sim.chain point X Y             # the drop report at world km X east, Y south: rock, soil, coast, vegetation
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parent.parent
OUT = Path(os.environ.get("VANDIR_OUT") or ROOT / "out")
L0 = ROOT / "out" / "planet" / "L0_64.npz"


# ------------------------------------------------------------------------------------------- the chain
# Each step runs in its own fresh process and hands on its result as a file, so its peak memory is its own and the
# steps never hold each other's rasters at once (the whole map at 64 m: under about 4 GB a step).

def _vol_age(out: Path) -> Path:
    p = out / "soil" / "vol_age_64.npz"
    return p if p.exists() else ROOT / "out" / "soil" / "vol_age_64.npz"


def step_ice_age(l0: Path, out: Path):
    from sim import soil as SO
    f = SO.load_inputs(l0, _vol_age(out))
    g = SO.glacial(f)
    np.savez_compressed(out / "soil" / "glacial_64.npz", **g)


def step_tides(l0: Path, out: Path, solve: bool):
    tpath = out / "coast" / "tides_64.npz"
    src = ROOT / "out" / "coast" / "tides_64.npz"
    if not solve and tpath.exists():
        return "read the saved tide solve"
    if not solve and src.exists() and src.resolve() != tpath.resolve():
        tpath.symlink_to(src)
        return "read the saved tide solve"
    from sim import tides as TD
    res = TD.whole_map(l0)
    if tpath.is_symlink():
        tpath.unlink()
    TD.save(res, tpath)
    return "solved"


def step_coast(l0: Path, out: Path):
    from sim import climate_fine as cf
    from sim import coast as CO
    from sim import veg as VG
    Tz = np.load(out / "coast" / "tides_64.npz")
    T = {k: Tz[k] for k in ("range_spring", "range_neap", "high_water_m", "current_spring", "scour", "phase_M2")}
    ccur = VG.load_cfg().get("cold_current") or {}
    d = np.load(l0)
    cold = cf.cold_current(d["ocean"], float(d["dx"]), float(d["x0"]), float(d["z0"]), ccur)
    del d
    L, F = CO.load_fields(l0, glac=dict(np.load(out / "soil" / "glacial_64.npz")), sea_cool=ccur.get("sea_cool_c", 0.0) * cold)
    del cold
    ccfg = CO.load_cfg()
    dx, x0, z0 = float(L["dx"]), float(L["x0"]), float(L["z0"])
    P = CO.run_tiled(F, T, dx, x0, z0, ccfg, log=lambda *a: None)
    Rm = dict(back_slope=P["back_slope"], hard=P["hard"].astype(np.float32) / 250, ice=F["ice"])
    ml = CO.mouths(L, T, P["waves"], Rm, ccfg, log=lambda *a: None)
    cpack = CO.pack_tiled(P, T, dx, x0, z0, ml)
    del P, Rm, F
    cpath = out / "coast" / "coast_64.npz"
    if cpath.is_symlink():
        cpath.unlink()
    np.savez_compressed(cpath, **cpack)
    (out / "coast" / "mouths.json").write_text(json.dumps(ml, indent=1, default=float))


def step_soil(l0: Path, out: Path):
    from sim import soil as SO
    f = SO.load_inputs(l0, _vol_age(out))
    coast = SO.load_coast(out / "coast" / "coast_64.npz", f["h"].shape)
    s_out = SO.build(f, coast=coast, glac=dict(np.load(out / "soil" / "glacial_64.npz")))
    np.savez_compressed(out / "soil" / "soil_64.npz", **s_out, land_id=f["land_id"], lands=f["lands"], source=str(l0))


def step_veg(l0: Path, out: Path):
    from sim import veg as VG
    vf, dx, x0, z0, _ = VG.load_l0(l0)
    cfg = VG.load_cfg()
    v_out = VG.run(vf, dx, x0, z0, cfg, log=lambda *a: None, release_inputs=True,
                   soil=VG.load_stage(out / "soil" / "soil_64.npz", VG.SOIL_KEYS, vf["h"].shape),
                   coast=VG.load_stage(out / "coast" / "coast_64.npz", VG.COAST_KEYS, vf["h"].shape))
    VG.save(v_out, out / "veg" / "veg_64.npz")


def step_capability(l0: Path, out: Path):
    from sim import soil as SO
    from sim import veg as VG
    f = SO.load_inputs(l0, None)
    sp = out / "soil" / "soil_64.npz"
    s_out = dict(np.load(sp))
    s_out.pop("land_id", None), s_out.pop("lands", None), s_out.pop("source", None)
    v = VG.load(out / "veg" / "veg_64.npz")
    wb = {k: VG.grid(v, v["drivers"][k]) for k in ("alpha0", "surplus")}
    del v
    SO.apply_water_balance(s_out, f, wb)
    del wb
    np.savez_compressed(sp, **s_out, land_id=f["land_id"], lands=f["lands"], source=str(l0))
    rs, rc = SO.area_tables(s_out, f)
    (out / "soil" / "surface_km2_64.csv").write_text("\n".join(rs) + "\n")
    (out / "soil" / "capability_km2_64.csv").write_text("\n".join(rc) + "\n")


def _child(fn_name, args, q):
    import resource
    try:
        res = globals()[fn_name](*args)
        q.put(("ok", res, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6))
    except Exception as e:                                               # hand the failure back to the chain
        import traceback
        q.put(("error", traceback.format_exc(), resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6))


def _in_child(fn_name, *args):
    """Run one step in a fresh process; returns (result, peak memory GB)."""
    import multiprocessing as mp
    ctx = mp.get_context("spawn")
    q = ctx.Queue()
    p = ctx.Process(target=_child, args=(fn_name, args, q))
    p.start()
    status, res, peak = q.get()
    p.join()
    if status != "ok":
        raise RuntimeError(f"{fn_name} failed:\n{res}")
    return res, peak


STEPS = [("2 ice age (soil.glacial)", "step_ice_age"), ("3 tides", "step_tides"), ("4 coast", "step_coast"),
         ("5 soil", "step_soil"), ("6 vegetation", "step_veg"), ("7 land capability (water balance)", "step_capability")]


def run(l0: Path = L0, out: Path = OUT, tides: bool = False, log=print, start: str | None = None) -> list:
    """The whole chain, or from step `start` on (ice, tides, coast, soil, veg, capability), reusing earlier files.
    Returns rows (step, seconds, peak GB) and writes out/chain_timing.md."""
    for sub in ("coast", "soil", "veg"):
        (out / sub).mkdir(parents=True, exist_ok=True)
    rows = []
    steps = STEPS
    if start:
        keys = [fn.split("_", 1)[1] for _, fn in STEPS]
        steps = STEPS[[k.startswith(start) for k in keys].index(True):]
    for name, fn in steps:
        t0 = time.time()
        log(f"== {name}")
        args = (l0, out, tides) if fn == "step_tides" else (l0, out)
        res, peak = _in_child(fn, *args)
        rows.append((name + (f" ({res})" if isinstance(res, str) else ""), time.time() - t0, peak))
        log(f"   {rows[-1][0]}: {rows[-1][1]:.0f} s, peak {peak:.2f} GB")
    lines = ["| step | time s | peak memory GB |", "|---|---|---|"]
    lines += [f"| {n} | {t:.0f} | {m:.2f} |" for n, t, m in rows]
    lines.append(f"| whole chain | {sum(r[1] for r in rows):.0f} | {max(r[2] for r in rows):.2f} (largest step) |")
    (out / "chain_timing.md").write_text("\n".join(lines) + "\n")
    log("\n".join(lines))
    return rows


# ------------------------------------------------------------------------------------------- the drop report
def _nearest_river(d, r, c, k=40):
    """Nearest river channel cell within k cells, with its flow."""
    rc = d["riv_class"]
    win = rc[max(0, r - k):r + k + 1, max(0, c - k):c + k + 1] == 1
    if not win.any():
        return None
    rr, cc = np.nonzero(win)
    j = np.argmin((rr + max(0, r - k) - r) ** 2 + (cc + max(0, c - k) - c) ** 2)
    sr, sc = rr[j] + max(0, r - k), cc[j] + max(0, c - k)
    dx = float(d["dx"])
    return {"distance_km": round(float(np.hypot(sr - r, sc - c) * dx / 1000), 2), "flow_m3s": round(float(d["q"][sr, sc]) / 3.156e7, 2)}


_L0 = {}


def point(x_km: float, y_km: float, out: Path = OUT, l0: Path = L0) -> dict:
    """The drop test's report for one spot: rock and climate, soil, coast and vegetation together."""
    from sim import coast as CO
    from sim import soil as SO
    from sim import veg as VG
    if "d" not in _L0:
        dd = np.load(l0)
        _L0["d"] = {k: dd[k] for k in ("h", "ocean", "units", "temp", "rain", "riv_class", "q", "dx", "x0", "z0", "land_id", "lands")}
        _L0["units"] = list(yaml.safe_load((ROOT / "config" / "planet.yaml").read_text())["rock"]["units"])
    d = _L0["d"]
    dx = float(d["dx"])
    r, c = int((y_km * 1000 - float(d["z0"])) // dx), int((x_km * 1000 - float(d["x0"])) // dx)
    h = d["h"]
    gy, gx = np.gradient(np.maximum(h[max(0, r - 1):r + 2, max(0, c - 1):c + 2], 0), dx)
    lid = int(d["land_id"][r, c])
    rep = {"x_km": x_km, "y_km": y_km,
           "land": str(d["lands"][lid]) if lid < len(d["lands"]) else "sea",
           "rock": {"elevation_m": round(float(h[r, c]), 1), "slope_deg": round(float(np.degrees(np.arctan(np.hypot(gx, gy)[min(1, r), min(1, c)]))), 1),
                    "rock_unit": _L0["units"][int(d["units"][r, c])], "sea": bool(d["ocean"][r, c]),
                    "temp_mean_c": round(float(d["temp"][r, c]), 1), "rain_m": round(float(d["rain"][r, c]), 2),
                    "nearest_river": _nearest_river(d, r, c)}}
    sp = out / "soil" / "soil_64.npz"
    rep["soil"] = SO.point(x_km, y_km, sp) if sp.exists() else "no soil file"
    s = SO._open(str(sp)) if sp.exists() else None
    if s is not None:
        rep["rock"]["ice_age_cover_pct"] = int(s["ice"][r, c])
    cp = out / "coast" / "coast_64.npz"
    rep["coast"] = CO.point(x_km, y_km, cp) if cp.exists() else "no coast file"
    vp = out / "veg" / "veg_64.npz"
    if vp.exists():
        if "veg" not in _L0 or _L0.get("veg_path") != str(vp):
            _L0["veg"], _L0["veg_path"] = VG.load(vp), str(vp)
        v = VG.drop_report(x_km, y_km, out=_L0["veg"])
        keep = ("tw", "tc", "pe", "alpha", "snowd", "expo", "salt", "soil", "drain", "fert")
        v["drivers"] = {k: v["drivers"][k] for k in keep if k in v.get("drivers", {})}
        rep["vegetation"] = v
    else:
        rep["vegetation"] = "no vegetation file"
    return rep


def short(rep: dict) -> str:
    """One paragraph of plain words from a drop report."""
    rk = rep["rock"]
    parts = [f"({rep['x_km']}, {rep['y_km']}) {rep['land']}: {rk['elevation_m']:.0f} m, slope {rk['slope_deg']:.0f} deg, {rk['rock_unit']}"
             f"{', ice-age ice ' + str(rk.get('ice_age_cover_pct')) + '%' if rk.get('ice_age_cover_pct') else ''}; "
             f"{rk['temp_mean_c']} C mean, {rk['rain_m']} m rain"]
    if rk.get("nearest_river"):
        parts.append(f"river {rk['nearest_river']['distance_km']} km away, {rk['nearest_river']['flow_m3s']} m3/s")
    so = rep["soil"]
    if isinstance(so, dict) and not so.get("sea"):
        mix = ", ".join(f"{k.replace('_', ' ')} {v:.0%}" for k, v in list(so["surface_mix"].items())[:3])
        parts.append(f"soil: {mix}; {so['soil_depth_m']} m deep, {so['drainage']}, pH {so['ph']}, {so['capability'].replace('_', ' ')}")
    co = rep["coast"]
    if isinstance(co, dict) and "coast_types" in co:
        ct = ", ".join(f"{k.lower()} {v:.0%}" for k, v in co["coast_types"].items())
        parts.append(f"coast {co['nearest_shore_km']} km: {ct}; tide {co['tide_spring_range_m']} m, waves {co['wave_mean_m']} m")
    ve = rep["vegetation"]
    if isinstance(ve, dict) and ve.get("community_mix"):
        mix = ", ".join(f"{n.replace('_', ' ')} {s:.0%}" for n, s in ve["community_mix"][:3])
        parts.append(f"vegetation: {mix}; {ve['height_class']}")
    return "; ".join(parts)


def main(argv):
    if argv and argv[0] == "point":
        rep = point(float(argv[1]), float(argv[2]))
        print(json.dumps(rep, indent=1, default=str))
        print(short(rep))
        return
    start = argv[argv.index("--from") + 1] if "--from" in argv else None
    run(tides="--tides" in argv, start=start, log=lambda s: print(time.strftime("%H:%M:%S"), s, flush=True))


if __name__ == "__main__":
    main(sys.argv[1:])
