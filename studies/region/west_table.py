"""All of West at 8 m (iteration 1, PROPOSAL): one line of numbers per tile or check box, from the run files and the
check folders written by measure, checks4, fine, harbour and strait_check.

    python3 -m studies.region.west_table NAME [NAME ...]     # NAME = a run file's stem (L1_<NAME>.npz) with out/region/checks_<NAME>/
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "region"


def row(name):
    d = OUT / f"checks_{name}"
    r = dict(name=name)
    run = OUT / f"L1_{name}.json"
    if run.exists():
        js = json.loads(run.read_text())
        st = js.get("stages", {})
        r["minutes"] = round(sum(v.get("seconds", 0) for k, v in st.items() if not k.startswith("sea_seg")) / 60, 1)
        r["relief_min"] = round(st.get("relief", {}).get("seconds", 0) / 60, 1)
        r["sea_min"] = round(st.get("sea_cycle", {}).get("seconds", 0) / 60, 1)
        r["peak_gb"] = round(js.get("peak_mb", max([v.get("peak_mb", 0) for v in st.values()] or [0])) / 1024, 1)
    mf = d / "measure_r2.json" if (d / "measure_r2.json").exists() else d / "measure.json"   # r2: measure rerun after the
    if mf.exists():                                                                          # ... flow reading was fixed
        m = json.loads(mf.read_text())
        r["land_km2"] = m["land_km2"]["l1"]
        r["lakes_km2_64_8"] = [m["lake_km2"]["l0"], m["lake_km2"]["l1"]]
        r["coast_off_m"] = [m["coast_offset_m"]["median"], m["coast_offset_m"]["p90"]]
        s = [p["diff_pct"] for p in m["summits"]]
        r["summits_pct"] = [min(s), max(s)] if s else None
        fl = [p["l1_m3s"] / p["l0_m3s"] for p in m["rivers"] if p["l0_m3s"] > 0 and p["l1_m3s"] > 0.5]
        r["flow_ratio"] = [round(min(fl), 2), round(sorted(fl)[len(fl) // 2], 2), round(max(fl), 2)] if fl else None
    if (d / "checks4.json").exists():
        c = json.loads((d / "checks4.json").read_text())
        r["slope_p50_p90"] = c["slope"]["p50_p90_p95"][:2]
        g = c.get("gentle", {}).get("ours_8m")
        if g:
            r["gentle_under5"] = round(g["share_under_5"], 3)
            r["gentle_median"] = g["median_slope"]
        if c.get("knob"):
            r["knob_p50_p90"] = c["knob"]["p50_p90_p95"][:2]
        r["long_wave_m"] = c.get("long_wave_mean_abs_m")
        r["lakes"] = [(lk["km2"], lk["level_l0"], lk["level_l1"]) for lk in c.get("lakes", [])]
    if (d / "fine.json").exists():
        f = json.loads((d / "fine.json").read_text())["8 m"]
        r["dd_fine"] = f["dd_fine"]
        r["hilltop_curv"] = f["hilltop_curv"]
        r["beta"] = f["beta"]
        r["valley_b"] = f["valley_b"]
    for k in ("harbour", "strait"):
        if (d / f"{k}.txt").exists():
            r[k] = (d / f"{k}.txt").read_text().strip().splitlines()[-3:]
    return r


def main(argv):
    for n in argv:
        print(json.dumps(row(n)))


if __name__ == "__main__":
    main(sys.argv[1:])
