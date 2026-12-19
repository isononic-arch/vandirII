"""The full checks on a whole 8 m tile against the 64 m map (round 6): summits, rivers' flows, inflows across the edge,
slopes, lakes and long-wave drift, with the lead's tools, summarised in one table (PROPOSAL).

    python3 -m studies.southwest.whole_checks NAME [L1 file]    ->  out/southwest/NAME_checks.json

Runs studies.region.measure (summits, rivers, land, lakes, coast), studies.region.checks4 (slopes, long-wave drift,
64 m lakes against the 8 m water) and studies.region.inflow_check (rivers entering across the edge) on the tile's inner
box. Faults flagged as the lead's tools define them: summit off by more than 2 %, a river's flow outside 0.8 to 1.25 of
the 64 m map's, an inflow outside 0.8 to 1.25, a 64 m lake whose 8 m level is more than 1 m off.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "southwest"


def sh(args):
    r = subprocess.run([sys.executable, "-W", "ignore", "-m"] + args, capture_output=True, text=True, cwd=ROOT)
    return r.stdout, r.stderr, r.returncode


def main(name, l1=None):
    box = yaml.safe_load((ROOT / "config" / "southwest.yaml").read_text())["tiles"][name]
    b = ",".join(str(v) for v in box)
    l0 = str(ROOT / "out" / "planet" / "L0_64.npz")
    l1 = l1 or str(ROOT / "out" / "region" / f"L1_{name}.npz")
    rep = dict(tile=name, file=l1, box_km=box)
    mj, cj = OUT / f"{name}_measure.json", OUT / f"{name}_checks4.json"
    sh(["studies.region.measure", l0, l1, b, str(mj)])
    sh(["studies.region.checks4", l0, l1, b, str(cj)])
    out, err, code = sh(["studies.region.inflow_check", Path(l1).stem.replace("L1_", "", 1)])
    m = json.loads(mj.read_text()) if mj.exists() else {}
    c = json.loads(cj.read_text()) if cj.exists() else {}
    su = m.get("summits", [])
    rep["summits"] = dict(n=len(su), diff_pct=[s["diff_pct"] for s in su], faults=sum(abs(s["diff_pct"]) > 2 for s in su))
    rv = [r for r in m.get("rivers", []) if r.get("l0_m3s", 0) >= 0.5]
    dry = [r for r in m.get("rivers", []) if r.get("l0_km2", 0) >= 5 and r.get("l1_km2")]     # dry land: by drainage area
    rep["river_areas"] = dict(n=len(dry), ratio=[round(r["l1_km2"] / r["l0_km2"], 3) for r in dry],
                              faults=sum(not 0.9 <= r["l1_km2"] / r["l0_km2"] <= 1.1 for r in dry),
                              offset_m=[r.get("l1_offset_m") for r in dry])
    ratios = [round(r["l1_m3s"] / r["l0_m3s"], 2) for r in rv]      # the lead's measure since d1d168a/733049c: 64 m flow at
    rep["rivers"] = dict(n=len(ratios), ratio=ratios, faults=sum(not 0.8 <= x <= 1.25 for x in ratios),   # its own cell,
                         detail=[dict(x=r["x_km"], y=r["y_km"], l0=r["l0_m3s"], l1=r["l1_m3s"], l0_km2=r.get("l0_km2"),  # 8 m river
                                      l1_km2=r.get("l1_km2"), beyond_km2=r.get("l0_km2_beyond_box"), offset_m=r.get("l1_offset_m"))
                                 for r in rv])                         # matched by drainage area
    try:
        inf = json.loads(out[out.index("{"):]) if "{" in out else {}
    except json.JSONDecodeError:
        inf = {"raw": out[-2000:]}
    rep["inflows"] = inf if inf else {"raw": (out + err)[-1500:]}
    rep["land_km2"] = m.get("land_km2")
    rep["lakes_km2"] = m.get("lake_km2")
    rep["coast_offset_m"] = m.get("coast_offset_m")
    for k in ("slope", "long_wave_mean_abs_m", "lakes", "gentle"):
        if k in c:
            rep[k] = c[k]
    p = OUT / f"{name}_checks.json"
    p.write_text(json.dumps(rep, indent=1, default=float))
    print(json.dumps({k: rep[k] for k in ("summits", "rivers", "river_areas", "long_wave_mean_abs_m") if k in rep}, default=float))
    return rep


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
