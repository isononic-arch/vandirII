"""Real rivers and estuaries measured (iteration 2, PROPOSAL work): the yardsticks for West's water.

    python3 -m studies.water.yardsticks        ->  out/water/yardsticks.json, studies/water/yardsticks.json (small)

Data: studies/water/real.py (terrarium tiles read at 8 m; the source under them is USGS 3DEP 1/3 arc-second, about
10 m, in Oregon and Washington; Canada's CDEM, about 20 m, on Vancouver Island; Environment Agency lidar composite,
about 2 m, in East Anglia; Spain's PNOA, about 5 m, at Huelva; in Scotland and Wales the tiles' British source, 5 to
30 m). Flows are long-term means at the named gauges, from memory of the national gauging records (rounded; approximate).
"""
from __future__ import annotations

import json
import sys

import numpy as np

from sim.tectonics import ROOT
from studies.water import measure as M

REAL = ROOT / "out" / "water" / "real"

# rivers: the main river in each window, its mean flow (m3/s) at the window, and its rock
RIVERS = {
    "cowichan": dict(q=50.0, rock="mixed: Nanaimo Group sandstone and shale over volcanics", kind="mid"),
    "nanaimo": dict(q=38.0, rock="canyon in Nanaimo Group sandstone; lower valley in shale and drift", kind="mid"),
    "campbell": dict(q=100.0, rock="Karmutsen basalt step (Elk Falls), drift below", kind="hard"),
    "siuslaw": dict(q=60.0, rock="Tyee sandstone and siltstone", kind="mid"),
    "nehalem": dict(q=75.0, rock="Tertiary siltstone and basalt", kind="mid"),
    "umpqua": dict(q=210.0, rock="Tyee sandstone; drowned lower valley", kind="mid"),
    "nisqually": dict(q=40.0, rock="glacial drift lowland, delta", kind="weak"),
    "ettrick": dict(q=12.0, rock="Silurian greywacke and shale (Southern Uplands)", kind="hard"),
    "arun": dict(q=7.0, rock="Weald Clay and Gault, never glaciated", kind="weak"),
    "ystwyth": dict(q=6.0, rock="Silurian greywacke and mudstone (Cambrian Mountains)", kind="hard"),
}
# estuaries: high water above mean sea level (m, spring), a cell up the estuary (row, col), river flow (m3/s)
ESTUARIES = {
    "deben": dict(hw=2.0, seed=(20, 430), q=1.0, tide=3.4),
    "orwell_stour": dict(hw=2.0, seed=(120, 730), q=1.5, tide=3.6),
    "blackwater": dict(hw=2.5, seed=(850, 20), q=2.0, tide=4.8),
    # hill-country estuaries (Oregon heights are NAVD88, about 1 m under mean sea level: spring high water and the marsh top
    # stand about +2.5 to +3.0, so +3.0 is used there)
    "salmon_or": dict(hw=3.0, seed=(500, 950, 150, 1100), q=10.0, tide=2.3),
    "nestucca": dict(hw=3.0, seed=(300, 1050, 430, 1100), q=25.0, tide=2.3),
    "erme": dict(hw=2.4, seed=(150, 950, 250, 800), q=2.0, tide=4.7),
    "avon_devon": dict(hw=2.4, seed=(150, 700, 300, 1000), q=2.0, tide=4.7),
}


def river(name, info, dx=8.0):
    d = np.load(REAL / f"{name}.npz")
    h = d["h"].astype(np.float64)
    sea = d["sea"] | (h <= 0.0)
    q, surf, ocean, recv = M.route(h, sea, dx)
    ts = M.trunks(q, surf, ocean, recv, dx, n=3, min_area_km2=5.0)
    out = dict(rock=info["rock"], kind=info["kind"], q_m3s=info["q"], native_note=str(d["note"]))
    wb = 7.0 * info["q"] ** 0.5                                        # bankfull width by the map's rule
    out["bankfull_w_m"] = round(wb, 1)
    if not ts:
        return out
    t = ts[0]
    out["trunk"] = M.profile_stats(t)
    secs = M.sections(h, t, dx, a_min_km2=5.0)
    fl = np.array([s["floor"] for s in secs], float)
    w20 = np.array([s["w20"] for s in secs], float)
    w50 = np.array([s["w50"] for s in secs], float)
    side = np.array([s["side"] for s in secs], float)
    ok = np.isfinite(fl)
    out["sections"] = dict(n=int(len(secs)), floor_m_median=_r(np.nanmedian(fl)), floor_m_p25=_r(np.nanpercentile(fl, 25)),
                           floor_m_p75=_r(np.nanpercentile(fl, 75)), floor_over_bankfull=_r(np.nanmedian(fl) / wb, 2),
                           w20_m=_r(np.nanmedian(w20)), w50_m=_r(np.nanmedian(w50)), side_deg=_r(np.nanmedian(side), 1),
                           closed_share=_r(ok.mean(), 2))
    return out


def _r(v, n=0):
    v = float(v)
    return None if not np.isfinite(v) else round(v, n) if n else int(round(v))


def estuary(name, info, dx=8.0):
    h = np.load(REAL / f"{name}.npz")["h"].astype(np.float64)
    r = M.funnel_path(h, dx, info["hw"], info["seed"])
    x, W = np.array(r["x"]), np.array(r["W"])
    prof = {f"{k} km": _r(np.median(W[(x >= k * 1000 - 500) & (x < k * 1000 + 500)])) for k in (0, 1, 2, 4, 6, 8, 10, 12, 15)
            if ((x >= k * 1000 - 500) & (x < k * 1000 + 500)).any()}
    return dict(tide_m=info["tide"], hw_m=info["hw"], river_q_m3s=info["q"], W0_m=r.get("W0"), Lb_km=r.get("Lb_km"),
                length_km=r.get("length_km"), width_m_at=prof, mouth_min_m=_r(W[x < 3000].min()) if (x < 3000).any() else None)


def main(out=None):
    res = dict(rivers={}, estuaries={})
    for n, i in RIVERS.items():
        if (REAL / f"{n}.npz").exists():
            res["rivers"][n] = river(n, i)
            print(n, json.dumps(res["rivers"][n].get("sections")), res["rivers"][n].get("trunk"))
    for n, i in ESTUARIES.items():
        if (REAL / f"{n}.npz").exists():
            res["estuaries"][n] = estuary(n, i)
            print(n, res["estuaries"][n])
    txt = json.dumps(res, indent=1)
    (ROOT / "out" / "water").mkdir(parents=True, exist_ok=True)
    (ROOT / "out" / "water" / "yardsticks.json").write_text(txt)
    (ROOT / "studies" / "water" / "yardsticks.json").write_text(txt)


if __name__ == "__main__":
    main(*sys.argv[1:])
