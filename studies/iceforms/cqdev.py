"""Development harness for the cirque candidates: cut the base and lay troughs and fjords once, cache, then try cirques only.

    python3 -m studies.iceforms.cqdev prep x0,x1,y0,y1 NAME
    python3 -m studies.iceforms.cqdev run NAME rule|stamp OUTNAME   -> out/iceforms/L1_<OUTNAME>.npz (same layout as sim.iceforms)
"""
import pickle
import sys
import time

import numpy as np

from sim import iceforms as IF


def prep(box, name):
    cfg = IF.load_cfg()
    t = IF.cut(box, cfg)
    t["seed"] = int(cfg["seed"])
    h, sed = t["h64"].astype(np.float64).copy(), t["sed"].astype(np.float64).copy()
    rep = {}
    recv, area, _ = IF.flow(h, t["ocean"], t["dx"])
    h, sed, tf = IF.troughs(t, h, sed, area, cfg["troughs"], rep)
    h, sill = IF.fjords(t, h, cfg["fjords"], rep)
    t.pop("world")
    pickle.dump(dict(t=t, h=h, sed=sed, area=area, tf=tf, sill=sill, box=box), open(f"/tmp/cq_{name}.pkl", "wb"), protocol=4)


def run(name, method, out, cfgover=None):
    d = pickle.load(open(f"/tmp/cq_{name}.pkl", "rb"))
    t = d["t"]
    cfg = IF.load_cfg()
    c = cfg["cirques"]
    c["method"] = method
    import json, os
    c.update(json.loads(os.environ.get("CQ_OVER", "{}")))        # e.g. {"keep_share": 1.0, "rise_min_m": 150} to get more sites
    for k, v in (cfgover or {}).items():
        c["stamp"][k] = v
    rep = {}
    t0 = time.time()
    ela = IF.ela_ice_age(t, c.get("ela_share", 0.7))
    sites = IF.cirque_sites(t, d["h"], d["area"], ela, c)
    if method == "stamp":
        from sim import cirquestamp as CS
        h, sed, floor, info = CS.stamp(t, d["h"].copy(), d["sed"].copy(), sites, c, rep, area=d["area"])
    else:
        h, sed, floor, info = IF.cirques(t, d["h"].copy(), d["sed"].copy(), d["area"], c, rep)
    from sim.cirquestamp import measure_carve
    meas = measure_carve(d["h"], h, sites, t["XX"], t["YY"])
    stats_path = f"/tmp/cq_meas_{out}.json"
    import json as _j
    _j.dump(meas, open(stats_path, "w"))
    print(f"{method}: {len(info)} cirques in {time.time() - t0:.1f} s, peak {IF.peak_gb():.1f} GB")
    # the remaining stages, as in apply, to finish a picture
    keep = dict(trough_fill=d["tf"], sill=d["sill"], cirque_floor=floor)
    class W:  # world is only needed for rock units in save: rebuild
        pass
    from sim.tectonics import World
    halo = t["halo_km"]
    b = d["box"]
    x0, x1, y0, y1 = b[0] - halo, b[1] + halo, b[2] - halo, b[3] + halo
    t["world"] = World(t["dx"], box=(x0 - 1.1, x1 + 1.1, y0 - 1.1, y1 + 1.1))
    w8 = t["world"]
    a, bb = (t["z0"] - w8.z0) // t["dx"], (t["x0"] - w8.x0) // t["dx"]
    ny, nx = h.shape
    t["sl8"] = (slice(int(a), int(a) + ny), slice(int(bb), int(bb) + nx))
    sw = np.zeros(h.shape)
    h, sed, sdz, sw = IF.scour(t, h, sed, cfg["scour"], rep)
    keep["scour"] = sw
    h, sed, keep["moraine"], keep["kettle"] = IF.deposits(t, h, sed, cfg["deposits"], rep)
    h, surf, lake = IF.water(t, h, cfg["water"], rep)
    bare = IF.bare_rock(t, h, sed, lake, sw, sdz, cfg["bare"])
    sl = IF.inner(t)
    stats = dict(report=dict(cirques=info))
    print(IF.save(out, t, h, sed, surf, lake, bare, keep, sl, stats))
    return info


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "prep":
        prep(tuple(float(v) for v in a[1].split(",")), a[2])
    else:
        run(a[1], a[2], a[3])
