"""Is everything outside the cold island's box still the agreed whole map? PROPOSAL (19 December 2026), for the lead to take
or leave; base_fingerprint.json and fingerprint.py are not changed.

    python3 -m studies.planet.fingerprint_outside [run.npz]            # compare: "SAME outside the cold island" or not
    python3 -m studies.planet.fingerprint_outside AGREED.npz --write   # write the reference from the agreed map

The reference (base_fingerprint_outside_cold_island.json) holds a checksum of each main array with the island's box
(run.boxes.cold_island in config/planet.yaml, x -121 to -100, y -96 to -72 world km) blanked, and each existing land's
area and highest point. A map with the island on passes when every one matches: nothing outside the box has moved.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

REF = Path(__file__).with_name("base_fingerprint_outside_cold_island.json")
KEYS = ("h", "sed", "units", "rain", "temp", "ocean", "land_id", "q", "runoff")
BOX = (-121.0, -100.0, -96.0, -72.0)


def outside(a):
    dx, x0, z0 = float(a["dx"]), float(a["x0"]), float(a["z0"])
    ny, nx = a["h"].shape
    xk = (x0 + dx * (np.arange(nx) + 0.5)) / 1000.0
    zk = (z0 + dx * (np.arange(ny) + 0.5)) / 1000.0
    return ~(((xk[None, :] >= BOX[0]) & (xk[None, :] <= BOX[1])) & ((zk[:, None] >= BOX[2]) & (zk[:, None] <= BOX[3])))


def fingerprint(path):
    a = np.load(path)
    keep = outside(a)
    out = {"box_km": list(BOX), "arrays": {}}
    for k in KEYS:
        if k in a.files:
            v = np.ascontiguousarray(np.where(keep, a[k], np.zeros((), a[k].dtype)))
            out["arrays"][k] = hashlib.sha256(v.tobytes()).hexdigest()[:16]
    h, cell = a["h"], float(a["dx"]) ** 2 / 1e6
    out["land_km2_outside"] = round(float(((h > 0) & keep).sum()) * cell, 1)
    lid = a["land_id"]
    out["lands"] = {}
    for i, n in enumerate(str(x) for x in a["lands"]):
        m = (lid == i) & (h > 0) & keep
        if m.any():
            out["lands"][n] = [round(float(m.sum()) * cell, 1), round(float(h[m].max()), 1)]
    return out


if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if x != "--write"]
    path = args[0] if args else "out/planet/L0_64.npz"
    fp = fingerprint(path)
    print(json.dumps(fp, indent=1))
    if "--write" in sys.argv:
        REF.write_text(json.dumps(fp, indent=1) + "\n")
        print(f"written: {REF}")
        sys.exit(0)
    want = json.loads(REF.read_text())
    d = [f"array {k}" for k in want["arrays"] if fp["arrays"].get(k) != want["arrays"][k]]
    if fp["land_km2_outside"] != want["land_km2_outside"]:
        d.append(f"land outside the box {fp['land_km2_outside']} km2, agreed {want['land_km2_outside']}")
    for n, v in want["lands"].items():
        if fp["lands"].get(n) != v:
            d.append(f"{n}: {fp['lands'].get(n)}, agreed {v} (km2, highest m)")
    print("SAME outside the cold island" if not d else "DIFFERENT outside the cold island:\n  " + "\n  ".join(d))
    sys.exit(1 if d else 0)
