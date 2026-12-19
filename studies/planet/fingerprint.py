"""Is this the agreed whole map? python3 -m studies.planet.fingerprint [run.npz] [--write]

Prints a short fingerprint of a 64 m run file (default out/planet/L0_64.npz): a checksum of each main array, the land
area, and each land's area and highest point. Without --write it compares them with studies/planet/base_fingerprint.json,
the map Nick has seen, and exits 1 if anything differs. Every session checks its rebuild with this before it builds on
it; --write is for the lead, after Nick has agreed a change to the 64 m map.

Why it exists: on 19 December 2026 two side sessions rebuilt the map from the same code and got a slightly different
continent (land 8,051 km2 against 8,037), because a kernel change made for the 8 m pass had altered the 256 m and 128 m
stages of the whole-map build. The check that was run then used a small island box, which did not show it."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

BASE = Path(__file__).with_name("base_fingerprint.json")
KEYS = ("h", "sed", "units", "rain", "temp", "ocean", "land_id")


def fingerprint(path):
    a = np.load(path)
    out = {"arrays": {k: hashlib.sha256(np.ascontiguousarray(a[k]).tobytes()).hexdigest()[:16] for k in KEYS if k in a.files}}
    h, cell = a["h"], float(a["dx"]) ** 2 / 1e6
    out["shape"] = list(h.shape)
    out["land_km2"] = round(float((h > 0).sum()) * cell, 1)
    if "land_id" in a.files and "lands" in a.files:
        lid = a["land_id"]
        out["lands"] = {}
        for i, n in enumerate(str(x) for x in a["lands"]):
            m = (lid == i) & (h > 0)
            if m.any():
                out["lands"][n] = [round(float(m.sum()) * cell, 1), round(float(h[m].max()), 1)]
    return out


def differences(got, want):
    d = [f"array {k}" for k in want["arrays"] if got["arrays"].get(k) != want["arrays"][k]]
    if got["land_km2"] != want["land_km2"]:
        d.append(f"land {got['land_km2']} km2, agreed {want['land_km2']}")
    for n, v in want.get("lands", {}).items():
        g = got.get("lands", {}).get(n)
        if g != v:
            d.append(f"{n}: {g}, agreed {v} (km2, highest m)")
    return d


if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if x != "--write"]
    path = args[0] if args else "out/planet/L0_64.npz"
    fp = fingerprint(path)
    print(json.dumps(fp, indent=1))
    if "--write" in sys.argv:
        BASE.write_text(json.dumps(fp, indent=1) + "\n")
        print(f"written: {BASE}")
    else:
        d = differences(fp, json.loads(BASE.read_text()))
        print("SAME as the agreed map" if not d else "DIFFERENT from the agreed map:\n  " + "\n  ".join(d))
        sys.exit(1 if d else 0)
