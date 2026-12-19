"""What switching the cold island on changes on every other land (PROPOSAL; the lead's whole-map trial, 19 December).

    python3 -m studies.layout.cold_island.trial_diff AGREED_DIR COLD_DIR [OUT.json]

Each DIR holds L0_64.npz (the whole map) and the chain's coast/, soil/, veg/ folders (coast/tides_64.npz too).
Outside the island's box (x -121 to -100, y -96 to -72 world km), for every existing land (cells the agreed map
gives to it) and for the open sea (no land), it counts the cells where each array differs and the largest difference.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

BOX = (-121.0, -100.0, -96.0, -72.0)
LANDS = ["north", "west", "vincentia", "east", "southwest", "arc", "kostati", "south", "outer_ring", "middle_isles"]


def groups(d):
    dx, x0, z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
    ny, nx = d["h"].shape
    xk = (x0 + dx * (np.arange(nx) + 0.5)) / 1000.0
    zk = (z0 + dx * (np.arange(ny) + 0.5)) / 1000.0
    inbox = ((xk[None, :] >= BOX[0]) & (xk[None, :] <= BOX[1])) & ((zk[:, None] >= BOX[2]) & (zk[:, None] <= BOX[3]))
    lid = d["land_id"]
    names = [str(n) for n in d["lands"]]
    g = {n: (lid == names.index(n)) & ~inbox for n in LANDS}
    g["open_sea"] = (lid == 255) & ~inbox
    g["ALL outside box"] = ~inbox
    g["inside box"] = inbox
    return g


def compare(a, b, G, out, label):
    a = np.asarray(a)
    b = np.asarray(b)
    if a.shape != b.shape:
        out[label] = f"shapes differ {a.shape} {b.shape}"
        return
    if a.dtype == bool or b.dtype == bool:
        diff = (a != b).astype(np.float32)
    else:
        a64, b64 = a.astype(np.float64), b.astype(np.float64)
        diff = np.where(np.isnan(a64) & np.isnan(b64), 0.0, np.abs(a64 - b64))
        diff = np.where(np.isnan(diff), np.inf, diff)
    if diff.ndim == 3:                                   # a stack (shares): the largest change over its layers
        diff = diff.max(0)
    row = {}
    for n, m in G.items():
        dm = diff[m]
        c = int((dm > 0).sum())
        row[n] = [c, float(dm.max()) if c else 0.0]
    out[label] = row


def stage_grid(v, key, shape):
    """A per-cell vector (or K x n stack) of the vegetation stage back on the grid."""
    flat = v["flat"]
    vec = v[key]
    if vec.ndim == 2:
        g = np.zeros((vec.shape[0],) + tuple(shape), np.float32)
        g.reshape(vec.shape[0], -1)[:, flat] = vec
        return g
    g = np.zeros(tuple(shape), np.float32)
    g.ravel()[flat] = vec
    return g


def main(argv):
    A, B = Path(argv[0]), Path(argv[1])
    da, db = np.load(A / "L0_64.npz"), np.load(B / "L0_64.npz")
    G = groups(da)
    out = {}
    for k in ("h", "sed", "ocean", "q", "surf", "rain", "temp", "runoff", "units", "riv_class", "ice_max", "ice_till"):
        if k in da.files and k in db.files:
            compare(da[k], db[k], G, out, "planet:" + k)
    shape = da["h"].shape
    for stage, fname in (("tides", "coast/tides_64.npz"), ("coast", "coast/coast_64.npz"), ("soil", "soil/soil_64.npz"),
                         ("glacial", "soil/glacial_64.npz")):
        pa, pb = A / fname, B / fname
        if not (pa.exists() and pb.exists()):
            continue
        sa, sb = np.load(pa), np.load(pb)
        for k in sa.files:
            if k in sb.files and sa[k].ndim >= 2 and tuple(sa[k].shape[-2:]) == tuple(shape):
                compare(sa[k], sb[k], G, out, f"{stage}:{k}")
    pa, pb = A / "veg/veg_64.npz", B / "veg/veg_64.npz"
    if pa.exists() and pb.exists():
        va, vb = np.load(pa), np.load(pb)
        for k in ("mix", "canopy", "height"):
            compare(stage_grid(va, k, shape), stage_grid(vb, k, shape), G, out, "veg:" + k)
    js = json.dumps(out, indent=1)
    if len(argv) > 2:
        Path(argv[2]).write_text(js)
    for label, row in out.items():
        if isinstance(row, str):
            print(label, row)
            continue
        nz = {n: v for n, v in row.items() if v[0] and n != "inside box"}
        print(f"{label:28s} outside box: {row['ALL outside box'][0]:9d} cells, max {row['ALL outside box'][1]:.4g}" +
              ("" if not nz else "   " + ", ".join(f"{n} {v[0]} ({v[1]:.3g})" for n, v in nz.items() if n != "ALL outside box")))


if __name__ == "__main__":
    main(sys.argv[1:])
