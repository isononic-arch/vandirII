"""The chain (tides, coast, soil, vegetation) for a map with the cold island laid in (PROPOSAL, 19 December 2026).

    python3 -m studies.layout.cold_island.compose_chain AGREED_DIR ISLAND_DIR OUT_DIR

AGREED_DIR holds the agreed map's chain outputs (coast/, soil/, veg/); ISLAND_DIR the chain run on the map with the island
laid in (sim/planet.py, run_with_overlays). OUT_DIR gets every output with the agreed values everywhere outside the island's
box and the island map's values inside the box's inner part (past the 2.5 km feathered ring of open sea), as the 64 m map
itself is laid in. Before composing, it prints, one line per stage, how much the island truly changes outside its box
when the chain is solved over the whole map (tides, waves and anything else solved over the whole grid): the part left
out on purpose.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

from sim.planet import overlay_weight
from studies.layout.cold_island.trial_diff import BOX, LANDS

FEATHER_KM = 2.5
FILES = ("coast/tides_64.npz", "coast/coast_64.npz", "soil/glacial_64.npz", "soil/soil_64.npz")


def inner_mask(shape, dx, x0, z0):
    return overlay_weight(shape, dx, x0, z0, BOX, FEATHER_KM) >= 1


def outside_mask(shape, dx, x0, z0):
    return overlay_weight(shape, dx, x0, z0, BOX, FEATHER_KM) == 0


def report(label, a, b, out_m, lid, names):
    a = np.asarray(a); b = np.asarray(b)
    if a.dtype == bool or b.dtype == bool or a.dtype.kind in "iu":
        diff = (a != b).astype(np.float32)
    else:
        diff = np.abs(a.astype(np.float64) - b.astype(np.float64))
        diff = np.where(np.isnan(diff), 0.0, diff)
    if diff.ndim == 3:
        diff = diff.max(0)
    m = out_m & (diff > 0)
    per = {n: int((m & (lid == names.index(n))).sum()) for n in LANDS if n in names}
    worst = ", ".join(f"{n} {c}" for n, c in sorted(per.items(), key=lambda t: -t[1])[:4] if c)
    print(f"  {label:32s} outside the box: {int(m.sum()):9d} cells, largest {float(diff[out_m].max()) if out_m.any() else 0:.4g}"
          + (f"   ({worst})" if worst else ""))


def main(argv):
    A, B, O = (Path(x) for x in argv[:3])
    l0 = np.load(B / "L0_64.npz") if (B / "L0_64.npz").exists() else np.load(A / "L0_64.npz")
    dx, x0, z0 = float(l0["dx"]), float(l0["x0"]), float(l0["z0"])
    shape = l0["h"].shape
    names = [str(n) for n in l0["lands"]]
    lid = l0["land_id"]
    inner, out_m = inner_mask(shape, dx, x0, z0), outside_mask(shape, dx, x0, z0)
    print("The island's true effect outside its box when the chain is solved over the whole map (left out on purpose):")
    for f in FILES:
        pa, pb = A / f, B / f
        if not (pa.exists() and pb.exists()):
            print(f"  {f}: missing"); continue
        da, db = dict(np.load(pa)), dict(np.load(pb))
        res = {}
        for k, va in da.items():
            vb = db.get(k)
            if vb is None or np.ndim(va) < 2 or tuple(np.shape(va)[-2:]) != tuple(shape):
                res[k] = va                                  # not a map: the agreed one
                continue
            report(f"{f.split('/')[1][:-7]}:{k}", va, vb, out_m, lid, names)
            m = np.broadcast_to(inner, np.shape(va))
            res[k] = np.where(m, vb, va).astype(va.dtype)
        (O / f).parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(O / f, **res)
    # vegetation: per-cell vectors over its domain cells (`flat`)
    pa, pb = A / "veg/veg_64.npz", B / "veg/veg_64.npz"
    if pa.exists() and pb.exists():
        va, vb = dict(np.load(pa)), dict(np.load(pb))
        fa, fb = va["flat"], vb["flat"]
        ina, inb = inner.ravel()[fa], inner.ravel()[fb]
        oa, ob = out_m.ravel()[fa], out_m.ravel()[fb]
        common = np.intersect1d(fa[oa], fb[ob])
        ia, ib = np.searchsorted(fa, common), np.searchsorted(fb, common)
        for k in ("mix", "canopy", "height"):
            x, y = va[k][..., ia], vb[k][..., ib]
            d = np.abs(x.astype(np.float64) - y.astype(np.float64))
            d = d.max(0) if d.ndim == 2 else d
            print(f"  {'veg:' + k:32s} outside the box: {int((d > 0).sum()):9d} cells, largest {float(d.max()) if d.size else 0:.4g}")
        keep_a, keep_b = ~ina, inb
        flat = np.concatenate([fa[keep_a], fb[keep_b]])
        order = np.argsort(flat, kind="stable")
        res = {}
        for k, v in va.items():
            if np.ndim(v) >= 1 and np.shape(v)[-1] == fa.size and k != "names":
                w = vb[k]
                res[k] = np.concatenate([v[..., keep_a], w[..., keep_b]], axis=-1)[..., order]
            else:
                res[k] = v
        res["flat"] = flat[order]
        (O / "veg").mkdir(parents=True, exist_ok=True)
        np.savez_compressed(O / "veg/veg_64.npz", **res)
    print(f"composed: {O}")


if __name__ == "__main__":
    main(sys.argv[1:])
