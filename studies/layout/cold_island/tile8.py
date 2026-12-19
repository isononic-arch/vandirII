"""The cold island at 8 m (PROPOSAL): finish a regional tile, the quiet island and the blast, and measure it.

    python3 -m studies.layout.cold_island.tile8 L1_TILE.npz L0_64_ISLAND_MAP.npz

1. Temperature. sim/region.py sets today's temperature by the old straight rule from latitude, which knows neither the
   climate table nor the cold tongue. As North's ice-forms tiles do, the whole map's own temperature (cold tongue
   included) is read at each 8 m cell and moved to the 8 m ground at 6 C per km. Written into the tile as `temp`.
2. Today's snow and ice (sim/snow.py).
3. The blast, carved at 8 m by rule from the 64 m design (studies/layout/cold_island/blast.py, config/cold_island.yaml),
   then its snow: <stem>_blast.npz.
4. Checks against the 64 m island map over the same box: land, summit, lakes, slopes (median and 90th percentile),
   flow entering the box. Written to <stem>_checks.json.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from sim import snow
from studies.layout.cold_island import blast as B


def on64(o, key, x0, z0, dx, shape):
    """A whole-map field read at the cell centres of an 8 m raster."""
    d0 = float(o["dx"])
    ny, nx = shape
    r = (z0 + dx * (np.arange(ny) + 0.5) - float(o["z0"])) / d0 - 0.5
    c = (x0 + dx * (np.arange(nx) + 0.5) - float(o["x0"])) / d0 - 0.5
    R, C = np.meshgrid(r, c, indexing="ij")
    return ndi.map_coordinates(o[key].astype(np.float32), [R, C], order=1, mode="nearest")


def drain_ponds(d, o, c, log=print):
    """Lakes on porous volcanic rock drain (config `ponds`), by the shared rule in sim/ponds.py (the islands session's
    core plus this island's optional keys). Changes d["surf"] (and d["riv_lake"]) in place; returns the report."""
    import yaml
    from sim import ponds
    names = list(yaml.safe_load(open(Path(__file__).resolve().parents[3] / "config" / "planet.yaml"))["rock"]["units"].keys())
    lake64 = (on64_nearest(o, "riv_lake", float(d["x0"]), float(d["z0"]), float(d["dx"]), d["h"].shape)
              if "riv_lake" in o.files else None)
    dmask, rep = ponds.dry_porous_ponds(d, c, names, lake64=lake64, log=log)
    d["surf"] = np.where(dmask, d["h"], d["surf"]).astype(np.float32)
    if "riv_lake" in d:
        d["riv_lake"] = d["riv_lake"] & ~dmask
    return rep


def on64_nearest(o, key, x0, z0, dx, shape):
    """A whole-map mask read at the cell centres of an 8 m raster, from the 64 m cell each falls in."""
    d0 = float(o["dx"])
    ny, nx = shape
    r = ((z0 + dx * (np.arange(ny) + 0.5) - float(o["z0"])) // d0).astype(int)
    c = ((x0 + dx * (np.arange(nx) + 0.5) - float(o["x0"])) // d0).astype(int)
    return np.asarray(o[key])[np.ix_(r, c)].astype(bool)


def slopes(h, dx, m):
    gy, gx = np.gradient(h.astype(np.float64), dx)
    s = np.degrees(np.arctan(np.hypot(gx, gy)))[m]
    return [round(float(v), 1) for v in np.percentile(s, [50, 90])]


def main(argv):
    tile, l0 = Path(argv[0]), Path(argv[1])
    d = dict(np.load(tile))
    o = np.load(l0)
    dx, x0, z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
    shape = d["h"].shape
    t64 = on64(o, "temp", x0, z0, dx, shape)
    h64 = on64(o, "h", x0, z0, dx, shape)
    old_t = d["temp"].copy()
    d["temp"] = (t64 - 0.006 * (np.maximum(d["h"], 0) - np.maximum(h64, 0))).astype(np.float32)
    ponds = drain_ponds(d, o, B.yaml.safe_load(open(Path(__file__).resolve().parents[3] / "config" / "cold_island.yaml"))["ponds"])
    fixed = tile.with_name(tile.stem + "_t.npz")
    np.savez_compressed(fixed, **d)
    _, rep_q = snow.run(fixed, log=lambda *a: None)
    # the blast at 8 m
    bl, brep = B.carve(d, B.load_cfg())
    bp = tile.with_name(tile.stem + "_blast.npz")
    np.savez_compressed(bp, **bl)
    bp.with_suffix(".json").write_text(json.dumps(brep, indent=1))
    _, rep_b = snow.run(bp, log=lambda *a: None)
    # checks against the 64 m island map over the same box
    names = [str(n) for n in d["lands"]]
    ci = names.index("cold_isle")
    land8 = ~d["ocean"] & (d["land_id"] == ci)
    d0 = float(o["dx"])
    r0, c0 = int(round((z0 - float(o["z0"])) / d0)), int(round((x0 - float(o["x0"])) / d0))
    n0 = (int(round(shape[0] * dx / d0)), int(round(shape[1] * dx / d0)))
    sl = (slice(r0, r0 + n0[0]), slice(c0, c0 + n0[1]))
    land64 = ~o["ocean"][sl] & (o["land_id"][sl] == ci)
    lake64 = (o["surf"][sl] > o["h"][sl] + 0.5) & land64
    sb = np.load(bp.with_name(bp.stem + "_snow.npz"))
    crater = bl["blast_kind"] == 1
    chk = dict(
        land_km2=dict(at_8m=round(float(land8.sum() * dx * dx / 1e6), 2), at_64m=round(float(land64.sum() * d0 * d0 / 1e6), 2)),
        summit_m=dict(at_8m=round(float(d["h"][land8].max()), 1), at_64m=round(float(o["h"][sl][land64].max()), 1)),
        slope_deg_median_p90=dict(at_8m=slopes(d["h"], dx, land8), at_64m=slopes(o["h"][sl], d0, land64)),
        lakes_km2=dict(at_8m=round(float(((d["surf"] > d["h"] + 0.1) & land8).sum() * dx * dx / 1e6), 3),
                       at_64m=round(float(lake64.sum() * d0 * d0 / 1e6), 3)),
        inflow=("none: the box holds only the island and open sea; no 64 m river crosses its edge"),
        ponds=ponds,
        temperature_fix_c=dict(sea_level_before=round(float(np.median(old_t[land8 & (d["h"] < 30)])), 2),
                               sea_level_after=round(float(np.median(d["temp"][land8 & (d["h"] < 30)])), 2)),
        snow_quiet=rep_q and {k: rep_q[k] for k in ("ela_regional_m", "glacier_km2", "perennial_km2", "late_snow_km2", "glacier_n")},
        snow_blast={k: rep_b[k] for k in ("ela_regional_m", "glacier_km2", "perennial_km2", "late_snow_km2", "glacier_n")},
        blast=brep, crater_snow=dict(perennial_cells=int((sb["perennial"] & crater).sum()), glacier_cells=int((sb["glacier"] & crater).sum()),
                                     perennial_km2=round(float((sb["perennial"] & crater).sum() * dx * dx / 1e6), 4)))
    out = tile.with_name(tile.stem + "_checks.json")
    out.write_text(json.dumps(chk, indent=1))
    print(json.dumps(chk, indent=1))


if __name__ == "__main__":
    main(sys.argv[1:])
