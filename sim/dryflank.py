"""South-west's dry flank on an 8 m tile, in nature's order (PROPOSAL, 19 December 2026; iteration 8).

    python3 -m sim.dryflank region NAME              ->  the 8 m pass for a South-west tile (config/southwest.yaml `tiles`)
                                                         with this land's own settings (`region_set`), out/region/L1_NAME.npz
    python3 -m sim.dryflank out/region/L1_NAME.npz [lakes|gullies|fans]   ->  out/southwest/NAME_{lakes,lava,fans}.npz and the finished tile
                                                         out/region/L1_NAME_dry.npz

1. sim.saltlake: closed lakes from a water balance, playas, old shorelines, the dry old bed, the grassed lunette.
2. sim.lava_age: lava ages flow by flow, fresh flow forms, gullies kept by age.
3. sim.fans: alluvial fans where ravines leave steep ground or their valleys.

The finished tile is the regional tile with `h` replaced by the new ground, `surf` by the new lake surface, and
`vol_age` (Myr, NaN off volcanic ground) added, so `python3 -m sim.tile_chain out/region/L1_NAME_dry.npz` puts bare
lava, soil and plants on it. The regional tile itself is not changed.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

from sim import fans, gullies, lava_age, lobes, saltlake

OUT = Path(__file__).resolve().parent.parent / "out" / "southwest"


def run(tile, log=print, start="lakes"):
    """start: "lakes" (everything), "gullies" (keep lakes and lava) or "fans" (keep gullies too)."""
    name = Path(tile).stem.replace("L1_", "")
    t0 = time.time()
    if start == "lakes":
        saltlake.run(tile, log=log)
        lava_age.run(tile, OUT / f"{name}_lakes.npz", log=log)
    if start in ("lakes", "lobes") and (lobes.yaml.safe_load(lobes.CFG.read_text()).get("lobes") or {}).get("enabled"):
        lobes.run(name, log=log)                                     # the flank's top metres as lava lobes (round 5b, off)
    if start in ("lakes", "lobes", "gullies") and (gullies.yaml.safe_load(gullies.CFG.read_text()).get("gullies") or {}).get("enabled"):
        gullies.run(name, log=log)                                   # drainage gullies on the lava ground (round 5)
    fans.run(tile, OUT / f"{name}_lava.npz", log=log)
    t = dict(np.load(tile))
    lk, lv, fa = (np.load(OUT / f"{name}_{k}.npz") for k in ("lakes", "lava", "fans"))
    h = fa["h"].astype(np.float32)
    t["h"] = h
    t["surf"] = np.where(lk["lake"], lk["surf"], np.where(lk["basin"], h, np.maximum(t["surf"], h))).astype(np.float32)
    if "riv_lake" in t:                                              # the 64 m lakes' outline: only today's water stays a lake
        t["riv_lake"] = np.where(lk["basin"] & ~lk["lake"], 0, t["riv_lake"]).astype(t["riv_lake"].dtype)
    t["vol_age"] = np.where(np.isfinite(lv["age_ka"]), lv["age_ka"] / 1000.0, np.nan).astype(np.float32)
    out = Path(tile).with_name(f"L1_{name}_dry.npz")
    np.savez_compressed(out, **t)
    src = Path(tile).with_suffix(".json")
    if src.exists():                                                 # the tile chain reads the box from it
        out.with_suffix(".json").write_text(src.read_text())
    log(f"wrote {out} in {time.time() - t0:.0f} s")
    return out


def region(name, log=print):
    """The regional pass with South-west's own settings (`region_over` in config/southwest.yaml) laid over the shared
    ones, and consequent ravines seeded on old ground between refinement and relief (sim/ravines.py), through the pass's
    own saved state. sim/region.py itself is unchanged."""
    import yaml
    from sim import ravines
    from sim import region as R
    from sim.tectonics import load_config
    sw = yaml.safe_load((OUT.parent.parent / "config" / "southwest.yaml").read_text())
    cfg = load_config()

    def lay(base, over):
        for k, v in over.items():
            if isinstance(v, dict):
                lay(base.setdefault(k, {}), v)
            else:
                base[k] = v
    over = sw.get("south_region_over", {}) if name.startswith("s_") else sw.get("region_over", {})
    lay(cfg["region"], over)
    box = tuple(float(v) for v in sw["tiles"][name])
    if name.startswith("s_") or not (sw.get("ravines") or {}).get("seed"):
        return R.run(name, box, cfg, log=log)                        # no seeding: one plain run (VANDIR_NO_STATE works)
    R.run(name, box, cfg, stop="refine", log=log)
    st_path = R.state_path(None, name, "refine")
    st = dict(np.load(st_path))
    dx = int(st["dx"])
    from sim.grid import Grid
    g = Grid.load()
    x0, z0 = g.x0 + int(st["origin"][1]) * dx, g.z0 + int(st["origin"][0]) * dx
    if (sw.get("ravines") or {}).get("seed", True) and not name.startswith("s_"):
        h = st["h"].astype(np.float64)
        ravines.seed(h, float(cfg["run"]["base_level_m"]), dx, x0, z0, sw["ravines"], log=log)
        st["h"] = h
        np.savez_compressed(st_path, **st)
    return R.run(name, box, cfg, resume="refine", log=log)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    if sys.argv[1] == "region":
        region(sys.argv[2])
    else:
        run(sys.argv[1], start=sys.argv[2] if len(sys.argv) > 2 else "lakes")
