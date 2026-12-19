"""South-west's dry flank on an 8 m tile, in nature's order (PROPOSAL, 19 December 2026; iteration 8).

    python3 -m sim.dryflank region NAME              ->  the 8 m pass for a South-west tile (config/southwest.yaml `tiles`)
                                                         with this land's own settings (`region_set`), out/region/L1_NAME.npz
    python3 -m sim.dryflank out/region/L1_NAME.npz   ->  out/southwest/NAME_{lakes,lava,fans}.npz and the finished tile
                                                         out/region/L1_NAME_dry.npz

1. sim.saltlake: closed lakes from a water balance, playas, old shorelines, the gypsum lunette.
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

from sim import fans, lava_age, saltlake

OUT = Path(__file__).resolve().parent.parent / "out" / "southwest"


def run(tile, log=print):
    name = Path(tile).stem.replace("L1_", "")
    t0 = time.time()
    saltlake.run(tile, log=log)
    lava_age.run(tile, OUT / f"{name}_lakes.npz", log=log)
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


def region(name):
    """The regional pass with South-west's own settings laid over the shared ones (sim/region.py itself unchanged)."""
    import os
    import subprocess
    import yaml
    cfg = yaml.safe_load((OUT.parent.parent / "config" / "southwest.yaml").read_text())
    box = ",".join(str(v) for v in cfg["tiles"][name])
    env = dict(os.environ)
    env["VANDIR_SET"] = ",".join(filter(None, [env.get("VANDIR_SET", ""), cfg.get("region_set", "")]))
    return subprocess.run([sys.executable, "-m", "sim.region", "west", box, name], env=env, check=True)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    if sys.argv[1] == "region":
        region(sys.argv[2])
    else:
        run(sys.argv[1])
