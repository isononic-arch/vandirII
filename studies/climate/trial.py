"""Recompute the climate on a finished run's terrain, with the climate proposal on, and run the vegetation stage on it.

    python3 -m studies.climate.trial [L0.npz] [OUT_TAG]
        -> out/planet/L0_64<OUT_TAG>.npz (the same terrain, new rain, temperature and runoff)
           out/veg/veg_64<OUT_TAG>.npz

This isolates what the climate fixes do from what they later do to erosion and rivers: the terrain is unchanged, only
the climate is new. Settings come from `climate_proposal` in config/planet.yaml (VANDIR_SET may override them),
which must be switched on: VANDIR_SET="climate_proposal.enabled=true" python3 -m studies.climate.trial. PROPOSAL study; see studies/climate/README.md.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

from sim import veg
from sim.climate import climate, settings
from sim.tectonics import ROOT, load_config


def recompute(src: Path, dst: Path, log=print):
    cfg = load_config()
    if not (cfg.get("climate_proposal") or {}).get("enabled"):
        raise SystemExit('run with VANDIR_SET="climate_proposal.enabled=true" (the vegetation stage reads the same switch)')
    d = dict(np.load(src, allow_pickle=True))
    t0 = time.time()
    p, t, r = climate(d["h"], float(d["dx"]), d["lat"], regions=d["land_id"], origin=(float(d["x0"]), float(d["z0"])), **settings(cfg))
    log(f"climate in {time.time() - t0:.1f} s")
    d["rain"], d["temp"], d["runoff"] = p, t, r
    np.savez_compressed(dst, **d)
    return dst


def run_veg(l0: Path, dst: Path, log=print):
    cfg = veg.load_cfg()
    f, dx, x0, z0, _ = veg.load_l0(l0)
    t0 = time.time()
    out = veg.run(f, dx, x0, z0, cfg, log=lambda s: log(f"{time.time() - t0:6.1f}s {s}"))
    veg.save(out, dst)
    return dst


if __name__ == "__main__":
    a = sys.argv[1:]
    src = Path(a[0]) if a else ROOT / "out" / "planet" / "L0_64.npz"
    tag = a[1] if len(a) > 1 else "_climtrial"
    l0 = recompute(src, ROOT / "out" / "planet" / f"L0_64{tag}.npz")
    print(run_veg(l0, ROOT / "out" / "veg" / f"veg_64{tag}.npz"))
