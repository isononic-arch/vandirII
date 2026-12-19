"""Run the 8 m regional pass on an island tile with the islands' own settings, then the reef step (PROPOSAL).

    python3 -m sim.islands_region x0,x1,y0,y1 NAME [--land LAND] [--no-reef]

The settings in the `region8:` block of config/islands.yaml are laid over config/planet.yaml for this run only (the same
way VANDIR_SET does), so West's tiles and the 64 m map are untouched. Then sim/reef8.py runs on the saved tile.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]


def overrides(land=None):
    y = yaml.safe_load(open(ROOT / "config" / "islands.yaml"))
    c = dict(y.get("region8", {}))
    if land:
        c.update(y.get("region8_lands", {}).get(land, {}))
    return ",".join(f"{k}={v}" for k, v in c.items())


def main(argv):
    if len(argv) < 2:
        sys.exit(__doc__)
    box, name = argv[0], argv[1]
    env = dict(os.environ)
    land = argv[argv.index("--land") + 1] if "--land" in argv else None
    env["VANDIR_SET"] = ",".join(filter(None, [overrides(land), env.get("VANDIR_SET", "")]))
    subprocess.run([sys.executable, "-m", "sim.region", "west", box, name], env=env, check=True, cwd=ROOT)
    if "--no-reef" not in argv:
        tag = env.get("VANDIR_TAG", "")
        subprocess.run([sys.executable, "-m", "sim.reef8", str(ROOT / "out" / "region" / f"L1_{name}{tag}.npz")], check=True, cwd=ROOT)


if __name__ == "__main__":
    main(sys.argv[1:])
