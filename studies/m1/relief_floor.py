"""The relief-floor water generator (render/datapack/vandir_sea_relief) on Paper 26.3: is the floor really not flat?

Generates regions with the server, then reads the floor back from the saved files (OCEAN_FLOOR heightmaps and the
blocks themselves) and reports its spread and slopes. The same reader gives the generator's floor anywhere it is
needed offline, for the hand-over (render/handover.py).

    JAVA=... PAPER_JAR=... python3 -m studies.m1.relief_floor SERVER_DIR OUT.json rx,rz [rx,rz ...]
"""
from __future__ import annotations

import json
import shutil
import sys
import time
from pathlib import Path

import numpy as np

from render import anvil, chunks
from studies.m1.paper import Paper

PACKS = ["vandir_height", "vandir_sea_relief"]
SEED = "20261215"   # config/world.yaml seed. The generated floor depends on it, so it must be fixed


from render.handover import floor_of_region  # noqa: E402  (fast heightmap reader)


def generate(server_dir, regions, port="25572", fresh=True, world_src=None):
    server_dir = Path(server_dir)
    if fresh and server_dir.exists():
        shutil.rmtree(server_dir)
    if world_src:
        shutil.copytree(world_src, server_dir / "world", dirs_exist_ok=True)
        (server_dir / "world/session.lock").unlink(missing_ok=True)
    res = {}
    with Paper(server_dir, packs=PACKS, extra_props={"server-port": port, "level-seed": SEED}, memory="6G") as p:
        p.start()
        for rx, rz in regions:
            t = time.time()
            p.forceload(rx * 512, rz * 512, rx * 512 + 511, rz * 512 + 511)
            p.cmd("forceload remove all", wait="force", timeout=300)
            if len(regions) > 8:
                p.cmd("save-all flush", wait="Saved the game", timeout=1800)
            res[f"{rx},{rz}"] = {"forceload_s": time.time() - t}
        p.cmd("save-all flush", wait="Saved the game", timeout=1800)
        p.stop(1800)
        res["errors"] = [l for l in p.log if " ERROR" in l][:5]
    return res


def main():
    server_dir, out = sys.argv[1], sys.argv[2]
    regions = [tuple(int(v) for v in a.split(",")) for a in sys.argv[3:]]
    res = generate(server_dir, regions)
    reg = Path(server_dir) / "world/dimensions/minecraft/overworld/region"
    for rx, rz in regions:
        f = floor_of_region(reg / anvil.region_name(rx, rz))
        gy, gx = np.gradient(f)
        res[f"{rx},{rz}"].update({
            "floor_min": float(np.nanmin(f)), "floor_max": float(np.nanmax(f)),
            "floor_p5_p50_p95": [float(v) for v in np.nanpercentile(f, [5, 50, 95])],
            "share_of_columns_by_y": {int(y): float((f == y).mean()) for y in np.unique(f[~np.isnan(f)])},
            "steepest_step_between_neighbours": float(np.nanmax(np.abs(np.diff(f, axis=1)))),
            "file_bytes": (reg / anvil.region_name(rx, rz)).stat().st_size})
        np.save(Path(out).with_suffix(f".{rx}_{rz}.npy"), f)
    Path(out).write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
