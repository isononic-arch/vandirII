"""Load the M1 test world in a headless Paper 26.3 server and check it.

1. Copy the written regions into a world Paper created with the height pack and a sea generator.
2. Force-load sample regions (summit, land, coast, shallow sea, the ring and the generated sea beyond it).
3. Ask the server for blocks at known positions (`execute if block`) and compare with what the writer meant.
4. Save, then measure the regions as Paper re-saved them (with light) and the time to load and light them.

    JAVA=.../java PAPER_JAR=.../paper-26.3-277.jar python3 -m studies.m1.verify SRC_WORLD REGION_DIR SERVER_DIR OUT.json
"""
from __future__ import annotations

import json
import shutil
import sys
import time
from pathlib import Path

import numpy as np

from render import anvil, chunks
from render import testworld as tw
from studies.m1.paper import Paper

SAMPLES = {
    "summit": (-136, 33),
    "high mountain": (-145, 39),
    "land below 900 m": (-154, 47),
    "coast": (-155, 49),
    "shallow sea": (-158, 53),
    "ring (generator floor)": (-162, 53),
}


def expected_columns(rx, rz, ring):
    t = tw.terrain(tw.Map(), rx, rz, ring)
    return t, tw.columns(t)


def main():
    src_world, region_dir, server_dir, out = sys.argv[1:5]
    server_dir = Path(server_dir)
    if server_dir.exists():
        shutil.rmtree(server_dir)
    server_dir.mkdir(parents=True)
    shutil.copytree(src_world, server_dir / "world")
    reg = server_dir / "world/dimensions/minecraft/overworld/region"
    shutil.rmtree(reg)
    reg.mkdir()
    for f in Path(region_dir).glob("*.mca"):
        shutil.copy(f, reg / f.name)
    for f in ("session.lock",):
        (server_dir / "world" / f).unlink(missing_ok=True)
    strip, ring = tw.strip_regions()
    ring = set(ring)
    rng = np.random.default_rng(5)
    res = {"samples": {}, "errors": []}
    with Paper(server_dir, packs=["vandir_height", "vandir_sea_preset"], memory="8G") as p:
        t = time.time()
        p.start()
        res["start_s"] = time.time() - t
        for name, (rx, rz) in SAMPLES.items():
            x0, z0 = rx * 512, rz * 512
            t = time.time()
            p.forceload(x0, z0, x0 + 511, z0 + 511)
            p.cmd("execute if loaded %d 0 %d" % (x0 + 511, z0 + 511), wait="Test", timeout=900)
            load_s = time.time() - t
            tt, cols = expected_columns(rx, rz, (rx, rz) in ring)
            checks, ok = [], 0
            for _ in range(12):
                lx, lz = (int(v) for v in rng.integers(0, 512, 2))
                top = int(tt["top"][lz, lx])
                for y in (chunks.MIN_Y, top - 4, top - 1, top, top + 1, max(top, 63) + 1):
                    want = tw.STATES[int(cols.layer(y, 1)[0, lz, lx])]
                    got = p.test_block(x0 + lx, y, z0 + lz, want)
                    ok += got
                    if not got:
                        checks.append((x0 + lx, y, z0 + lz, want))
            res["samples"][name] = {"region": [rx, rz], "load_and_light_s": load_s, "checks": 72, "passed": ok,
                                    "failed": checks[:10]}
            print(name, res["samples"][name], flush=True)
        # the join: the generated chunk just west of the ring's west edge, and the ring's own edge column
        gx, gz = -163 * 512 + 500, 53 * 512 + 100
        p.forceload(gx - 20, gz, gx + 20, gz)
        join = {}
        for x in (gx, -162 * 512 + 3):
            for y, b in ((-64, "minecraft:bedrock"), (-53, "minecraft:sand"), (-52, "minecraft:sand"),
                         (-51, "minecraft:water"), (63, "minecraft:water"), (64, "minecraft:air")):
                join[f"{x},{y},{gz} {b}"] = p.test_block(x, y, gz, b)
        res["join"] = join
        t = time.time()
        p.cmd("save-all flush", wait="Saved the game", timeout=1800)
        res["save_s"] = time.time() - t
        p.stop(1800)
        res["errors"] = [l for l in p.errors() if not any(k in l for k in (
            "ROOT", "root", "OFFLINE", "online", "hackers", "authenticate", "****", "madelinemiller"))]
    sizes = {}
    for name, (rx, rz) in SAMPLES.items():
        f = reg / anvil.region_name(rx, rz)
        raw = anvil.read_region(f)
        sizes[name] = {"file": f.stat().st_size, "chunks": len(raw)}
    res["resaved_sizes"] = sizes
    Path(out).write_text(json.dumps(res, indent=1))
    print(json.dumps(res["join"], indent=1), res["errors"][:20])


if __name__ == "__main__":
    main()
