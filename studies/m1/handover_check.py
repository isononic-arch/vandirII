"""Check the hand-over from written tiles to the relief-floor generator on a real Paper 26.3 server.

1. Make a world with the height pack, the relief generator and the fixed seed; drop in the strip and hand-over ring.
2. Force-load every ring region and the generated regions just outside it, then save.
3. Read the floor (top solid block) on both sides of every boundary between a written ring region and a generated
   region, from the files Paper saved, and report the steps. Compare the generated regions with the scratch sample.
4. Ask the server for the blocks of a few columns on each side of the join.

    JAVA=... PAPER_JAR=... python3 -m studies.m1.handover_check REGION_DIR SCRATCH_REGION_DIR SERVER_DIR OUT.json
"""
from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

import numpy as np

from render import anvil, handover
from render import testworld as tw
from studies.m1.paper import Paper
from studies.m1.relief_floor import PACKS, SEED


def main():
    region_dir, scratch_dir, server_dir, out = (Path(a) for a in sys.argv[1:5])
    analyse_only = "--analyse-only" in sys.argv
    strip, ring = tw.strip_regions()
    written = set(strip) | set(ring)
    outside = sorted({(rx + i, rz + j) for rx, rz in ring for i in (-1, 0, 1) for j in (-1, 0, 1)} - written)
    res = {"server_checks": {}}
    if not analyse_only:
        run_server(region_dir, server_dir, ring, outside, res)
    analyse(server_dir, scratch_dir, ring, outside, written, res, out)


def run_server(region_dir, server_dir, ring, outside, res):
    if server_dir.exists():
        shutil.rmtree(server_dir)
    # a fresh world with the right packs and seed
    with Paper(server_dir, packs=PACKS, extra_props={"server-port": "25573", "level-seed": SEED}) as p:
        p.start()
        p.stop()
    reg = server_dir / "world/dimensions/minecraft/overworld/region"
    for f in reg.glob("*.mca"):
        f.unlink()
    for f in region_dir.glob("*.mca"):
        shutil.copy(f, reg / f.name)
    with Paper(server_dir, packs=PACKS, extra_props={"server-port": "25573", "level-seed": SEED}, memory="8G") as p:
        p.start()
        for rx, rz in ring + outside:
            p.forceload(rx * 512, rz * 512, rx * 512 + 511, rz * 512 + 511)
            p.cmd("forceload remove all", wait="force", timeout=300)
        p.cmd("save-all flush", wait="Saved the game", timeout=3600)
        # blocks either side of one west-facing join, read by the server
        rx, rz = min(ring)
        if (rx - 1, rz) in outside:
            x_in, x_out = rx * 512, rx * 512 - 1
            for z in (rz * 512 + 100, rz * 512 + 300):
                p.forceload(x_out - 1, z, x_in + 1, z)
                for x in (x_in, x_out):
                    col = {}
                    for y in range(-56, -44):
                        for b in ("minecraft:sand", "minecraft:gravel", "minecraft:stone", "minecraft:water"):
                            if p.test_block(x, y, z, b):
                                col[y] = b.split(":")[1]
                                break
                    res["server_checks"][f"{x},{z}"] = col
        p.stop(3600)
        res["errors"] = [l for l in p.log if " ERROR" in l and "thread dump" not in l][:5]


def analyse(server_dir, scratch_dir, ring, outside, written, res, out):
    reg = server_dir / "world/dimensions/minecraft/overworld/region"
    floors = {}

    def floor(r):
        if r not in floors:
            f = reg / anvil.region_name(*r)
            floors[r] = handover.floor_of_region(f) if f.exists() else None
        return floors[r]

    steps = []
    for r in ring:
        a = floor(r)
        for (i, j) in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            nb = (r[0] + i, r[1] + j)
            if nb in written:
                continue
            b = floor(nb)
            if a is None or b is None:
                continue
            if i == 1:
                s = b[:, 0] - a[:, -1]
            elif i == -1:
                s = b[:, -1] - a[:, 0]
            elif j == 1:
                s = b[0, :] - a[-1, :]
            else:
                s = b[-1, :] - a[0, :]
            steps.append(s[~np.isnan(s)])
    steps = np.concatenate(steps)
    inner = []
    for r in outside[:20]:
        b = floor(r)
        if b is not None:
            inner.append(np.abs(np.diff(b, axis=1)).ravel())
    inner = np.concatenate(inner)
    same = []
    for r in outside:
        b = floor(r)
        sf = scratch_dir / anvil.region_name(*r)
        if b is not None and sf.exists():
            c = handover.floor_of_region(sf)
            m = ~np.isnan(b) & ~np.isnan(c)
            same.append(float((b[m] == c[m]).mean()))
    res.update({
        "join_columns_compared": int(steps.size),
        "join_step_counts": {int(k): int(v) for k, v in zip(*np.unique(steps, return_counts=True))},
        "step_between_neighbours_inside_generated_sea": {int(k): int(v) for k, v in
                                                         zip(*np.unique(inner, return_counts=True))},
        "generated_regions_identical_to_scratch_sample": same and [min(same), float(np.mean(same))],
        "regions_force_loaded": len(ring) + len(outside),
    })
    Path(out).write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
