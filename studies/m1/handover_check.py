"""Check, on a real Paper 26.3 server: the hand-over join, sparse region files, and the clean-up.

1. A fresh world with the height pack, the relief generator and the fixed seed; the strip and the hand-over ring are
   copied in. Ring regions are sparse: chunks wholly beyond the blend band are left out for the server to generate.
2. Pass 1: force-load the sea end of the ring and the generated regions beyond it, save, stop.
   The floor the server saved is compared column by column with what was meant: our files where we wrote a chunk,
   the scratch sample (the generator's own floor) everywhere else. Steps across every boundary between a written and
   a generated chunk are counted.
3. render/cleanup.py removes every chunk not in the manifest (the server stopped).
4. Pass 2: the same force-load; the server regenerates what was removed. Its floor must equal pass 1's exactly.
5. Blocks either side of the join, asked of the server.

    JAVA=... PAPER_JAR=... python3 -m studies.m1.handover_check REGION_DIR SCRATCH_REGION_DIR SERVER_DIR OUT.json
"""
from __future__ import annotations

import json
import shutil
import sys
import time
from pathlib import Path

import numpy as np

from render import anvil, cleanup, handover
from render import testworld as tw
from studies.m1.paper import Paper
from studies.m1.relief_floor import PACKS, SEED

PROPS = {"server-port": "25573", "level-seed": SEED}


def sea_end(ring, strip):
    """Ring regions at the strip's sea end (south-west of the coast) and the generated regions beyond them."""
    sea_ring = [r for r in ring if r[1] >= 53]
    written = set(ring) | set(strip)
    beyond = sorted({(rx + i, rz + j) for rx, rz in sea_ring for i in (-1, 0, 1) for j in (-1, 0, 1)} - written)
    return sea_ring, beyond


def load_pass(server_dir, regions, res, tag):
    with Paper(server_dir, packs=PACKS, extra_props=PROPS, memory="8G") as p:
        p.start()
        t = time.time()
        for rx, rz in regions:
            p.forceload(rx * 512, rz * 512, rx * 512 + 511, rz * 512 + 511)
            p.cmd("forceload remove all", wait="force", timeout=300)
        p.cmd("save-all flush", wait="Saved the game", timeout=3600)
        res[f"{tag}_load_and_save_s"] = time.time() - t
        if tag == "pass1":
            checks = {}
            rx, rz = min(res["_sea_ring"])
            for z in (rz * 512 + 100, rz * 512 + 300):
                x_in, x_out = rx * 512, rx * 512 - 1
                p.forceload(x_out - 1, z, x_in + 1, z)
                for x in (x_out, x_in):
                    col = {}
                    for y in range(-55, -43):
                        for b in ("sand", "gravel", "stone", "water"):
                            if p.test_block(x, y, z, "minecraft:" + b):
                                col[y] = b
                                break
                    col[62] = "water" if p.test_block(x, 62, z, "minecraft:water") else "not water"
                    col[63] = "air" if p.test_block(x, 63, z, "minecraft:air") else "not air"
                    checks[f"{x},{z}"] = col
            res["server_checks"] = checks
        p.stop(3600)
        res[f"{tag}_errors"] = [l for l in p.log if " ERROR" in l and "thread dump" not in l][:5]


def floors(reg, regions):
    out = {}
    for r in regions:
        f = reg / anvil.region_name(*r)
        out[r] = handover.floor_of_region(f) if f.exists() else None
    return out


def main():
    region_dir, scratch_dir, server_dir, out = (Path(a) for a in sys.argv[1:5])
    strip, ring = tw.strip_regions()
    sea_ring, beyond = sea_end(ring, strip)
    regions = sea_ring + beyond
    manifest = json.loads((region_dir / "manifest.json").read_text())
    if server_dir.exists():
        shutil.rmtree(server_dir)
    with Paper(server_dir, packs=PACKS, extra_props=PROPS) as p:      # make the world with the right packs and seed
        p.start()
        p.stop()
    dim = server_dir / "world/dimensions/minecraft/overworld"
    reg = dim / "region"
    for f in reg.glob("*.mca"):
        f.unlink()
    for f in region_dir.glob("*.mca"):
        shutil.copy(f, reg / f.name)
    res = {"_sea_ring": sea_ring, "regions_checked": len(regions), "ring_regions_at_sea_end": len(sea_ring)}
    written_chunks = {r: cleanup.hex_to_set(manifest[anvil.region_name(*r)]) for r in sea_ring}
    res["sparse_chunks_written_in_sea_end_ring"] = sum(len(v) for v in written_chunks.values())
    res["sparse_chunks_left_to_the_generator"] = 1024 * len(sea_ring) - res["sparse_chunks_written_in_sea_end_ring"]

    load_pass(server_dir, regions, res, "pass1")
    f1 = floors(reg, regions)
    # meant: our file where we wrote the chunk, else the generator's own floor (scratch sample)
    mine = floors(region_dir, regions)
    gen = floors(scratch_dir, regions)
    agree, total, steps = 0, 0, []
    for r in regions:
        s = f1[r]
        if s is None:
            continue
        meant = gen[r].copy() if gen[r] is not None else np.full((512, 512), np.nan)
        wmask = np.zeros((32, 32), bool)
        for lx, lz in written_chunks.get(r, set()):
            wmask[lz, lx] = True
        W = np.repeat(np.repeat(wmask, 16, 0), 16, 1)
        if mine[r] is not None:
            meant[W] = mine[r][W]
        m = ~np.isnan(meant)
        agree += int((s[m] == meant[m]).sum())
        total += int(m.sum())
        # steps across chunk edges between a written and a generated chunk, inside this region
        for axis in (0, 1):
            a = np.take(s, np.arange(15, 511, 16), axis=axis)
            b = np.take(s, np.arange(16, 512, 16), axis=axis)
            wa = np.take(W, np.arange(15, 511, 16), axis=axis)
            wb = np.take(W, np.arange(16, 512, 16), axis=axis)
            sel = wa != wb
            steps.append((b - a)[sel])
    steps = np.concatenate(steps) if steps else np.array([])
    res["pass1_columns_equal_to_meant"] = [agree, total]
    res["pass1_steps_written_to_generated_chunk"] = {int(k): int(v) for k, v in
                                                     zip(*np.unique(steps, return_counts=True))}
    res["cleanup"] = cleanup.clean(dim, manifest)
    load_pass(server_dir, regions, res, "pass2")
    f2 = floors(reg, regions)
    same = [float((f1[r] == f2[r]).mean()) for r in regions if f1[r] is not None and f2[r] is not None]
    res["pass2_floor_identical_to_pass1"] = [min(same), float(np.mean(same)), len(same)]
    res.pop("_sea_ring")
    Path(out).write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
