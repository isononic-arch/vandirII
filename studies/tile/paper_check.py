"""Load the West test tile in a headless Paper 26.3 server and ask it for blocks (studies/m1/paper.py harness).

1. A fresh world with the height pack and the relief-floor sea generator, seed 20261215 (as PC_CHECKLIST.md).
2. The tile's region files copied in.
3. A 128 x 128 block patch force-loaded at each named place; random columns asked of the server with
   `execute if block` at the top block, the block above it, the water top and bedrock; compared with what the
   writer meant (OUT_DIR/cols/*.npz).
4. Saved, and the re-saved chunks measured (light added by the server).

    JAVA=.../java PAPER_JAR=.../paper-26.3-277.jar python3 -m studies.tile.paper_check OUT_DIR SERVER_DIR OUT.json
"""
from __future__ import annotations

import json
import shutil
import sys
import time
from pathlib import Path

import numpy as np

from render import anvil, chunks
from render.tile import Blocks, load_cfg
from studies.m1.paper import Paper

PACKS = ["vandir_height", "vandir_sea_relief"]
PROPS = {"server-port": "25581", "level-seed": "20261215"}


def expected(out_dir, B, x, z):
    rx, rz = x // 512, z // 512
    d = np.load(Path(out_dir) / "cols" / f"r.{rx}.{rz}.npz")
    lx, lz = x - rx * 512, z - rz * 512
    top, wtop, flow = int(d["top"][lz, lx]), int(d["wtop"][lz, lx]), int(d["flow"][lz, lx])
    surf, plant = B.name(int(d["surf"][lz, lx])), int(d["plant"][lz, lx])
    want = [(chunks.MIN_Y, "minecraft:bedrock"), (top, surf)]
    if wtop > top:
        want.append((wtop, "minecraft:seagrass" if (plant and wtop == top + 1 and B.name(plant).endswith("seagrass"))
                     else "minecraft:water"))
        want.append((wtop + 1, f"minecraft:water[level={flow}]" if flow else "minecraft:air"))
    else:
        want.append((top + 1, B.name(plant) if plant else "minecraft:air"))
    return want


def main():
    out_dir, server_dir, out = sys.argv[1:4]
    places = json.loads((Path(out_dir) / "places.json").read_text())
    cfg = load_cfg()
    B = Blocks(cfg)
    server_dir = Path(server_dir)
    if server_dir.exists():
        shutil.rmtree(server_dir)
    res = {"places": {}}
    with Paper(server_dir, packs=PACKS, extra_props=PROPS, memory="2500M") as p:   # make the world with packs and seed
        t = time.time()
        p.start()
        res["first_start_s"] = time.time() - t
        p.stop(600)
    reg = server_dir / "world/dimensions/minecraft/overworld/region"
    reg.mkdir(parents=True, exist_ok=True)
    for f in (Path(out_dir) / "region").glob("*.mca"):
        shutil.copy(f, reg / f.name)
    (server_dir / "world/session.lock").unlink(missing_ok=True)
    rng = np.random.default_rng(11)
    with Paper(server_dir, packs=[], extra_props=PROPS, memory="2500M") as p:
        p.start()
        for pl in places:
            x0, z0 = int(pl["x"]) - 64, int(pl["z"]) - 64
            t = time.time()
            p.forceload(x0, z0, x0 + 127, z0 + 127)
            p.cmd(f"execute if loaded {x0 + 127} 0 {z0 + 127}", wait="Test", timeout=900)
            load_s = time.time() - t
            ok, n, fails = 0, 0, []
            for _ in range(20):
                x, z = (int(v) for v in rng.integers(0, 128, 2))
                for y, b in expected(out_dir, B, x0 + x, z0 + z):
                    got = p.test_block(x0 + x, y, z0 + z, b)
                    ok += got
                    n += 1
                    if not got:
                        fails.append([x0 + x, y, z0 + z, b])
            res["places"][pl["label"]] = {"load_and_light_s": load_s, "checks": n, "passed": ok, "failed": fails[:8]}
            print(pl["label"], res["places"][pl["label"]], flush=True)
            p.cmd("forceload remove all", wait="force", timeout=300)
        t = time.time()
        p.cmd("save-all flush", wait="Saved the game", timeout=1800)
        res["save_s"] = time.time() - t
        p.stop(900)
        res["errors"] = [l for l in p.errors() if not any(k in l for k in (
            "OFFLINE", "online", "hackers", "authenticate", "****", "madelinemiller"))][:30]
    # chunks the server lit and re-saved, against what we wrote
    sizes = {"ours": [], "resaved": []}
    for f in reg.glob("*.mca"):
        ours = Path(out_dir) / "region" / f.name
        if not ours.exists():
            continue
        a, b = anvil.read_region(ours), anvil.read_region(f)
        for k in b:
            if k in a and b[k] != a[k]:
                sizes["ours"].append(len(anvil.compress(a[k], anvil.ZLIB, 6)))
                sizes["resaved"].append(len(anvil.compress(b[k], anvil.ZLIB, 6)))
    if sizes["ours"]:
        res["resaved_chunks"] = {"n": len(sizes["ours"]), "ours_kib_mean": float(np.mean(sizes["ours"]) / 1024),
                                 "resaved_kib_mean": float(np.mean(sizes["resaved"]) / 1024),
                                 "resaved_over_4kib": float(np.mean(np.array(sizes["resaved"]) > 4096 - 5))}
    Path(out).write_text(json.dumps(res, indent=1))
    print(json.dumps({k: v for k, v in res.items() if k != "places"}, indent=1))


if __name__ == "__main__":
    main()
