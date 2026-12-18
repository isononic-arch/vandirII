"""Command line for the fine-relief study.

    python3 -m studies.relief.run real                       # fetch real places (studies/relief/real.py)
    python3 -m studies.relief.run prepare west north east    # cut tiles from out/planet/L0_64.npz
    python3 -m studies.relief.run cand A west                # one candidate on one tile -> out/relief/res_<tile>_<cand>.npz
    python3 -m studies.relief.run all west                   # every candidate on a tile
    python3 -m studies.relief.run measure west               # numbers for candidates and the tile's real places
    python3 -m studies.relief.run seams                      # A to D on the two overlapping seam tiles, and the mismatch
    python3 -m studies.relief.run pictures                   # sheets, close-ups, oblique views, the blind line-up
    python3 -m studies.relief.run export                     # small copies into studies/relief/pictures/

Candidates: start (the 64 m surface upsampled, for reference), A, B, C, D. Tiles: see studies/relief/tiles.py.
"""

from __future__ import annotations

import argparse
import json
import resource
import time

import numpy as np

from studies.relief import candidates as cd
from studies.relief import real, tiles
from studies.relief.places import places

OUT = tiles.OUT
KIND = {"west": "west", "north": "north", "east": "east", "seam_a": "west", "seam_b": "west"}


def sources_for(tile):
    return [cd.Source(p["name"], *real.load(p["name"])) for p in places(KIND[tile], "src")]


def run_cand(cand, tile, cfg=None, tag=""):
    t = tiles.load(tile)
    t0 = time.time()
    if cand == "start":
        out = dict(h=t["h0"].astype(np.float32))
    elif cand == "A":
        out = cd.cand_a(t, cfg=cfg)
    elif cand in ("B", "C"):
        srcs = sources_for(tile)
        out = cd.cand_b(t, srcs, cfg=cfg) if cand == "B" else cd.cand_c(t, srcs, cfg=cfg)
    elif cand == "D":
        out = cd.cand_d(t, cfg=cfg, kind=KIND[tile])
    else:
        raise SystemExit(f"unknown candidate {cand}")
    wall = time.time() - t0
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    info = dict(cand=cand, tile=tile, wall_s=round(wall, 1), peak_rss_mb=round(rss), cells=int(t["h0"].size), cfg=cfg or {})
    np.savez_compressed(OUT / f"res_{tile}_{cand}{tag}.npz", **out)
    (OUT / f"res_{tile}_{cand}{tag}.json").write_text(json.dumps(info, indent=1))
    print(json.dumps(info), flush=True)
    return out


def load_res(tile, cand, tag=""):
    p = OUT / f"res_{tile}_{cand}{tag}.npz"
    return dict(np.load(p)) if p.exists() else None


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("what")
    ap.add_argument("args", nargs="*")
    ap.add_argument("--tag", default="")
    ap.add_argument("--set", nargs="*", default=[], help="process settings to try, e.g. k_factor=6 a_ch_m2=2000")
    a = ap.parse_args()
    cfg = {k: float(v) for k, v in (s.split("=") for s in a.set)} or None
    if a.what == "real":
        real.main(a.args)
    elif a.what == "prepare":
        for n in a.args:
            tiles.prepare(n)
    elif a.what == "cand":
        run_cand(a.args[0], a.args[1], cfg, a.tag)
    elif a.what == "all":
        for c in ["start", "D", "A", "B", "C"]:
            run_cand(c, a.args[0], cfg, a.tag)
    elif a.what == "measure":
        from studies.relief import report
        for n in a.args:
            report.numbers(n, a.tag)
    elif a.what == "seams":
        from studies.relief import report
        report.seams()
    elif a.what == "pictures":
        from studies.relief import report
        report.pictures(a.args or ["west", "north", "east"])
    elif a.what == "export":
        from studies.relief import report
        report.export(a.args or None)
    else:
        raise SystemExit(__doc__)
