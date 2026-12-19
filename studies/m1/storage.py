"""Extrapolate the M1 storage and write-time measurements to the whole map.

Inputs: the per-region write stats of the test world (render/testworld.py, write_stats.json) and the whole-map
raster out/planet/L0_64.npz. Every number this prints is INFERRED from measured regions; the fits and the
classification are written out with it so they can be checked.

- Data per region (the compressed chunks, no padding) is fitted as a straight line against the region's mean column
  height in blocks above the world floor; land regions only, then sea regions on their own.
- Each region of the whole map is given the same mean column height from the 64 m map (sea floor squeezed by the
  relief curve), and a region is written when it holds land or floor more than one block above the generator floor
  (the squeeze study's rule).
- On disk, every written region measured here is 4.01 MiB, because each chunk fits in one 4 KiB sector. That holds
  for every region in the test world, including the summit; it is assumed for the rest of the map.

    python3 -m studies.m1.storage WRITE_STATS.json [OUT.json]
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

from render import seafloor

ROOT = Path(__file__).resolve().parents[2]
MIB = 2 ** 20
GIB = 2 ** 30


def region_heights(h: np.ndarray, sq: dict):
    """Per region: mean top-of-column height above y -64, land share, shallowest floor's game y."""
    game = np.where(h >= -sq["knee_m"], h, -seafloor.game_depth(np.maximum(-h, 0), sq))
    top = 63 + game                      # top solid y
    ny, nx = h.shape[0] // 8, h.shape[1] // 8
    t = top[:ny * 8, :nx * 8].reshape(ny, 8, nx, 8)
    land = (h[:ny * 8, :nx * 8] > 0).reshape(ny, 8, nx, 8).mean(axis=(1, 3))
    mean_top = np.maximum(t, 63).mean(axis=(1, 3)) + 64     # columns hold water up to y 63
    max_floor = t.max(axis=(1, 3))
    return mean_top, land, max_floor


def main():
    stats = json.loads(Path(sys.argv[1]).read_text())
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else None
    per = stats["per_region"]
    workers = stats["workers"]
    d = np.load(ROOT / "out/planet/L0_64.npz")
    h = d["h"].astype(np.float64)
    sq = seafloor.load()

    # fits from the measured regions (mean column height recomputed the same way as for the map)
    def fit(rows, key):
        x = np.array([r["mean_col"] for r in rows])
        y = np.array([r[key] for r in rows])
        a, b = np.polyfit(x, y, 1)
        return float(a), float(b)

    if any("mean_col" not in r for r in per):
        from render import testworld as tw
        m = tw.Map()
        for r in per:
            if "mean_col" not in r:
                t = tw.terrain(m, r["rx"], r["rz"], r["ring"])
                r["mean_col"] = float((np.maximum(t["top"], 63) + 64).mean())
    land_rows = [r for r in per if r["land_share"] > 0.02]
    sea_rows = [r for r in per if r["land_share"] <= 0.02 and not r["ring"]]
    ring_rows = [r for r in per if r["ring"]]
    for r in per:
        r["time_s"] = r["terrain_s"] + r["encode_s"] + r["write_s"]
    fits = {"land_payload": fit(land_rows, "payload"), "land_time": fit(land_rows, "time_s")}
    # sea regions of the strip span too narrow a range of heights for a line: use their measured means
    sea_payload = float(np.mean([r["payload"] for r in sea_rows]))
    ring_payload = float(np.mean([r["payload"] for r in ring_rows]))
    sea_time = float(np.mean([r["time_s"] for r in sea_rows]))

    mean_top, land, max_floor = region_heights(h, sq)
    has_land = land > 0
    game = np.where(h >= -sq["knee_m"], h, -seafloor.game_depth(np.maximum(-h, 0), sq))
    floor_y = np.rint(63 + game)
    res = {"fits (bytes or seconds per block of mean column height, intercept)": fits,
           "sea_payload_MiB (mean of strip sea regions)": sea_payload / MIB,
           "sea_seconds_per_region (4 workers)": sea_time,
           "ring_payload_MiB": ring_payload / MIB, "workers_during_measurement": workers}
    file_bytes = 4206592  # 4.01 MiB, measured on every region of the test world before and after Paper re-saved it
    ny, nx = mean_top.shape
    for gen_y in (-52, -50, -48, -45, -40, -30):
        sea_written = (~has_land) & (max_floor > gen_y + 1)
        unwritten = np.repeat(np.repeat(~(has_land | sea_written), 8, 0), 8, 1)
        fl = floor_y[:ny * 8, :nx * 8]
        raised = np.clip(gen_y - fl[unwritten], 0, None)
        n_land, n_sea = int(has_land.sum()), int(sea_written.sum())
        pay_land = np.polyval(fits["land_payload"], mean_top[has_land]).sum()
        t_land = np.polyval(fits["land_time"], mean_top[has_land]).sum()
        res[f"generator floor y {gen_y}"] = {
            "land_regions": n_land, "sea_regions_written": n_sea,
            "files_GiB": (n_land + n_sea) * file_bytes / GIB,
            "land_files_GiB": n_land * file_bytes / GIB, "sea_files_GiB": n_sea * file_bytes / GIB,
            "data_without_padding_GiB": (pay_land + n_sea * sea_payload) / GIB,
            "render_hours_on_4_cores_here": (t_land + n_sea * sea_time) / workers / 3600,
            "generated_floor_raised_blocks_p50_p95_max": [float(np.percentile(raised, 50)),
                                                           float(np.percentile(raised, 95)), float(raised.max())],
        }
    # hand-over by true depth: a sea region is written when any of its 64 m pixels is shallower than the depth
    ny8, nx8 = ny * 8, nx * 8
    shallowest = (-h[:ny8, :nx8]).reshape(ny, 8, nx, 8).min(axis=(1, 3))     # least depth in the region
    for label, depth in (("tanh curve, hands over at y -50 (148 m)", 148), ("about 200 m", 200),
                         ("softlog curve, hands over at y -50 (435 m)", 435), ("about 500 m", 500),
                         ("relief curve, hands over at y -50 (961 m)", 961), ("about 1,000 m", 1000)):
        sea_written = (~has_land) & (shallowest < depth)
        n_sea = int(sea_written.sum())
        res[f"hand-over at true depth: {label}"] = {
            "sea_regions_written": n_sea, "sea_share_of_sea_regions": n_sea / int((~has_land).sum()),
            "sea_files_GiB": n_sea * file_bytes / GIB, "sea_data_GiB": n_sea * sea_payload / GIB,
            "all_files_GiB_with_land": (n_sea + int(has_land.sum())) * file_bytes / GIB}
    print(json.dumps(res, indent=1))
    if out:
        out.write_text(json.dumps(res, indent=1))





def budget(out=None):
    """Whole-map region files under each hand-over choice, whole regions against sparse (chunk) files. INFERRED from
    the 64 m map and the measured sizes: one 4 KiB sector a chunk as written (every chunk of the test world), 1.10
    sectors a chunk for land after lighting with a dense forest (measured on one region), 2 as the worst case."""
    from scipy import ndimage as ndi
    d = np.load(ROOT / "out/planet/L0_64.npz")
    h = d["h"].astype(np.float64)
    cfg = seafloor.load()
    ny, nx = h.shape[0] // 8, h.shape[1] // 8
    h = h[:ny * 8, :nx * 8]
    land_px = h > 0
    land_reg = land_px.reshape(ny, 8, nx, 8).any(axis=(1, 3))
    LR = np.repeat(np.repeat(land_reg, 8, 0), 8, 1)
    dd = np.linspace(1, 1700, 17000)
    opts = {}
    for name, curve, squeeze in (("no squeeze (true depth)", None, False), ("tanh", "tanh", True),
                                 ("softlog", "softlog", True), ("relief", "relief", True)):
        y = seafloor.top_block_y(-dd, cfg, curve, squeeze)
        opts[name] = float(dd[np.argmax(y <= -50)])           # true depth where the floor reaches y -50
    rows = {}
    for name, depth in list(opts.items()) + [("hand-over at 60 m (no sea beyond the true shelf)", 60.0),
                                             ("hand-over at 30 m", 30.0)]:
        need_px = land_px | (h > -depth)                        # pixels (4 x 4 chunks) that must be written
        band = ndi.binary_dilation(need_px, iterations=7)       # plus the 448 m blend band
        sea_reg = (~land_reg) & band.reshape(ny, 8, nx, 8).any(axis=(1, 3))
        files_whole = int(land_reg.sum() + sea_reg.sum())
        land_chunks_whole = int(land_reg.sum()) * 1024
        sea_chunks_whole = int(sea_reg.sum()) * 1024
        land_chunks_sparse = int((band & LR).sum()) * 16
        sea_chunks_sparse = int((band & ~LR).sum()) * 16
        hdr = files_whole * 8192

        def gb(chunks_, sectors):
            return chunks_ * 4096 * sectors / 1e9

        rows[name] = {
            "handover_true_depth_m": depth,
            "sea_regions_written": int(sea_reg.sum()),
            "whole_regions_GB_bare": gb(land_chunks_whole + sea_chunks_whole, 1) + hdr / 1e9,
            "sparse_GB_bare": gb(land_chunks_sparse + sea_chunks_sparse, 1) + hdr / 1e9,
            "sparse_GB_land_forest_1.10": gb(land_chunks_sparse, 1.10) + gb(sea_chunks_sparse, 1) + hdr / 1e9,
            "sparse_GB_land_worst_2": gb(land_chunks_sparse, 2) + gb(sea_chunks_sparse, 1) + hdr / 1e9,
            "land_GB_sparse_bare": gb(land_chunks_sparse, 1),
            "sea_GB_sparse": gb(sea_chunks_sparse, 1),
            "sparse_saving_on_sea_pct": 100 * (1 - sea_chunks_sparse / max(1, sea_chunks_whole)),
        }
    res = {"land_regions": int(land_reg.sum()), "rows": rows}
    print(json.dumps(res, indent=1))
    if out:
        Path(out).write_text(json.dumps(res, indent=1))
    return res


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "budget":
        budget(sys.argv[2] if len(sys.argv) > 2 else None)
    else:
        main()
