"""M1 test world: a mountain-to-coast strip of the whole map at 1 block per metre. A PLUMBING AND PERFORMANCE TEST.

This is not final terrain. Height is a smooth Catmull-Rom upsample of the 64 m whole-map raster
(out/planet/L0_64.npz, field `h`) plus position-keyed value noise for fine detail, so every tile re-renders alone
and still meets its neighbours. Columns, bottom to top:

- y -64 bedrock (one layer)
- stone with rock bands (andesite, tuff, deepslate, smooth basalt; 3 to 15 m thick, gently tilted)
- land: a soil of 0 to 3 dirt under grass, bare rock on steep ground, coarse dirt and gravel high up, snow on top
  above 1,600 m (a winter look chosen for the test, not a snowline from the climate model), sand on low flat shores
- sea: the floor through the squeeze of render/seafloor.py (relief curve, knee 60 m), sand or gravel on top,
  water up to y 63

Run: python3 -m render.testworld OUT_DIR [--only a,b] [--workers 4] [--bands 0|1] [--compression zlib|lz4|none]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import yaml

from . import anvil, chunks, handover, seafloor

ROOT = Path(__file__).resolve().parents[1]
WATER_TOP = int(yaml.safe_load(open(ROOT / "config" / "world.yaml"))["vertical"]["water_top_y"])   # y 62
MIN_Y = chunks.MIN_Y
TOP_Y = MIN_Y + chunks.HEIGHT - 1
GEN_FLOOR_Y = -50      # the flat fallback generator's floor top block (render/datapack); the relief one wanders about it

# The strip: from 0.5 km beyond the summit of South-west (1,859 m on the 64 m run of 18 December 2026) south-west
# to 17 km out, where the floor is about 365 m deep. Half-width 1 km. Block coordinates (x east, z south).
SUMMIT = (-69536.0, 17248.0)
TOWARD = (-80064.0, 27520.0)   # nearest point of the whole map deeper than 300 m from the summit
STRIP_FROM_M, STRIP_TO_M, HALF_WIDTH_M = -500.0, 17000.0, 1000.0

STATES = [
    "minecraft:air", "minecraft:bedrock", "minecraft:stone", "minecraft:andesite", "minecraft:tuff",
    "minecraft:deepslate", "minecraft:smooth_basalt", "minecraft:dirt", "minecraft:grass_block",
    "minecraft:coarse_dirt", "minecraft:gravel", "minecraft:sand", "minecraft:snow_block", "minecraft:water",
]
PAL = chunks.Palette(STATES)
AIR, BEDROCK, STONE, ANDESITE, TUFF, DEEPSLATE, BASALT, DIRT, GRASS, COARSE, GRAVEL, SAND, SNOW, WATER = range(14)


def _seed(name: str) -> int:
    cfg = yaml.safe_load(open(ROOT / "config" / "world.yaml"))
    h = hashlib.sha256(f"{cfg['seed']}:{name}".encode()).digest()
    return int.from_bytes(h[:8], "little")


# ---------------------------------------------------------------------------------------------- position-keyed noise
def _mix(a: np.ndarray) -> np.ndarray:
    """splitmix64 finaliser on uint64."""
    a = a.astype(np.uint64)
    a ^= a >> np.uint64(30)
    a *= np.uint64(0xBF58476D1CE4E5B9)
    a ^= a >> np.uint64(27)
    a *= np.uint64(0x94D049BB133111EB)
    a ^= a >> np.uint64(31)
    return a


def _lattice(ix, iz, seed):
    with np.errstate(over="ignore"):
        k = _mix(ix.astype(np.int64).view(np.uint64) * np.uint64(0x9E3779B97F4A7C15)
                 ^ _mix(iz.astype(np.int64).view(np.uint64) + np.uint64(seed)))
    return (k >> np.uint64(11)).astype(np.float64) / float(1 << 53) * 2.0 - 1.0   # -1..1


def _weights(coord0: int, n: int, wl: int) -> tuple[np.ndarray, int]:
    """Matrix (n, m) of quintic-smoothed linear weights from lattice nodes (spacing wl) to n block centres."""
    x = coord0 + np.arange(n) + 0.5
    k0 = int(np.floor((coord0 + 0.5) / wl))
    f = x / wl - k0
    i = np.floor(f).astype(int)
    t = f - i
    s = t * t * t * (t * (t * 6 - 15) + 10)
    m = int(i.max()) + 2
    W = np.zeros((n, m))
    W[np.arange(n), i] = 1 - s
    W[np.arange(n), i + 1] = s
    return W, k0


def value_noise(x0: int, z0: int, n: int, wl: int, seed: int) -> np.ndarray:
    """Smooth value noise, -1..1, on blocks x0..x0+n, z0..z0+n; the same everywhere for the same world position."""
    Wx, kx = _weights(x0, n, wl)
    Wz, kz = _weights(z0, n, wl)
    IX, IZ = np.meshgrid(np.arange(Wx.shape[1]) + kx, np.arange(Wz.shape[1]) + kz)
    V = _lattice(IX, IZ, seed)
    return Wz @ V @ Wx.T


def fbm(x0, z0, n, seed, wavelengths, gain=0.8):
    out = np.zeros((n, n))
    for i, wl in enumerate(wavelengths):
        out += value_noise(x0, z0, n, wl, seed + 7919 * i) * (wl / wavelengths[0]) ** gain
    return out


# ------------------------------------------------------------------------------------------------- upsampling
def _catmull_rom(coord0: int, n: int, origin: int, step: int, size: int) -> tuple[np.ndarray, int]:
    """Matrix (n, m) of Catmull-Rom weights from pixel centres (origin + step*(k+0.5)) to block centres."""
    x = coord0 + np.arange(n) + 0.5
    f = (x - origin) / step - 0.5
    i = np.floor(f).astype(int)
    t = f - i
    w = np.stack([(-t + 2 * t * t - t ** 3) / 2, (2 - 5 * t * t + 3 * t ** 3) / 2,
                  (t + 4 * t * t - 3 * t ** 3) / 2, (-t * t + t ** 3) / 2], axis=1)
    k0 = int(i.min()) - 1
    m = int(i.max()) + 3 - k0
    W = np.zeros((n, m))
    for j in range(4):
        W[np.arange(n), i - 1 + j - k0] = w[:, j]
    if k0 < 0 or k0 + m > size:
        raise ValueError("window runs off the map")
    return W, k0


class Map:
    def __init__(self, path=ROOT / "out" / "planet" / "L0_64.npz"):
        d = np.load(path, allow_pickle=True)
        self.h = d["h"].astype(np.float64)
        self.x0, self.z0, self.dx = int(d["x0"]), int(d["z0"]), int(d["dx"])

    def smooth(self, bx: int, bz: int, n: int = 512) -> np.ndarray:
        Wx, kx = _catmull_rom(bx, n, self.x0, self.dx, self.h.shape[1])
        Wz, kz = _catmull_rom(bz, n, self.z0, self.dx, self.h.shape[0])
        H = self.h[kz:kz + Wz.shape[1], kx:kx + Wx.shape[1]]
        return Wz @ H @ Wx.T

    def at(self, x: float, z: float) -> float:
        return float(self.smooth(int(np.floor(x)), int(np.floor(z)), 1)[0, 0])


# ----------------------------------------------------------------------------------------------------- the strip
def strip_regions() -> tuple[list, list]:
    """(strip, ring): region (rx, rz) lists. The strip holds every region that the band touches; the ring is the
    regions around it, which are written as pure sea at the generator's floor."""
    S, T = np.array(SUMMIT), np.array(TOWARD)
    u = (T - S) / np.linalg.norm(T - S)
    nrm = np.array([-u[1], u[0]])
    lo = np.floor((np.minimum(S, T) - 20000) / 512).astype(int)
    hi = np.ceil((np.maximum(S, T) + 20000) / 512).astype(int)
    strip = []
    g = (np.arange(0, 512, 32) + 16)
    for rz in range(lo[1], hi[1]):
        for rx in range(lo[0], hi[0]):
            px, pz = np.meshgrid(rx * 512 + g, rz * 512 + g)
            a = (px - S[0]) * u[0] + (pz - S[1]) * u[1]
            b = (px - S[0]) * nrm[0] + (pz - S[1]) * nrm[1]
            if np.any((a >= STRIP_FROM_M) & (a <= STRIP_TO_M) & (np.abs(b) <= HALF_WIDTH_M)):
                strip.append((rx, rz))
    s = set(strip)
    ring = sorted({(rx + i, rz + j) for rx, rz in strip for i in (-1, 0, 1) for j in (-1, 0, 1)} - s)
    return sorted(strip), ring


# ----------------------------------------------------------------------------------------------------- columns
def _bands():
    """Rock type for each band position along y (with room for the tilt offset)."""
    rng = np.random.default_rng(_seed("m1_bands"))
    n = chunks.HEIGHT + BAND_PAD * 2
    lut = np.empty(n, np.uint8)
    y = 0
    choices = np.array([STONE, STONE, STONE, ANDESITE, TUFF, DEEPSLATE, BASALT], np.uint8)
    while y < n:
        t = int(rng.integers(3, 16))
        lut[y:y + t] = choices[rng.integers(0, len(choices))]
        y += t
    return lut


BANDS = None
# Set by write(handover_dir=...): ring tiles become a hand-over band onto the relief-floor generator
HANDOVER: dict = {}
BAND_PAD = 600     # the tilt offset stays within +-BAND_PAD blocks over the strip


def terrain(m: Map, rx: int, rz: int, ring: bool, detail=True) -> dict:
    """Elevation (m), top solid y and the column materials for region (rx, rz)."""
    bx, bz = rx * 512, rz * 512
    genlike = np.zeros((512, 512), bool)
    present = np.ones((32, 32), bool)
    gen_top = None
    if ring and HANDOVER.get("floor_dir"):
        # hand-over band: converge from the true (squeezed) ground at the strip on the generator's sampled floor
        t_true = terrain(m, rx, rz, False, detail)
        w = handover.weight(handover.distance_to_regions(rx, rz, HANDOVER["strip"]), HANDOVER["band"])
        genlike = w >= 0.999
        cg = genlike.reshape(32, 16, 32, 16).all(axis=(1, 3))          # chunks wholly beyond the band
        present = ~cg                                                   # sparse: those are left to the generator
        gen, gen_top = handover.load_surface(HANDOVER["floor_dir"], rx, rz, present & genlike.reshape(
            32, 16, 32, 16).any(axis=(1, 3)))
        top = np.rint((1 - w) * t_true["top"] + w * gen).astype(np.int32)
        e = t_true["e"]
    elif ring:
        e = np.full((512, 512), np.nan)
        top = np.full((512, 512), GEN_FLOOR_Y)
    else:
        e = m.smooth(bx, bz)
        if detail:
            seed = _seed("m1_detail")
            n = fbm(bx, bz, 512, seed, [256, 128, 64, 32, 16, 8, 4])            # about -2.5..2.5
            gy, gx = np.gradient(e)
            slope = np.degrees(np.arctan(np.hypot(gx, gy)))
            amp = np.where(e > 0, 6.0 + np.clip(slope, 0, 40) * 0.35, 2.0)       # metres per unit of noise
            amp *= np.clip(np.abs(e) / 4.0, 0.0, 1.0) * 0.8 + 0.2                 # calm near the shoreline
            e = e + n * amp
        top = seafloor.top_block_y(e, seafloor.load()).astype(np.int32)      # the one vertical convention
        top = np.clip(top, MIN_Y + 1 + 8, TOP_Y - 1)
    gy, gx = np.gradient(top.astype(np.float64))
    slope = np.degrees(np.arctan(np.hypot(gx, gy)))
    land = top > WATER_TOP
    hm = top - WATER_TOP                                   # height above sea level in blocks
    tn = value_noise(bx, bz, 512, 24, _seed("m1_top")) * 0.5 + value_noise(bx, bz, 512, 6, _seed("m1_top2")) * 0.5

    surf = np.full(top.shape, GRASS, np.uint8)
    soil_d = np.clip(np.rint(3 - slope / 15), 0, 3).astype(np.int32)
    surf[hm > 1200] = np.where(tn[hm > 1200] > 0.1, GRAVEL, COARSE)
    surf[hm > 1600] = SNOW
    steep = slope > 42
    surf[steep & (hm <= 1600)] = 0      # 0 = bare rock: the band shows
    soil_d[steep | (hm > 1200)] = 0
    shore = (hm >= -3) & (hm <= 3) & (slope < 12)
    surf[shore] = SAND
    soil_d[shore] = 3
    sea = ~land & ~shore
    surf[sea] = np.where((hm[sea] > -30) | (tn[sea] > 0.3), SAND, GRAVEL)
    soil_d[sea] = 2
    soil = np.where(surf == SAND, SAND, np.where(surf == GRAVEL, GRAVEL, DIRT)).astype(np.uint8)
    # rock bands dip gently (0.4% west to east, 0.2% north to south, measured from the summit) and wave a little
    off = (value_noise(bx, bz, 512, 300, _seed("m1_tilt")) * 6
           + (bx - SUMMIT[0] + np.arange(512)[None, :]) * 0.004
           + (bz - SUMMIT[1] + np.arange(512)[:, None]) * 0.002 + BAND_PAD).astype(np.int32)
    if off.min() < 0 or off.max() > 2 * BAND_PAD:
        raise ValueError("band offset out of range; raise BAND_PAD")
    # the generator's own column: two sand and one gravel, or three gravel in a patch; then stone
    patch = genlike & (gen_top == "minecraft:gravel") if gen_top is not None else np.zeros_like(genlike)
    surf[genlike] = SAND
    soil[genlike] = SAND
    surf[patch] = GRAVEL
    soil[patch] = GRAVEL
    soil_d[genlike] = 2
    return {"e": e, "top": top, "surf": surf, "soil_d": soil_d, "soil": soil, "off": off, "slope": slope,
            "ring": ring and not HANDOVER.get("floor_dir"), "genlike": genlike, "present": present}


def generator_column() -> np.ndarray:
    """The water generator's column (render/datapack, open_sea), as palette indices for y = MIN_Y .. TOP_Y.
    Written tiles at the generator's floor copy it exactly, so the join shows no change of floor material."""
    col = np.full(chunks.HEIGHT, AIR, np.uint8)
    y = lambda v: v - MIN_Y
    col[y(MIN_Y)] = BEDROCK
    col[y(-63):y(-52)] = STONE
    col[y(-52)] = GRAVEL
    col[y(-51):y(-49)] = SAND
    col[y(-49):y(WATER_TOP) + 1] = WATER
    return col


def columns(t: dict, bands=True, rock_depth=0) -> chunks.RegionColumns:
    """rock_depth > 0 leaves air below that many blocks under each column's top (a storage experiment only)."""
    global BANDS
    if BANDS is None:
        BANDS = _bands()
    top, surf, soil_d, soil, off = t["top"], t["surf"], t["soil_d"], t["soil"], t["off"]
    bare = surf == 0
    surf_id = np.where(bare, 255, surf).astype(np.uint8)

    soil_top = top - soil_d                 # soil fills soil_top+1 .. top-1
    wet_top = np.maximum(top, WATER_TOP)          # water fills top+1 .. WATER_TOP

    gen = generator_column()
    genlike = t.get("genlike", np.zeros(top.shape, bool))
    genlike_any = bool(genlike.any())

    def layer(y0, n):
        Y = np.arange(y0, y0 + n, dtype=np.int32)[:, None, None]
        if t.get("ring"):
            return np.broadcast_to(gen[y0 - MIN_Y:y0 - MIN_Y + n][:, None, None], (n, 512, 512)).copy()
        if bands:
            out = BANDS[(Y - MIN_Y) + off[None]]
        else:
            out = np.full((n, 512, 512), STONE, np.uint8)
        if y0 + n - 1 >= int(soil_top.min()) + 1:
            np.copyto(out, soil[None], where=(Y > soil_top[None]) & (Y < top[None]))
            np.copyto(out, surf_id[None], where=(Y == top[None]) & (surf_id[None] != 255))
        if y0 + n - 1 > int(top.min()):
            above = Y > top[None]
            np.copyto(out, np.uint8(WATER), where=above & (Y <= WATER_TOP))
            np.copyto(out, np.uint8(AIR), where=Y > wet_top[None])
        if genlike_any:
            gl = genlike[None]
            np.copyto(out, np.uint8(STONE), where=gl & (Y < top[None] - 2) & (Y > MIN_Y))
            np.copyto(out, np.uint8(GRAVEL), where=gl & (Y == top[None] - 2))
        if rock_depth:
            np.copyto(out, np.uint8(AIR), where=(Y < top[None] - rock_depth) & (Y > MIN_Y))
        if y0 <= MIN_Y:
            out[MIN_Y - y0] = BEDROCK
        return out

    mean_h = t["top"].reshape(32, 16, 32, 16).mean(axis=(1, 3)) - WATER_TOP
    biome = np.select([mean_h < -150, mean_h < 0, mean_h < 4, mean_h < 300, mean_h < 1100, mean_h < 1600],
                      ["minecraft:deep_ocean", "minecraft:ocean", "minecraft:beach", "minecraft:plains",
                       "minecraft:forest", "minecraft:windswept_hills"], "minecraft:snowy_slopes").astype(object)
    if t.get("ring"):
        biome[:] = "minecraft:deep_ocean"      # the flat generator's biome, so water colour matches at the join
    if t.get("genlike") is not None and t["genlike"].any():
        biome[mean_h < -60] = handover.GENERATOR_BIOME   # the relief generator's biome, on the band's open sea
    return chunks.RegionColumns(layer, np.maximum(top, WATER_TOP), top, biome, t.get("present"))


def category(t: dict, ring: bool) -> str:
    if ring:
        return "deep sea (generator floor)"
    hm = t["top"] - WATER_TOP
    land = (hm > 0).mean()
    if land > 0.98 and np.median(hm) > 900:
        return "high mountain"
    if land > 0.98:
        return "land, below 900 m"
    if land > 0.02:
        return "coast"
    return "shallow sea (squeezed floor)"


# ------------------------------------------------------------------------------------------------------- writing
_MAP = None


def _job(args):
    rx, rz, ring, out_dir, kind, level, bands, detail, rock_depth, ho = args
    global _MAP
    HANDOVER.clear()
    HANDOVER.update(ho)
    if _MAP is None:
        _MAP = Map()
    t0 = time.perf_counter()
    t = terrain(_MAP, rx, rz, ring, detail)
    t1 = time.perf_counter()
    payloads, st = chunks.encode_region(rx, rz, columns(t, bands, rock_depth), PAL, kind, level)
    t2 = time.perf_counter()
    sizes = anvil.write_region(Path(out_dir) / anvil.region_name(rx, rz), payloads, kind)
    t3 = time.perf_counter()
    hm = t["top"] - WATER_TOP
    from .cleanup import mask_to_hex
    return {"rx": rx, "rz": rz, "ring": ring, "category": category(t, ring),
            "present": mask_to_hex(t["present"]), "chunks_written": int(t["present"].sum()),
            "terrain_s": t1 - t0, "encode_s": t2 - t1, "write_s": t3 - t2, **sizes, **st,
            "mean_col": float((np.maximum(t["top"], WATER_TOP) - MIN_Y).mean()),
            "max_y": int(t["top"].max()), "min_y": int(t["top"].min()), "land_share": float((hm > 0).mean())}


def write(out_dir, regions, ring_set, workers=4, kind=anvil.ZLIB, level=6, bands=True, detail=True, rock_depth=0,
          handover_dir=None, band=448.0):
    Path(out_dir).mkdir(parents=True, exist_ok=True)
    ho = {}
    if handover_dir:
        ho = {"floor_dir": str(handover_dir), "strip": set(strip_regions()[0]), "band": band}
    jobs = [(rx, rz, (rx, rz) in ring_set, str(out_dir), kind, level, bands, detail, rock_depth, ho)
            for rx, rz in regions]
    t = time.perf_counter()
    if workers == 1:
        res = [_job(j) for j in jobs]
    else:
        with ProcessPoolExecutor(workers) as ex:
            res = list(ex.map(_job, jobs))
    return res, time.perf_counter() - t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out_dir")
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    ap.add_argument("--compression", default="zlib", choices=["zlib", "lz4", "none"])
    ap.add_argument("--level", type=int, default=6)
    ap.add_argument("--bands", type=int, default=1)
    ap.add_argument("--rock-depth", type=int, default=0, help="experiment: air below this many blocks of rock")
    ap.add_argument("--handover", default="", help="region dir of the relief generator's floor, sampled on a server")
    ap.add_argument("--limit", type=int, default=0, help="write only the first N regions (for quick checks)")
    ap.add_argument("--regions", default="", help="rx,rz;rx,rz;... instead of the strip and ring")
    a = ap.parse_args()
    kind = {"zlib": anvil.ZLIB, "lz4": anvil.LZ4, "none": anvil.NONE}[a.compression]
    strip, ring = strip_regions()
    if a.regions:
        regs = [tuple(int(v) for v in r.split(",")) for r in a.regions.split(";")]
    else:
        regs = strip + ring
    if a.limit:
        regs = regs[:a.limit]
    res, wall = write(a.out_dir, regs, set(ring), a.workers, kind, a.level, bool(a.bands),
                      rock_depth=a.rock_depth, handover_dir=a.handover or None)
    summary = {"regions": len(res), "wall_s": wall, "workers": a.workers, "compression": a.compression,
               "level": a.level, "bands": a.bands, "rock_depth": a.rock_depth, "per_region": res}
    Path(a.out_dir, "write_stats.json").write_text(json.dumps(summary, indent=1))
    manifest = {anvil.region_name(r["rx"], r["rz"]): r["present"] for r in res}   # for render/cleanup.py
    Path(a.out_dir, "manifest.json").write_text(json.dumps(manifest))
    print(f"{len(res)} regions in {wall:.1f} s with {a.workers} workers "
          f"({len(res) / wall * 60:.1f} regions per minute); {sum(r['file'] for r in res) / 2**20:.1f} MiB")


if __name__ == "__main__":
    main()
