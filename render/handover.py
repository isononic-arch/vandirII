"""Hand-over from written sea tiles to the relief-floor water generator (render/datapack/vandir_sea_relief).

The generator's floor is seed-noise (26.3 noise, `base_octave` format), which is not reimplemented here. Instead it is
SAMPLED: the hand-over band's regions are generated once on a scratch server with the same seed and datapacks, and
their floor is read from the saved files (OCEAN_FLOOR heightmaps). For a fixed seed that is exact by construction.

Inside the band the written floor converges smoothly on that surface, so the last written column equals the first
generated one. The outermost columns also copy the generator's materials and biome.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from . import anvil, chunks

GENERATOR_BIOME = "vandir:open_sea"


def floor_of_region(path) -> np.ndarray:
    """(512, 512) y of the top solid block, [z, x], from a region's OCEAN_FLOOR heightmaps."""
    raw = anvil.read_region(path)
    out = np.full((512, 512), np.nan)
    key = b"\x0c\x00\x0bOCEAN_FLOOR"          # long-array tag, then the name; read just this array
    for (lx, lz), b in raw.items():
        i = b.find(key)
        if i < 0:
            continue
        n = int.from_bytes(b[i + len(key):i + len(key) + 4], "big")
        longs = np.frombuffer(b, ">i8", count=n, offset=i + len(key) + 4)
        hm = chunks.unpack_indices(longs, 12, 256).reshape(16, 16)
        out[lz * 16:(lz + 1) * 16, lx * 16:(lx + 1) * 16] = hm + chunks.MIN_Y - 1
    return out


def distance_to_regions(rx: int, rz: int, written: set) -> np.ndarray:
    """(512, 512) distance in blocks from each block centre of region (rx, rz) to the nearest region in `written`."""
    c = np.arange(512) + 0.5
    X = rx * 512 + c[None, :]
    Z = rz * 512 + c[:, None]
    d = np.full((512, 512), np.inf)
    for i in range(-2, 3):
        for j in range(-2, 3):
            if (rx + i, rz + j) in written:
                cx, cz = (rx + i) * 512 + 256, (rz + j) * 512 + 256
                dd = np.hypot(np.maximum(np.abs(X - cx) - 256, 0), np.maximum(np.abs(Z - cz) - 256, 0))
                d = np.minimum(d, dd)
    return d


def weight(d: np.ndarray, band: float) -> np.ndarray:
    """0 at the written area, 1 from `band` blocks out; smooth (quintic) between."""
    t = np.clip(d / band, 0.0, 1.0)
    return t * t * t * (t * (t * 6 - 15) + 10)


def load_floor(region_dir, rx, rz) -> np.ndarray:
    f = Path(region_dir) / anvil.region_name(rx, rz)
    if not f.exists():
        raise FileNotFoundError(f"generator floor not sampled for region {rx},{rz}: {f}")
    return floor_of_region(f)


def surface_of_region(path, need=None) -> tuple[np.ndarray, np.ndarray]:
    """(floor y, top block name) per column [z, x] of a region. Top blocks only for chunks where need[lz, lx]."""
    raw = anvil.read_region(path)
    floor = floor_of_region(path)
    top = np.full((512, 512), "", dtype=object)
    for (lx, lz), b in raw.items():
        if need is not None and not need[lz, lx]:
            continue
        c = chunks.decode_chunk(b)
        f = floor[lz * 16:(lz + 1) * 16, lx * 16:(lx + 1) * 16]
        for z in range(16):
            for x in range(16):
                top[lz * 16 + z, lx * 16 + x] = chunks.block_at(c, x, int(f[z, x]), z)
    return floor, top


def load_surface(region_dir, rx, rz, need=None):
    f = Path(region_dir) / anvil.region_name(rx, rz)
    if not f.exists():
        raise FileNotFoundError(f"generator floor not sampled for region {rx},{rz}: {f}")
    return surface_of_region(f, need)
