"""The shared grid: one origin for every raster and every tile.

Axes follow Minecraft. x grows east and z grows south, so a raster indexed
[row, col] = [z, x] has north at the top and no layer ever needs flipping.

The single rule that keeps every layer aligned: a pixel at a level with
scale s covers blocks [k*s, (k+1)*s) for whole k, counted from block 0.
Scales divide the tile size, and the world origin lies on tile lines, so
pixels at every level nest exactly inside tiles and inside each other.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

import yaml

CONFIG = Path(__file__).resolve().parent.parent / "config" / "world.yaml"


@dataclass(frozen=True)
class Window:
    """A rectangle of the grid at one resolution level."""

    level: str
    scale: int   # blocks per pixel
    x0: int      # west edge, in blocks
    z0: int      # north edge, in blocks
    width: int   # pixels, east-west
    height: int  # pixels, north-south

    @property
    def x1(self) -> int:
        return self.x0 + self.width * self.scale

    @property
    def z1(self) -> int:
        return self.z0 + self.height * self.scale

    @property
    def shape(self) -> tuple[int, int]:
        """Array shape, (rows, cols)."""
        return (self.height, self.width)

    def contains(self, x: int, z: int) -> bool:
        return self.x0 <= x < self.x1 and self.z0 <= z < self.z1

    def pixel_of(self, x: int, z: int) -> tuple[int, int]:
        """(row, col) of the pixel holding block x, z."""
        return ((z - self.z0) // self.scale, (x - self.x0) // self.scale)

    def block_of(self, row: int, col: int) -> tuple[int, int]:
        """(x, z) of a pixel's north-west block."""
        return (self.x0 + col * self.scale, self.z0 + row * self.scale)


@dataclass(frozen=True)
class Grid:
    seed: int
    tile_blocks: int
    x0: int
    z0: int
    regions_x: int
    regions_z: int
    levels: dict[str, int]

    @classmethod
    def load(cls, path: Path = CONFIG) -> "Grid":
        cfg = yaml.safe_load(Path(path).read_text())
        g = cfg["grid"]
        grid = cls(
            seed=int(cfg["seed"]),
            tile_blocks=int(g["tile_blocks"]),
            x0=int(g["origin_block"][0]),
            z0=int(g["origin_block"][1]),
            regions_x=int(g["size_regions"][0]),
            regions_z=int(g["size_regions"][1]),
            levels={k: int(v) for k, v in g["levels"].items()},
        )
        grid.validate()
        return grid

    def validate(self) -> None:
        t = self.tile_blocks
        if t != 512:
            raise ValueError("tiles are region files: tile_blocks must be 512")
        if self.x0 % t or self.z0 % t:
            raise ValueError("origin_block must lie on region lines")
        if self.regions_x <= 0 or self.regions_z <= 0:
            raise ValueError("size_regions must be positive")
        for name, s in self.levels.items():
            if s <= 0 or t % s:
                raise ValueError(f"scale of {name} must divide the tile size")
        ordered = sorted(self.levels.values())
        for fine, coarse in zip(ordered, ordered[1:]):
            if coarse % fine:
                raise ValueError("each level's scale must be a multiple of the next finer one")

    @property
    def x1(self) -> int:
        return self.x0 + self.regions_x * self.tile_blocks

    @property
    def z1(self) -> int:
        return self.z0 + self.regions_z * self.tile_blocks

    def window(self, level: str, x0: int, z0: int, x1: int, z1: int) -> Window:
        """A window from block bounds. Edges must lie on the level's pixel lines."""
        s = self.levels[level]
        if any(v % s for v in (x0, z0, x1, z1)):
            raise ValueError(f"bounds must be multiples of {s} blocks at {level}")
        if x1 <= x0 or z1 <= z0:
            raise ValueError("window is empty")
        return Window(level, s, x0, z0, (x1 - x0) // s, (z1 - z0) // s)

    def world(self, level: str) -> Window:
        """The whole world at one level."""
        return self.window(level, self.x0, self.z0, self.x1, self.z1)

    def tile(self, tx: int, tz: int, margin: int = 0) -> Window:
        """Region file r.tx.tz at one pixel per block, with an overlap margin in blocks."""
        t = self.tile_blocks
        return self.window(
            "L2", tx * t - margin, tz * t - margin, (tx + 1) * t + margin, (tz + 1) * t + margin
        )

    def tile_of(self, x: int, z: int) -> tuple[int, int]:
        """(tx, tz) of the region file holding block x, z."""
        return (x // self.tile_blocks, z // self.tile_blocks)

    def tiles(self) -> Iterator[tuple[int, int]]:
        """Every tile of the world, north to south, west to east."""
        t = self.tile_blocks
        for tz in range(self.z0 // t, self.z1 // t):
            for tx in range(self.x0 // t, self.x1 // t):
                yield (tx, tz)

    def seed_for(self, stage: str, tx: int | None = None, tz: int | None = None) -> int:
        """A seed for a stage, or for one tile of a stage.

        Hashed with SHA-256 so the cloud and the PC get the same number.
        Random fields that cross tile edges must be keyed on world position,
        never on a tile seed, or neighbouring tiles will disagree in their margins.
        """
        key = f"{self.seed}:{stage}" if tx is None else f"{self.seed}:{stage}:{tx}:{tz}"
        return int.from_bytes(hashlib.sha256(key.encode()).digest()[:8], "big")
