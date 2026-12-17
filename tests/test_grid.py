"""The grid check: every level and every tile shares one origin."""

import dataclasses
import random

import pytest

from sim.grid import Grid


@pytest.fixture(scope="module")
def grid() -> Grid:
    return Grid.load()


def test_config_is_valid(grid):
    grid.validate()
    assert grid.x0 % 512 == 0 and grid.z0 % 512 == 0
    assert set(grid.levels) == {"L0", "L1", "L2"}
    assert grid.levels["L2"] == 1  # one pixel is one block is one metre


def test_levels_cover_the_same_ground(grid):
    bounds = {(w.x0, w.z0, w.x1, w.z1) for w in map(grid.world, grid.levels)}
    assert len(bounds) == 1


def test_planet_level_matches_the_brief(grid):
    w = grid.world("L0")
    # "about 3,400 x 3,000 pixels", and room for 192 km by 169 km of land;
    # on 17 Dec 2026 Nick added sea in the south for the island chain: 72 more regions, 576 more pixels
    # and 24 regions of ocean in the west for New Vincentia: 192 more pixels
    assert abs(w.width - (3400 + 192)) <= 50 and abs(w.height - (3000 + 576)) <= 50
    assert w.width * w.scale >= 192_000 and w.height * w.scale >= 169_000


def test_block_zero_is_a_pixel_corner_at_every_level(grid):
    for level in grid.levels:
        w = grid.world(level)
        row, col = w.pixel_of(0, 0)
        assert w.block_of(row, col) == (0, 0)


def test_pixels_nest_across_levels(grid):
    rng = random.Random(0)
    l0, l1, l2 = (grid.world(k) for k in ("L0", "L1", "L2"))
    for _ in range(2000):
        x = rng.randrange(grid.x0, grid.x1)
        z = rng.randrange(grid.z0, grid.z1)
        r2, c2 = l2.pixel_of(x, z)
        r1, c1 = l1.pixel_of(x, z)
        r0, c0 = l0.pixel_of(x, z)
        assert l2.block_of(r2, c2) == (x, z)
        assert (r2 // 8, c2 // 8) == (r1, c1)
        assert (r1 // 8, c1 // 8) == (r0, c0)
        # a coarse pixel's corner is a corner at every finer level
        bx, bz = l0.block_of(r0, c0)
        assert l1.block_of(*l1.pixel_of(bx, bz)) == (bx, bz)


def test_tiles_partition_the_world(grid):
    tiles = list(grid.tiles())
    assert len(tiles) == len(set(tiles)) == grid.regions_x * grid.regions_z
    first, last = grid.tile(*tiles[0]), grid.tile(*tiles[-1])
    assert (first.x0, first.z0) == (grid.x0, grid.z0)
    assert (last.x1, last.z1) == (grid.x1, grid.z1)
    assert first.shape == (512, 512)


def test_tiles_are_region_files(grid):
    # Region r.tx.tz holds blocks tx*512 .. tx*512+511, negatives included.
    for x, z in [(0, 0), (511, 511), (512, -1), (-1, -512), (-513, 1023)]:
        tx, tz = grid.tile_of(x, z)
        assert grid.tile(tx, tz).contains(x, z)
    assert grid.tile_of(-1, -1) == (-1, -1)
    assert grid.tile(-1, -1).x0 == -512 and grid.tile(-1, -1).x0 % 16 == 0


def test_tile_margins_overlap_neighbours(grid):
    a, b = grid.tile(0, 0, margin=64), grid.tile(1, 0, margin=64)
    assert a.shape == (640, 640)
    assert a.x1 - b.x0 == 128
    # the shared strip is the same blocks in both windows
    assert a.block_of(0, a.pixel_of(b.x0, a.z0)[1]) == b.block_of(0, 0)


def test_windows_off_the_pixel_lines_are_refused(grid):
    grid.window("L1", -512, -512, 512, 512)
    with pytest.raises(ValueError):
        grid.window("L1", -510, -512, 512, 512)
    with pytest.raises(ValueError):
        grid.window("L0", 0, 0, 96, 64)


def test_bad_configs_are_refused(grid):
    for change in (
        {"x0": grid.x0 + 16},
        {"levels": {"L0": 64, "L1": 12, "L2": 1}},
        {"levels": {"L0": 64, "L1": 6, "L2": 1}},
        {"tile_blocks": 256},
    ):
        with pytest.raises(ValueError):
            dataclasses.replace(grid, **change).validate()


def test_seeds_are_stable_and_distinct(grid):
    assert grid.seed_for("erosion") == grid.seed_for("erosion")
    seeds = {
        grid.seed_for("erosion"),
        grid.seed_for("climate"),
        grid.seed_for("erosion", 0, 0),
        grid.seed_for("erosion", 1, 0),
        grid.seed_for("erosion", 0, 1),
    }
    assert len(seeds) == 5
    # Pinned: the same on every machine and every Python version.
    fixed = dataclasses.replace(grid, seed=1)
    assert fixed.seed_for("erosion", 3, -2) == 6129207707709041930
