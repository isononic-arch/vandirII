# Render

Tile detail and block writing. Built for M1 (the height and plumbing test) on 18 December 2026.
Measurements and method: `studies/m1/README.md`.

## What is here

| File | What it does |
| --- | --- |
| `handover.py` | Hand-over from written sea tiles to the relief-floor generator, and a fast reader of the floor from region files |
| `nbt.py` | Reads and writes NBT, the game's binary data format |
| `anvil.py` | Reads and writes region files (`.mca`): deflate, none and LZ4 (lz4-java's framing) |
| `chunks.py` | The purpose-written block writer: a whole region of columns to Minecraft 26.3 chunks, with numpy |
| `testworld.py` | The M1 test world: a summit-to-sea strip of South-west at 1 m. A plumbing test, not final terrain |
| `seafloor.py` | The squeeze of the deep sea floor (proposal from the squeeze study) |
| `datapack/` | The height pack and three forms of the water generator (below) |

## The block writer comparison (PROPOSAL for DECISIONS.md)

Judged on correctness for 26.3, then speed, then upkeep, all on the same region: the summit of South-west,
region (-136, 33), columns up to y 1930.

| Candidate | Correct for 26.3? | Speed, one region, one core | Upkeep |
| --- | --- | --- | --- |
| Purpose-written (`chunks.py`) | Yes. Paper 26.3 loads it with no chunk errors; 432 of 432 block checks across 6 regions and 75 of 75 on this one pass | 11.6 to 12.3 s | About 400 lines that we own. Must follow format changes ourselves (26.x changed palette entries to plain strings); a test compares it with what Paper writes |
| amulet-core 1.9.54 (with PyMCTranslate 397) | Yes. Writes data version 5023 and 26.x palettes, reads the height pack's limits from the world; Paper loads it, 75 of 75 checks pass. Leaves heightmaps empty and writes no biomes (the server fills both) | About 55 s (47 s of it saving) | Maintained, and already knows 26.4. Heavy: needs Python 3.12 here, since its leveldb part did not build on 3.13 |
| anvil-parser2 0.10.6, anvil-parser 0.9.0 | No. They write only the pre-1.18 layout (a `Level` compound, sections 0 to 15, a `Palette` key) and cannot describe y -64 to y 2031 | Not timed | Last release July 2024 |
| mcworldlib 2023.7.13, nbtlib 2.0.4 | Not block writers for 26.x (mcworldlib's last release is 2023; nbtlib is an NBT library only) | Not timed | |
| WorldPainter scripting; the archive's writer | Not tested in the cloud. WorldPainter is a desktop program for the PC. The archive was not opened | | |

**Proposal: the purpose-written writer**, with amulet-core kept as an independent reader and as the fallback writer.

- Both write correct 26.3 chunks. The purpose-written one is about 4.5 times faster on the heaviest region, and its
  output carries heightmaps and biomes.
- The whole map is about 34,000 land and 73,500 sea regions. At the measured speeds that is about 14 hours on this
  machine's 4 cores (inferred from the strip). Amulet was timed on the mountain region only; if it is 4.5 times
  slower everywhere, that is about 60 hours (inferred, not measured).
- The risk is upkeep: when Mojang changes the chunk format, ours breaks until we follow it. `tests/test_writer.py`
  and `studies/m1/verify.py` catch that against a real Paper server.

## Datapacks (`datapack/`)

Pack format 121 (`min_format` and `max_format`, the 26.3 data pack format, from the 26.3 server jar's `version.json`).

| Pack | What it does | Checked on Paper 26.3 |
| --- | --- | --- |
| `vandir_sea_relief` | **Main design (Nick's ruling, 18 December).** Replaces the overworld's generator with open sea over a gently noisy floor centred on y -50: a broad noise (features about 1 to 2 km across, 5 blocks) plus a faint ripple (0.8 blocks); two sand, one gravel, stone, bedrock; water to y 63; a featureless biome `vandir:open_sea`; no structures or mobs | Yes. Floor y -53 to y -46 (1st to 99th percentile), one-block steps; join invisible (below) |
| `vandir_height` | Overworld from y -64 to y 2031 (height 2,096). The vanilla 26.3 dimension type with only `min_y`, `height` and `logical_height` changed | A block at y 2031 places; y 2032 is refused as "out of this world" |
| `vandir_sea_preset` | Fallback, flat. Option A: a flat world preset, `vandir:open_sea`, chosen with `level-type=vandir:open_sea` when the world is made | Yes |
| `vandir_sea_dimension` | Fallback, flat. Option B: replaces the overworld's generator with the same flat layers, on any world, new or old | Yes, also on a world first made with vanilla generation |
| `vandir_sea_noise` | Option B2: the same, as a noise generator with its own noise settings and a featureless biome | Yes |

The flat fallbacks' column: bedrock at y -64; stone y -63 to y -55; gravel at y -54; sand at y -53 and
y -52 (the floor, as proposed in the squeeze study); water y -51 to y 63; no structures, no features, no mobs; biome
deep ocean. The test world's ring tiles copy this column exactly, so the join shows no change of floor or water colour.

**Proposal: `vandir_sea_relief` with `vandir_height`**, and the server's `level-seed` fixed at 20261215 (the
generated floor depends on the seed). Among the flat fallbacks, the dimension override (B) is better than the preset
(A): identical chunks at the same speed, and it also works when added to a world that already exists.

### The hand-over to generated sea

- Written tiles stop where their squeezed floor comes down to the generator's level (on the relief curve, about
  961 m true depth for y -50).
- The generator's floor is seed noise in 26.3's new noise format (`base_amplitude`, `base_octave`, `octave_count`).
  It was not reimplemented. It is **sampled**: the hand-over band's regions are generated once on a scratch server
  with the same seed and packs, and the floor is read from the saved files (`handover.floor_of_region`, about 0.07 s
  a region). Measured: the generated regions of the test world were 100% identical to the scratch sample.
- Over the last 448 m the written floor blends smoothly (quintic) from the squeezed ground to that sampled floor, so
  the last written column equals the generator's column at the same spot, materials and biome included.
- Tried and measured: this works (below). A band where both are flat was not needed.

## For the lead to settle with Nick

- **Water to y 63 or y 62.** The brief says vanilla sea level, y 63. In vanilla, `sea_level: 63` fills water up to
  y 62 (B2 showed this before it was corrected to match). Our writer and the flat generator fill water up to y 63,
  so the sea surface stands one block above a vanilla ocean. They agree with each other, so there is no seam. It
  matters only for the peninsula: if its quays were built against vanilla water at y 62, the new sea is a block
  higher. To check against the live world before the inlay.
