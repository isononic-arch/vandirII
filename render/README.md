# Render

Tile detail and block writing. Built for M1 (the height and plumbing test) on 18 December 2026.
Measurements and method: `studies/m1/README.md`.

## What is here

| File | What it does |
| --- | --- |
| `handover.py` | Hand-over from written sea tiles to the relief-floor generator, and a fast reader of the floor from region files |
| `cleanup.py` | Removes chunks the server generated and saved (it would regenerate them identically); run with the server stopped |
| `nbt.py` | Reads and writes NBT, the game's binary data format |
| `anvil.py` | Reads and writes region files (`.mca`): deflate, none and LZ4 (lz4-java's framing) |
| `chunks.py` | The purpose-written block writer: a whole region of columns to Minecraft 26.3 chunks, with numpy |
| `testworld.py` | The M1 test world: a summit-to-sea strip of South-west at 1 m. A plumbing test, not final terrain |
| `tile.py` | The West test tile (M3): 8 m ground and 8 m soil and plant maps to 1 m blocks over a 4 x 4 km box, with river and creek channels, tidal flat, rock by unit, soil and ground plants (no trees). Settings in `config/tile.yaml`; method in `studies/tile/README.md` |
| `tile_views.py` | Pictures (surface map, 8 m against 1 m relief, oblique view) and the read-back check for the test tile |
| `seafloor.py` | The squeeze of the deep sea floor (proposal from the squeeze study), and `top_block_y`: the one vertical convention |
| `datapack/` | The height pack, the relief-floor water generator and two flat fallbacks (below) |

## The vertical convention (changed 18 December 2026, Nick's ruling)

One function, `seafloor.top_block_y`, and one setting, `vertical.water_top_y: 62` in `config/world.yaml`:

- The top water block is **y 62**, as in vanilla. `sea_level: 63` keeps its vanilla meaning (feet on the shore).
- Ground h metres above the sea has its top block at y 62 + round(h); feet stand at y 63 + h. The summit
  (1,859 m) has its top block at y 1921, feet at y 1922.
- A sea floor of game depth D has its top block at y 62 - round(D), under D blocks of water.
- What changed: the first M1 writer, the flat generators and the squeeze used y 63 for the top water block, so
  every height was one block higher. Every floor y in `studies/seafloor/README.md` is one block higher than the code
  now gives. `tests/test_seafloor.py` pins the convention.

| Where | Top water block | How it is known |
| --- | --- | --- |
| Vanilla 26.3 ocean (`sea_level: 63`) | y 62 | Measured: a 26.3 noise generator with `sea_level: 63` fills water to y 62, not y 63 |
| Our writer (`render/chunks.py` via `testworld.py`) | y 62 | `vertical.water_top_y`; tests; Paper read-back (studies/m1) |
| `vandir_sea_relief` (main) | y 62 | `sea_level: 63`; Paper read-back at the join |
| `vandir_sea_preset`, `vandir_sea_dimension` (flat fallbacks) | y 62 | Their layers; `tests/test_writer.py` |
| First M1 version (superseded) | y 63 | |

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
| `vandir_sea_relief` | **Main design (Nick's ruling, 18 December).** Replaces the overworld's generator with open sea over a gently noisy floor centred on y -50: long swells (noise with features several hundred metres to about a kilometre across, 4.4 blocks), a ripple (0.7 blocks) and fine roughness (0.4 blocks); top two sand and one gravel, or three gravel in patches; stone; bedrock; water to y 62; a featureless biome `vandir:open_sea`; no structures, features or mobs | Yes, on five regions far apart: floor y -54 to y -45 (1st to 99th percentile y -52 to -46, mean -49.2), one-block steps only, gravel on 13 to 22% of the floor; identical in two fresh worlds with the same seed; join invisible (studies/m1) |
| `vandir_height` | Overworld from y -64 to y 2031 (height 2,096). The vanilla 26.3 dimension type with only `min_y`, `height` and `logical_height` changed | A block at y 2031 places; y 2032 is refused as "out of this world" |
| `vandir_sea_preset` | Fallback, flat (floor y -50, water to y 62). Option A: a flat world preset, `vandir:open_sea`, chosen with `level-type=vandir:open_sea` when the world is made | Yes |
| `vandir_sea_dimension` | Fallback, flat (floor y -50, water to y 62). Option B: replaces the overworld's generator with the same flat layers, on any world, new or old | Yes, also on a world first made with vanilla generation |

The flat fallbacks' column: bedrock at y -64; stone y -63 to y -53; gravel at y -52; sand at y -51 and y -50; water
y -49 to y 62; no structures, no features, no mobs; biome deep ocean. The earlier noise variant (B2) became
`vandir_sea_relief` and was removed.

**Proposal: `vandir_sea_relief` with `vandir_height`**, and the server's `level-seed` fixed at 20261215 (the
generated floor depends on the seed). Among the flat fallbacks, the dimension override (B) is better than the preset
(A): identical chunks at the same speed, and it also works when added to a world that already exists.

### The hand-over to generated sea

- Written tiles stop where their squeezed floor comes down to y -50: 932 m true depth on the relief curve, 415 m on
  softlog, 145 m on tanh, 112 m with no squeeze.
- The generator's floor is seed noise in 26.3's new noise format (`base_amplitude`, `base_octave`, `octave_count`).
  It was not reimplemented. It is **sampled**: the hand-over band's regions are generated once on a scratch server
  with the same seed and packs, and the floor is read from the saved files (`handover.floor_of_region`, about 0.07 s
  a region). Measured: the generated regions of the test world were 100% identical to the scratch sample.
- Over the last 448 m the written floor blends smoothly (quintic) from the squeezed ground to that sampled floor, so
  the last written column equals the generator's column at the same spot, materials and biome included.
- Region files are sparse: chunks wholly beyond the blend band are not written; the server generates them. Chunks
  partly in the band copy the generator's top block (sand, or a gravel patch) where they reach it.
- Tried and measured: this works (studies/m1/README.md). A band where both are flat was not needed.
- Paper 26.3 has no setting that stops generated chunks being saved. `cleanup.py` removes them again with the server
  stopped, keeping our chunks (a manifest) and any chunk players spent over a minute in.
