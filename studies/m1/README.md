# M1 cloud half: the height and plumbing test

Built 18 December 2026 on branch `claude/m1-test-kit`. The PC half (frame rate, Distant Horizons, a look in the game)
is `PC_CHECKLIST.md`. Proposals for `DECISIONS.md` are in `render/README.md`.

Every number below is marked **measured** (on this cloud machine: 4 cores, 16 GB) or **inferred** (worked out from
measured numbers). Nothing was assumed.

## What was built

- A block writer of our own (`render/nbt.py`, `anvil.py`, `chunks.py`) for Minecraft 26.3, compared with the
  libraries that install (`render/README.md`).
- Datapacks (`render/datapack/`): the world from y -64 to y 2031; the water generator with a gently noisy floor near
  y -50 (main design, after Nick's ruling); and two flat forms kept as fallbacks.
- A test world (`render/testworld.py`): a strip of South-west at 1 block per metre, from just past its summit
  (1,859 m on the 64 m map, y 1930 with fine detail) down a south-west ridge, across the coast and out to sea
  about 365 m deep (squeezed to y -30). 191 regions in the strip, and a ring of 116 regions around it. In the final version the ring is the hand-over
  band: its floor converges on the generator's own floor (below). The first version's ring was flat sea at y -52.
- A headless Paper 26.3 harness (`paper.py`), the checks (`verify.py`, `generators.py`, `relief_floor.py`,
  `handover_check.py`), a chunk-size test with trees (`heavy_chunks.py`) and the storage extrapolation
  (`storage.py`, `storage.py budget`).
- A clean-up tool (`render/cleanup.py`) that keeps the world sparse.

### Why the strip is not 8 regions by 4

- The summit is 11.3 km from the nearest coast and 14.7 km from water deeper than 300 m (measured on the 64 m map).
  An 8-region strip is 4.1 km long, so it cannot hold both the summit and the sea.
- The strip follows the shortest line from the summit to deep water, about 17.5 km long and 2 km wide. In whole
  regions on a diagonal that is 191 regions.
- The strip's cut sides drop steeply through the ring to the generated sea floor (from up to 1,900 m in 448 m).
  That is a test artefact, not terrain.

### What the test terrain is (and is not)

- Height: a smooth Catmull-Rom upsample of the 64 m whole-map heights, plus value noise keyed on world position
  (wavelengths 256 m down to 4 m, a few metres high, more on steep ground). Neighbouring regions meet within the
  normal block-to-block step (tested).
- Columns: one bedrock layer; stone with bands of andesite, tuff, deepslate and smooth basalt 3 to 15 m thick,
  tilted gently; 0 to 3 blocks of dirt under grass; bare rock on slopes over 42 degrees; coarse dirt and gravel above
  1,200 m; snow blocks above 1,600 m (a winter look chosen for the test, not a snowline from the climate model); sand
  on low flat shores; sand or gravel on the sea floor; the sea floor through the relief squeeze; water up to y 62 (y 63 in the first version).
- No trees, rivers, lakes, caves or strata from the geology model. Final chunks will be heavier than these.

## Minecraft 26.3 facts used, and where they come from

| Fact | Value | Source |
| --- | --- | --- |
| Data version | 5023 | `version.json` inside the 26.3 server jar (Mojang's version manifest) |
| Data pack format | 121 (`min_format` / `max_format`) | Same file, and the game's own built-in packs |
| Java needed | 25 | The 26.3 version manifest; Paper 26.3 would not start on Java 21 |
| Paper build tested | 26.3 build 277 (stable, 12 Dec 2026) | `fill.papermc.io` |
| World folder | Overworld regions in `world/dimensions/minecraft/overworld/region/` | Seen in a world Paper 26.3 made |
| Chunk layout | `sections` with `block_states` and `biomes`, `Heightmaps`, `Status`, `isLightOn`, no `Level` wrapper | Chunks Paper 26.3 wrote, decoded here; [Chunk format](https://minecraft.wiki/w/Chunk_format) |
| Palettes | A default block state is a plain string; one with properties is `{id, properties}`; a mixed list wraps strings as `{"": name}` | Seen in chunks Paper 26.3 wrote after `setblock` of logs and snowy grass |
| Dimension type and worldgen JSON | Taken from the 26.3 data generator's output, then edited | `java -DbundlerMainClass=net.minecraft.data.Main -jar server.jar --server --reports` |
| Region files | 8 KiB header, chunks in whole 4 KiB sectors; compression 2 = deflate, 3 = none, 4 = LZ4 | [Region file format](https://minecraft.wiki/w/Region_file_format); LZ4 checked by Paper loading our LZ4 file |
| Compression setting | `region-file-compression` in `server.properties` (Paper's own setting was merged into it in 26.1) | [Paper 26.1 release notes](https://papermc.io/news/26-1) |

Could not confirm: whether any Paper fork with the Linear region format supports 26.x. LinearPaper's README says it
is Paper-based from 1.20.6 with a `config/linear.yml` switch, and its repository was last updated in April 2025
([LinearPaper](https://github.com/StupidCraft/LinearPaper)); no 26.x build was found. Its patches come from Kaiiju,
a Folia fork. Treat Linear as unavailable for 26.3 until a build is found.

## Checks in Paper 26.3 (measured)

First version: water to y 63 and a flat ring at y -52. The final version's checks are in the next sections.

| Check | Result |
| --- | --- |
| Height pack | A block placed at y 2031; y 2032 refused ("out of this world") |
| Test world loads | No chunk errors. 6 sample regions (summit, high mountain, land below 900 m, coast, shallow sea, ring) force-loaded and lit |
| Blocks read back by the server | 432 of 432 checks pass: 12 random columns per region, at the bedrock, 4 below the top, just below the top, the top, just above, and the first air |
| The join | At the ring's edge and in the generated chunk beyond it, the columns are identical: bedrock y -64, sand y -53 and y -52, water y -51 to y 63, air above |
| First join attempt | Failed: the ring had a random sand or gravel floor and the biome "ocean", while the generator has sand and "deep ocean". Fixed: written tiles at the generator floor now copy its column and biome (`tests/test_writer.py` checks it) |
| Grass under water | Grass placed under water becomes dirt when the server ticks it. The writer now never puts grass under water |
| Amulet's region | Paper loads it; 75 of 75 checks pass |
| Our LZ4 region | Paper loads it (with `region-file-compression=lz4`); 75 of 75 checks pass |
| Independent reader | amulet-core 1.9.54 opens the Paper 26.3 world, finds the height limits, and reads the blocks we wrote |
| Watchdog | Saving six freshly lit regions at once kept the server busy over 10 s, so Paper printed a thread dump. It is a warning, not a crash |

Not checked: how long the server takes to load and light a region. The timer only caught the force-load command, not
the finish. The PC test should note how long Distant Horizons takes to draw the strip.

## The water generator: preset or datapack (measured)

First version, with the flat floor at y -52 and water to y 63. The flat packs are now fallbacks at y -50 and y 62.

1,024 fresh chunks (one region) generated by force-loading, each option on a fresh server with the height pack.

| Option | Column right? | Entities | Generate 1,024 chunks | Region file after saving |
| --- | --- | --- | --- | --- |
| A: flat world preset (`level-type=vandir:open_sea`) | Yes | None | 7.4 s | 4.01 MiB |
| B: datapack replaces the overworld generator (flat) | Yes | None | 6.6 s | 4.01 MiB |
| B2: the same as a noise generator | Yes, once its sea level was set to 64 (vanilla fills water to one below `sea_level`) | None | 5.8 s | 4.01 MiB |
| B added to a world first made with vanilla generation | Yes | None | 6.8 s | 4.01 MiB |

- The three are equal in content and speed within the noise of one run. B is the proposal (see `render/README.md`).
- **Generated sea is saved too.** Each region the server generates is written to disk at 4.01 MiB, the same as a
  written sea tile. The world fills in wherever players fly or anything generates chunks, Distant Horizons
  included. If the whole frame were ever generated, that is 201,600 regions, about 790 GiB (inferred). Generated
  regions can be deleted at any time and come back identical, so a clean-up step can keep the world sparse.

## Nick's rulings of 18 December: a noisy generated floor, and water to y 62 (measured)

### The vertical convention (changed)

- Top water block **y 62**, as in vanilla (`vertical.water_top_y` in `config/world.yaml`; `sea_level: 63` keeps its
  vanilla meaning). Ground h metres high: top block y 62 + round(h), feet at y 63 + h; summit top block y 1921, feet
  y 1922. Sea floor of game depth D: top block y 62 - round(D).
- One function holds it: `render/seafloor.py`, `top_block_y`, used by the writer; `tests/test_seafloor.py` pins it.
- What changed: the first M1 version (and the squeeze study) put the top water block at y 63, one block high. All the
  storage and speed numbers below that were measured before the change are unaffected by one block.

| Where | Top water block | How it is known |
| --- | --- | --- |
| Vanilla 26.3 ocean (`sea_level: 63`) | y 62 | Measured: a 26.3 noise generator with `sea_level: 63` fills water to y 62 |
| Our writer | y 62 | Measured on the server: water at y 62, air at y 63, at the join |
| `vandir_sea_relief` (main generator) | y 62 | Same server check, generated side |
| `vandir_sea_preset`, `vandir_sea_dimension` (flat fallbacks) | y 62 | Their layers (`tests/test_writer.py`) |
| First M1 version (superseded) | y 63 | |

### The generator: `render/datapack/vandir_sea_relief`

A dimension override with a noise generator: floor height = -49 + 4.4 x (swells, features several hundred metres to
about a kilometre) + 0.7 x (ripple) + 0.4 x (fine roughness); top two sand and one gravel, or three gravel where a
patch noise is high; stone; bedrock at y -64; water to y 62; biome `vandir:open_sea` (no features, no mobs); no
structures.

| Check, on Paper 26.3 | Result |
| --- | --- |
| Not flat | Five regions far apart: floor y -54 to y -45; 1st, 50th and 99th percentiles y -52, -49, -46; mean -49.2 |
| Gentle | Only one-block steps: 2.1 to 2.5% of neighbouring columns differ by one block, none by more |
| Sand and gravel | Gravel on 13 to 22% of the floor, in patches; sand elsewhere |
| Same on every regeneration | Two fresh worlds with the same seed: floor and top block identical in every column of five regions |
| Depends on the seed | Yes: different seeds give different floors. The server's `level-seed` must be fixed (20261215, proposed) |
| Speed | About 6 s for 1,024 chunks, as fast as the flat generator |

### The join, sparse region files and the clean-up (`studies/m1/handover_check.py`)

How it is made:

1. The generator's floor is not reproduced from its noise: 26.3 has a new noise format I could not make bit-exact.
   It is **sampled**: a scratch server with the same seed and packs generates the hand-over band once, and the floor
   and top block are read from its files.
2. Written tiles hand over where their floor comes down to y -50. Over the last 448 m the written floor blends
   smoothly onto the sampled floor; where it reaches it, the columns copy the generator's (sand, or a gravel patch).
3. Region files are sparse: chunks wholly beyond the band are not written; the server generates them. In the test
   ring 91,508 of 118,784 chunks were written (77%); its files are 358 MiB instead of 465.

Tested on the sea end of the ring: 25 ring regions and the 30 generated regions beyond them.

| Check | Result |
| --- | --- |
| Every column the server saved, against what was meant (ours where we wrote; the generator's sample elsewhere) | 7,428,864 of 7,428,864 equal |
| Steps where a written chunk meets a generated one (inside the sparse regions and at region edges) | 13,208 none, 138 one block up, 158 one block down: the generator's own spread |
| Columns either side of the join, asked of the server | Identical: stone, gravel at y -48, sand at y -47 and -46, water from y -45 to y 62, air at y 63 |
| Half-empty written regions | Load without errors; the server fills the missing chunks, matching the sample exactly |
| Clean-up (`render/cleanup.py`, server stopped) | Removed 49,973 generated chunks: 68 files deleted, 28 rewritten; 1,384 MB to 1,179 MB |
| Regeneration after the clean-up | All 55 regions' floors identical to before |

Does Paper 26.3 have a setting that stops generated chunks being saved? **No.** Its configuration has only
save timing (`auto-save-interval`, `max-auto-save-chunks-per-tick`, `flush-regions-on-save`, chunk unload delays;
checked in the 26.3 config files), and a PaperMC forum answer says the same. Vanilla's `save-off` stops all saving,
players' builds included, so it is no answer for a live server. A third-party plugin (RetroWorldPurger, on Modrinth)
discards untouched chunks; it was not tested and its 26.3 support is unknown. So: `render/cleanup.py`, run on a
schedule while the server is stopped (for example at a nightly restart). It keeps our chunks and any chunk players
spent over a minute in.

Storage of written sea for each hand-over rule is in the budget table below.

## Storage (measured on the test world)

"Data" is the compressed chunks with no padding. "File" is the region file on disk. Every chunk of every region here
fits in one 4 KiB sector, so every file is 1,024 sectors plus the header: **4.01 MiB, whatever it holds**.

| Region | Top of ground | As written: data | As written: file | After Paper lit and re-saved it: data | File | Raw NBT before compression | Write time (4 at once) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Summit (-136, 33) | y 1741 to 1930 | 2.91 MiB | 4.01 MiB | 3.27 MiB | 4.01 MiB | 243 MB | 12.0 s |
| High mountain (-145, 39) | y 944 to 1119 | 2.12 MiB | 4.01 MiB | 2.57 MiB | 4.01 MiB | 144 MB | 8.0 s |
| Land below 900 m (-154, 47) | y 277 to 402 | 1.29 MiB | 4.01 MiB | 1.81 MiB | 4.01 MiB | 51 MB | 3.8 s |
| Coast (-155, 49) | y -11 to 135 | 0.91 MiB | 4.01 MiB | 1.47 MiB | 4.01 MiB | 19 MB | 1.9 s |
| Shallow sea, squeezed floor (-158, 53) | y -31 to -30 | 0.52 MiB | 4.01 MiB | 1.05 MiB | 4.01 MiB | 7 MB | 1.2 s |
| Sea at the generator floor (ring) | y -52 | 0.48 MiB | 4.01 MiB | 1.00 MiB | 4.01 MiB | 5 MB | 0.4 s |

The whole test world: 307 regions, 1,230 MiB of files holding 364 MiB of data. Written in 290 s on 4 cores,
63.5 regions a minute. (A first run took 554 s while a library was compiling alongside; 290 s is the clean figure.)

### What could cut it (measured on the same six regions)

| Variant | High mountain data | Land data | Coast data | Sea data | Files |
| --- | --- | --- | --- | --- | --- |
| Deflate level 6 (vanilla's default; the base) | 2.12 MiB | 1.29 | 0.91 | 0.48 to 0.52 | 4.0 MiB each |
| Deflate level 1 | 3.16 | 1.69 | 1.09 | 0.50 to 0.56 | 4.0 to 4.1 MiB |
| Deflate level 9 | 1.96 | 1.23 | 0.89 | 0.48 to 0.52 | 4.0 MiB |
| LZ4 | 3.89 | 1.98 | 1.36 | 0.62 to 0.69 | 5.2 MiB (mountain), summit 8.1 MiB: chunks spill into 2 sectors |
| No compression | 137 | 48 | 19 | 4.9 to 6.9 | 8 to 139 MiB |
| No rock bands (plain stone) | 1.00 | 0.82 | 0.74 | 0.48 to 0.50 | 4.0 MiB |
| Rock only 32 blocks deep, air below (a different floor for written tiles) | 1.14 | 0.96 | 0.85 | 0.48 to 0.52 | 4.0 MiB |
| Whole region file packed with zip (what disk or archive compression sees) | about the same as the data | | | 0.11 (ring) | |

- None of these makes a region file smaller, because the files are made of padding. LZ4 makes mountain files bigger.
- Rock bands roughly double the data in high ground, so real strata will cost data, but not files, until chunks
  pass 4 KiB.
- The summit's chunks average about 3.2 KiB after lighting, close to the 4 KiB step. **Final terrain with trees,
  strata and ground cover will likely push high and forested chunks to 2 sectors (8 MiB files). Inferred, not
  measured.**

## Fitting the server: 250 GB in all, about 150 GB for region files (inferred)

Nick's server plan has 250 GB in total, shared with the live world, Distant Horizons data, backups and plugins, so
the whole map is planned at **about 150 GB of region files, with 200 GB as the generous case**. GB here is
10^9 bytes, as hosts count it (150 GB is 140 GiB).

From `python3 -m studies.m1.storage budget`: the 64 m map, the hand-over at y -50 (the generator's level), the 448 m
blend band, and measured sizes per chunk. "Whole regions" writes every chunk of every region touched; "sparse" writes
only chunks with land, floor above the hand-over, or the blend band, and leaves the rest to the generator.

Measured inputs:

- As written, every chunk of the test world fits in one 4 KiB sector: summit, mountain, land, coast, sea.
- After Paper lit and re-saved it, a land region with a dense forest (6,000 trees in the region, persistent leaves,
  ground plants; `studies/m1/heavy_chunks.py`) averaged 3.5 KiB a chunk, and **10% of its chunks needed two
  sectors**: the file grew from 4.01 to 4.52 MiB (+13%). As written, before light, the same forest was 2.3 KiB a
  chunk and fitted one sector everywhere. Light under canopies is what pushes chunks over.
- Land is 33,957 regions, **142 GB at one sector a chunk**, before a single sea tile. Sparse writing does not shrink
  it: near the coast the blend band covers the rest of every land region.

| Sea stored (hand-over at y -50 unless named) | True depth at hand-over | Sea regions written | Whole regions, bare land | Sparse, bare land | Sparse, land +10% (forest, measured) | Sparse, land at 2 sectors (worst) | Sea alone, sparse | Sparse saves on sea |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Relief squeeze (proposed by the squeeze study) | 932 m | 71,133 | 442 GB | 430 GB | 445 GB | 573 GB | 287 GB | 4% |
| Softlog squeeze | 415 m | 50,546 | 355 GB | 344 GB | 358 GB | 487 GB | 201 GB | 5% |
| Tanh squeeze | 145 m | 36,989 | 298 GB | 286 GB | 300 GB | 428 GB | 143 GB | 8% |
| No squeeze, true depth | 112 m | 28,329 | 262 GB | 247 GB | 261 GB | 389 GB | 104 GB | 13% |
| Written to 60 m, then a 448 m ramp down to y -50 | 60 m | 20,121 | 227 GB | 215 GB | 229 GB | 357 GB | 72 GB | 15% |
| Written to 30 m, then the ramp | 30 m | 15,935 | 210 GB | 196 GB | 210 GB | 338 GB | 53 GB | 20% |

What fits:

- **150 GB: not reachable with plain region files, whatever is done with the sea.** Land alone is 142 GB at one
  sector a chunk, and real forests push it past 150 GB (about 157 GB at the measured +10%). Even with no sea stored
  at all, the land would use the whole budget.
- **200 GB: only just, and only with almost no sea.** Sea written to about 30 m and then ramped to the generator
  floor, with sparse files, is 196 GB with bare land and 210 GB once forests spill: over. No squeeze curve fits.
- The 60 m and 30 m rows are not a squeeze: the stored floor is true down to that depth and then drops 52 to 82
  blocks over 448 m to y -50, a slope of 7 to 10 degrees around every coast. It cannot be seen from a boat; a diver
  would find a steep shelf edge everywhere.
- Raising the generator floor (above) and sparse files each save a few percent to about a fifth of the sea; neither
  touches the land.

What could really change it:

- **A compressing file system on the host** (ZFS or btrfs with compression). The padding is zeros; with it the whole
  map would be about its data (inferred from measured data sizes): land about 45 GB as written and 60 to 70 GB once
  lit with forest; sea about 0.55 MiB a region as written and twice that once lit. Totals once lit: relief squeeze
  about 140 to 150 GB (borderline), softlog about 120 to 130 GB, no squeeze about 95 to 100 GB. Bloom.host's file
  system is not known here and cannot be assumed: ask them. (The chunks are already deflated, so the file system
  gains only the padding.)
- **A compact region format** (the Linear format removes the padding and uses zstd). No server build for 26.x was
  found; it would mean keeping our own Paper fork, which is heavy upkeep.
- **Less land**: region files scale with land area. 150 GB with a little sea (about 20 GB) means about 10% fewer land
  regions with bare land, or about 17% fewer once forests spill by 10% (inferred).
- **A bigger disk or a second host** for the world alone.
- Not real: a lower world height, a shallower rock floor or stronger compression of chunks. Each chunk still takes a
  whole 4 KiB sector (measured: none of these changed a file's size).

## Whole map, first estimate (inferred; superseded by the table above)

This first estimate used whole regions and the old y 63 water top. Kept for its fits and render time.

From `python3 -m studies.m1.storage`: land data per region fitted as a line against mean column height (measured on
the strip's 144 regions that hold land); sea data at the strip's measured mean; whole-map region counts from the 64 m map with
the relief squeeze and the squeeze study's rule (a region is written when it holds land, or floor more than one block
above the generator floor). File size is the measured 4.01 MiB for every written region.

| Generator floor | Land regions | Sea regions written | Region files | Data alone | Generated floor raised (most places) | Render time, 4 cores here |
| --- | --- | --- | --- | --- | --- | --- |
| y -52 (proposed) | 33,957 | 73,525 | 421 GiB | 81 GiB | 2 to 3 blocks | 14.3 h |
| y -50 | 33,957 | 68,337 | 401 GiB | 79 GiB | 4 to 5 blocks | 13.8 h |
| y -48 | 33,957 | 64,900 | 387 GiB | 77 GiB | 6 to 7 blocks | 13.5 h |
| y -45 | 33,957 | 61,157 | 373 GiB | 75 GiB | 9 to 10 blocks | 13.2 h |
| y -40 | 33,957 | 54,885 | 348 GiB | 71 GiB | 14 to 15 blocks | 12.6 h |
| y -30 | 33,957 | 40,768 | 293 GiB | 64 GiB | 24 to 25 blocks | 11.4 h |

- Land is 133 GiB of files on any choice; the written sea is the larger part, 160 to 288 GiB.
- The squeeze study counted 71,900 written sea regions at y -52; this count (73,525) uses each 64 m pixel's height
  for the whole pixel. The study's other curves write fewer: softlog about 55,200 sea regions (about 350 GiB in all
  with land), tanh about 34,500 (about 270 GiB), at the cost of the deep-sea relief they flatten.
- After the server lights everything, data grows by about 10 to 60% on land and coast and doubles at sea (measured on the six
  regions): about **130 GiB of data** in about **420 GiB of files**.
- Writing only the sea chunks that need it, rather than whole sea regions, would save only about 5% (271 against
  285 GiB of sea files): with the relief curve almost every sea floor above 1,000 m differs from the generator.
- Raising the generator floor saves less than it looks, and flattens the generated sea everywhere beyond the
  written zone.
- Render time scales with cores. Nick's Ryzen 5 7500X3D has 6 cores and 12 threads; at this machine's speed per
  core that would be about 9.5 h. The two CPUs were not compared, so treat it as a guess.

### The real lever: compress the padding away (inferred)

- Zipping a whole region file shrinks it to about its data size (summit 4.01 to 2.82 MiB; ring 4.01 to 0.11 MiB),
  because the padding is zeros. Windows' own folder compression (NTFS) should do much the same on the PC. Its
  ratio was not measured; the PC checklist asks Nick to try it on the test world.
- The Linear format would remove the padding too, but no 26.x server for it was found (above).
- For copying the world between PC and server, zip it: the copy is then about the data, not the files.
- Fits on Nick's disks? The 1 TB NVMe holds 420 GiB of files with room to spare; the portable SSD holds a zipped
  copy. Bloom.host's plan limit is not known here.

## Distant Horizons (not estimated)

- No reliable public figure for Distant Horizons' database size per chunk was found, and it cannot be run here.
  DH 2.4.0's changelog says new databases are about 40% smaller than before, which shows the size moves between
  versions ([DH 2.4.0](https://modrinth.com/mod/distanthorizons/version/2.4.0-b-1.20.4)).
- The PC checklist records the database size after flying the strip, which will give a per-region figure to scale.

## Could not check in the cloud

- Frame rate at y 2031 with Distant Horizons and shaders (PC checklist).
- Whether the join is invisible to the eye, and how the test world looks (PC checklist).
- WorldPainter scripting and the archive's writer as writer candidates.
- The peninsula copy (M1 item in the brief): needs the live world.

## Reproduce

```bash
pip install numpy pyyaml scipy matplotlib scikit-image pillow pytest lz4 xxhash
python3 -m sim.planet full                                   # out/planet/L0_64.npz, about 25 minutes
python3 -m render.testworld out/m1/region --workers 4        # the strip and a flat ring, about 5 minutes
# the hand-over ring onto the relief generator: sample its floor under the ring, then write with --handover
RING=$(python3 -c "from render import testworld as tw; print(' '.join(f'{a},{b}' for a,b in tw.strip_regions()[1]))")
python3 -m studies.m1.relief_floor out/m1/scratch out/m1/scratch.json $RING
python3 -m render.testworld out/m1/region_ho --handover out/m1/scratch/world/dimensions/minecraft/overworld/region
python3 -m studies.m1.handover_check out/m1/region_ho out/m1/scratch/world/dimensions/minecraft/overworld/region \
  out/m1/server_ho out/m1/handover.json
JAVA=/path/to/java25 PAPER_JAR=/path/to/paper-26.3-277.jar \
  python3 -m studies.m1.verify PAPER_WORLD out/m1/region out/m1/server out/m1/verify.json
python3 -m studies.m1.generators out/m1/gens out/m1/generators.json
python3 -m studies.m1.storage out/m1/region/write_stats.json out/m1/storage.json
python3 -m studies.m1.storage budget out/m1/budget.json      # the 150 and 200 GB table
python3 -m studies.m1.heavy_chunks out/m1/heavy 6000         # chunk sizes with a dense forest
python3 -m render.cleanup SERVER/world/dimensions/minecraft/overworld out/m1/region_ho/manifest.json --dry-run
```

`PAPER_WORLD` is a world Paper made once with `vandir_height` and `vandir_sea_preset` in its `datapacks` folder.
`pip install -e .` fails on this repository's flat layout (several top-level packages); install the libraries
directly as above.
