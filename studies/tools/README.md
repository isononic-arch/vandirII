# Tool comparison: regional erosion and water routing (L1, 8 m)

The brief's side-by-side test for the first job in its tools table, run on 18 December 2026. Judged in the brief's order: realism, then speed, then upkeep.
The recommendation at the end is a **PROPOSAL**; the lead and Nick decide, and the ruling goes into `DECISIONS.md`.

## The test tile

- 16 x 16 km of West: x -85 to -69 km, y -25 to -9 km (world km, x east, y south). From the range at 1,612 m (West's summit) down to the south-west coast, about 25 km south-east of New Vanton's harbour.
- Cut from the whole-map run at 64 m (`out/planet/L0_64.npz`) and upsampled to 8 m (2,000 x 2,000 cells, cubic) and to 16 m (1,000 x 1,000).
- The same fields for every candidate: uplift, rock erodibility and slope limit rebuilt exactly as `sim/planet.py` does (`World(...).erodibility(units)`), runoff from the run file times the provinces' runoff share.
- The same job for every candidate: stream-power incision `E = K A^0.45 S` (A = runoff-weighted drainage area, in units of the 1.5 m/yr that K is quoted for), soil creep 0.02 m2/yr, uplift, 30,000 years in steps of 500 years. Sea floor and tile edge held fixed, sea at 0 m.
- Yardsticks: three real wet coastal ranges at 8 m, same size, same colours and light (`real.py`): the Paparoa Range behind Punakaiki (New Zealand's West Coast), the Oregon Coast Range at Cape Perpetua, and Big Sur's Santa Lucia Range. (Big Sur's sea comes out as a block in the corner, an artefact of the source's sea fill; its land is sound.)

## The candidates

| Name in the table | What ran |
|---|---|
| Our kernel, extras off | `sim/lem.c` with deposition, bank erosion, slope limit, river boost and waves off: the same job as the libraries |
| Our kernel, as the project runs it | `sim/lem.c` with the project's settings: slope limit, sediment and lakes, bank erosion and floodplains, the river boost (waves off, the coast is fixed) |
| Landlab: Fastscape eroder | Landlab 2.12: `PriorityFloodFlowRouter` (D8, depressions filled for routing) + `FastscapeEroder` + `LinearDiffuser` |
| Landlab: SPACE | Landlab 2.12: the same router + `SpaceLargeScaleEroder` (rivers carry and drop sediment; settling speed set to match our kernel) |
| fastscapelib | fastscapelib 0.3.0 (C++ with Python bindings, installed from PyPI on Python 3.13 without trouble): `SingleFlowRouter` (D8) + `MSTSinkResolver` + `SPLEroder` + `DiffusionADIEroder` |

The older `fastscape` xarray-simlab package was not needed: fastscapelib itself installed.

## What each covers out of the box

| Process the project needs | Our kernel | Landlab | fastscapelib 0.3 |
|---|---|---|---|
| Lakes that fill and drain | Yes: lakes found every step, outlets cut down, lakes filled with sediment from the inlet | Routing through lakes yes (priority flood, `LakeMapperBarnes`); filling only with SPACE; the Fastscape eroder leaves pits unfilled | Routing through lakes yes (MST or priority-flood resolver); no filling (no sediment) |
| Sediment carried and dropped | Yes | Yes (SPACE, ErosionDeposition) | No (only by writing a custom kernel; the older Fortran Fastscape has it) |
| Bank erosion and floodplains | Yes (Langston and Tucker 2018, floodplain spreading) | `LateralEroder` (the same paper), not tried here; no floodplain spreading | No |
| Wave-cut coasts and beaches | Yes (cliff retreat, Dean shoreface, beach shielding) | No cliff or beach component (only shelf diffusion) | No |
| Life-size river boost | Yes, with separate natural and boosted flow for cutting and dropping sand | Only by glue code (a hand-made discharge field) | Only by glue code |
| Slope limit (rock falls) | Yes, on the true facet slope | Yes (`ThresholdEroder`, `BedrockLandslider`), not tried here | No |
| Routing free of the grid's 8 directions | Yes (random facet routing, tested in `tests/test_lem.py`) | D8 for the Fastscape and SPACE eroders; D-infinity and multi-flow exist for some other components | D8; a multi-flow router exists |

## Numbers

Measured on this machine (4 cores shared with other jobs; every run single-threaded, at most two runs at once).

| Candidate | 8 m tile, 30,000 yr | Peak memory at 8 m | 16 m tile | Peak memory at 16 m |
|---|---|---|---|---|
| Our kernel, extras off | 100 s | 0.77 GB | 21 s | 0.25 GB |
| Our kernel, as the project runs it | 112 s | 0.76 GB | 23 s | 0.26 GB |
| Landlab: Fastscape eroder | 1,822 s (30 min) | 4.2 GB | 415 s | 1.2 GB |
| Landlab: SPACE | not run at 8 m (inferred about 33 min) | | 450 s | 1.3 GB |
| fastscapelib | 108 s | 1.7 GB | 26 s | 0.47 GB |

Whole of West at 8 m (about 8,000 x 8,000 cells, 16 times the tile), 30,000 years. These are **inferred** by scaling the measured tile linearly:

| Candidate | Time | Peak memory | Fits this 15 GB machine? |
|---|---|---|---|
| Our kernel | about 30 min | about 12 GB | Barely; trim to 32-bit or run in overlapping strips |
| fastscapelib | about 30 min | about 27 GB | No, without strips |
| Landlab | about 8 to 9 hours | about 65 GB | No |

Realism at 8 m after 30,000 years (`studies/planet/metrics.py`, cell size set to 8 m; full set in `out/tools/numbers_8.csv`):

| | Median slope, deg | 90th pct slope | Share over 35 deg | Concavity | Hack exponent | Spectral slope | Grid bias |
|---|---|---|---|---|---|---|---|
| Start (64 m upsampled) | 12.7 | 32.7 | 8% | 0.26 | 0.48 | 3.89 | 0.95 |
| Our kernel, extras off | 12.1 | 31.6 | 8% | 0.73 | 0.49 | 4.00 | 0.97 |
| Our kernel, project | 12.1 | 31.4 | 8% | 0.66 | 0.48 | 3.99 | 0.99 |
| Landlab: Fastscape | 12.1 | 31.7 | 8% | 0.70 | 0.48 | 4.00 | **1.10** |
| fastscapelib | 12.1 | 31.7 | 8% | 0.69 | 0.48 | 4.00 | **1.10** |
| Real: Paparoa, NZ | 20.7 | 38.6 | 16% | 0.52 | 0.51 | 3.35 | 1.00 |
| Real: Oregon Coast Range | 23.2 | 35.9 | 12% | 0.25 | 0.58 | 3.25 | 1.08 |
| Real: Big Sur | 27.2 | 39.8 | 23% | 0.34 | 0.49 | 3.42 | 1.03 |

Grid bias: how much more often slopes face one of the grid's 8 directions (within 3 degrees) than chance. 1.0 is none.
Over 150,000 years at 16 m (`numbers_16_long.csv`) the D8 libraries reach **1.33**; our kernel stays at 1.02 to 1.03.

## What the pictures show

- `sheet_8.jpg`, `sheet_16.jpg`, `sheet_16_long.jpg`: whole tile, a 4 km close-up and the change from the start, one row per candidate, equal colours and light. `real_8.jpg`: the three real ranges drawn the same way.
- `network_8.jpg`, `network_16_long.jpg`: each candidate's own drainage on the close-up. Landlab and fastscapelib draw fans of dead-straight parallel rills along the grid's 8 directions on every even slope; ours branches like real hillside drainage.
- `facets_8.jpg`: a 2 km window. Our kernel in project mode planes steep faces into flat triangular facets (see the weaknesses below).
- In 30,000 years the three tools give almost the same big picture. They differ in the fine drainage pattern and in what extra processes they can run.

## Findings that hold for every tool (for the L1 design, not the tool choice)

- **30,000 years barely changes the upsampled surface.** Median slope stays at 12 degrees against 21 to 27 in the real ranges. The spectral slope stays near 4.0 against 3.3 to 3.4 real, so the ground is too smooth at short wavelengths. The faint diagonal ripple left by upsampling survives. L1 needs a real source of fine relief: longer runs, settings re-tuned for 8 m, or real-data stamps (the brief's third comparison).
- **Uplift outruns erosion at fine cells.** Land rises on average 8 m in 30,000 years and 34 m in 150,000 years, and the summit rises 13 to 87 m. At 64 m every cell carried a stream. At 8 m a hillside cell drains a few hundred square metres, so stream power hardly touches ridges. L1 should refine without uplift, or rely on hillslope processes (slope limits, landslides) to lower ridges.
- **River profiles grow too concave** under every tool (0.63 to 0.79 against 0.25 to 0.55 real), a further sign that the 64 m erodibility and exponent need re-tuning at 8 m.

## Weaknesses of our own kernel, found here

- The slope limits are tuned at 64 m (as low as 0.23, or 13 degrees, on soft rock). At 8 m they plane steep faces into flat triangular facets (`facets_8.jpg`). Real faces at 8 m stand steeper than at 64 m. They need new values for L1.
- It uses about 150 bytes per cell. West at 8 m needs about 12 GB, close to this machine's limit. Trimming the double-precision arrays or running in strips would fix it.
- It runs on one core.
- All upkeep falls on the project: about 270 lines of C and 80 of Python, compiled with gcc on first use. Its tests are in `tests/test_lem.py`.

## Upkeep

| | Our kernel | Landlab | fastscapelib |
|---|---|---|---|
| Dependency weight | None beyond numpy and gcc | About 20 extra packages (xarray, pandas, statsmodels, netCDF4, richdem, black and others); the package alone is 290 MB | One wheel of 0.3 MB, numpy only |
| Glue code for this job | None (it is the project's code) | About 40 lines | About 25 lines |
| Risk | Bugs are ours to find | Mature and well documented; its routing is a slow pure-Python loop | Young 0.x API that has changed between releases; per-node boundary status goes through a Python dictionary |

## Proposed winner (PROPOSAL)

**Keep our own kernel (`sim/lem.c`) for the regional pass.**

- **Realism**, the first criterion. It is the only candidate whose drainage is not tied to the grid: grid bias 0.97 to 1.03, against 1.10 rising to 1.33 for the two D8 libraries, and 1.00 to 1.08 in the real ranges. It is also the only one with every process the project relies on: lakes that fill, floodplains, wave-cut coasts and beaches, and the river ladder. Matching that in either library means writing the same code again as glue.
- **Speed.** It ties with fastscapelib, about 100 s for the 8 m tile, and is 17 times faster than Landlab. It needs the least memory: 0.77 GB against 1.7 GB and 4.2 GB.
- **Upkeep** is its weak point. That is acceptable because the code is small and tested.
- Before L1 it needs the slope limits re-tuned for 8 m and a memory trim or strip running for West.
- **Keep fastscapelib as a cross-check.** It installs in seconds and solves the same stream-power equation with an independent implicit solver. On the matched 8 m job it agrees with our kernel to 0.1 m at the median and 2 m at the 99th percentile (Landlab the same). A cheap regression test could compare the two.
- **Do not use Landlab for L1.** At West's size it is too slow and too large. It remains a good reference for single processes (`LateralEroder`, `BedrockLandslider`) when we check our own versions.

## Reproduce

```bash
pip install landlab fastscapelib                     # only for this study; not project dependencies
export VANDIR_L0=/path/to/out/planet/L0_64.npz       # if the run file is not in this checkout's out/planet/
python3 -m studies.tools.compare all --dx 8          # about 35 min, Landlab is 30 of them; --dx 16 about 16 min
python3 -m studies.tools.compare all --dx 16
VANDIR_TOOLS_T=150000 VANDIR_TOOLS_DT=1000 VANDIR_TOOLS_TAG=_long \
  python3 -m studies.tools.compare all lem_matched lem_project fastscapelib landlab_fastscape --dx 16
python3 -m studies.tools.real                        # the three real ranges, about 1 min of downloads
python3 -m studies.tools.compare report --dx 8       # and --dx 16, and with the _long settings
```

All outputs go to `out/tools/`, which is not in git.
