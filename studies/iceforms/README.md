# North's ice forms at 8 m, and today's snow and ice (M3 iteration 6)

**Everything here is a PROPOSAL until Nick confirms it.** Nick's ruling (19 December 2026): on North keep the 64 m
ice-carved ground and add ice forms on top. North is this world's western Norway and Fiordland kind of country: gneiss,
fjords on the west, a high plateau. The ice covered 761 km2 of it at the glacial maximum (64 m ice record).

## Run it

```bash
VANDIR_CHECKPOINT=1 python3 -m sim.planet full            # the whole map at 64 m (once; about 20 minutes)
python3 -m sim.iceforms north_fjords                      # a tile named under tiles: in config/iceforms.yaml -> out/iceforms/L1_<name>.npz
python3 -m sim.iceforms -75,-59,-74,-58 mybox              # any box, x0,x1,y0,y1 world km
python3 -m sim.snow out/iceforms/L1_north_fjords.npz       # today's snow and ice -> ..._snow.npz/.json
python3 -m sim.snow out/iceforms/L1_north_fjords.npz --cool 3    # what-if: the air 3 C colder (not the map's climate)
python3 -m studies.iceforms.real                           # fetch the 12 real yardsticks (terrarium tiles, about 15 MB each)
python3 -m studies.iceforms.measure real                   # measure them -> out/iceforms/real_numbers.json
python3 -m studies.iceforms.measure tile out/iceforms/L1_north_fjords.npz      # the same measures on the 64 m start and the 8 m result
python3 -m studies.iceforms.pictures sheet L1.npz OUT.jpg [cx,cy,km ...]       # 64 m beside 8 m, forms map, close-ups
python3 -m studies.iceforms.pictures oblique L1.npz OUT.jpg x0,x1,y0,y1 [bearing]
python3 -m studies.iceforms.pictures snow L1.npz OUT.jpg
python3 -m studies.iceforms.pictures real OUT.jpg L1.npz:cx,cy aurland hardangervidda ...   # ours beside real places, same scale and light
python3 -m studies.iceforms.bare_calib                     # the soil stage's wall model calibrated on the real places
```

Inside a region run, one marked hook in `sim/region.py` calls `sim.iceforms.on_region` when `region.iceforms.enabled` is
true in `config/planet.yaml` (off: North is run on the 64 m ground itself, as ruled).

## What each form is, and where it is laid

| Form | Where (64 m ice record) | How | Real cause |
|---|---|---|---|
| U troughs | valleys under 250 m or more of ice | each cell's height as a share of its trough's depth, remapped by an S-curve: floors widen, walls steepen, floor and shoulder stay | the swath of a valley glacier erodes its whole width (Harbor 1992) |
| Flat floors | small ice-cut valleys still V at the bottom | sediment fill to the channel with a sharp toe | post-glacial lake and river fill |
| Fjord sills | the mouth of each ice-cut inlet | a sill crest at 20 % of the basin's depth, basin behind deepened by a quarter | ice near flotation barely erodes, so fjords shallow at the mouth |
| Cirques | valley heads near the ice-age snowline (70 % of full cooling), on 10 to 32 degree ground with 220 m of rise behind and 60 m of fall in front, one per 900 m, weighted to face north-east | carved bowls: a floor dipping behind its rock lip, a concave headwall to 62 degrees; aretes are left where bowls meet | small glaciers at the snowline quarry their heads (Evans 2006) |
| Knock-and-lochan | gentle hard rock under 120 m or more of ice | knobs 300 x 450 m stretched down-ice, sheared so lee faces are steep (roches moutonnees), trenches along two fixed joint sets | areal scour quarrying along joints (Sugden 1978) |
| Moraines | the ice limit where it crosses a valley, round ice bodies of 3 km2 or more | ridges 8 to 28 m high, 260 m wide, hummocky, breached by rivers | debris dumped where tongues ended |
| Outwash and kettles | valley floors within 3 km beyond the limit | kettle pits 15 to 70 m across, 2 to 9 m deep | buried ice blocks melting out |
| Lakes | every closed hollow 1.5 m deep and 2,000 m2 large | filled to the spill height; smaller hollows filled (peat and silt) | |
| Hanging valleys | (off) | the 64 m ground already has real step counts and heights; the rule cut trenches | |

## The real yardsticks

Fetched by `studies/iceforms/real.py` from the free Mapzen/Tilezen terrarium tiles (16 x 16 km at 8 m). Native detail
as measured: Norway 33 to 62 m (Kartverket 10 m model, CC BY 4.0), Fiordland and Assynt 16 m (LINZ CC BY 4.0; Ordnance
Survey / EU-DEM), the Lake District 33 m. Fjord depths and sills from published soundings (`places.FJORDS`), cirque
statistics from the literature (`places.CIRQUES`): the tiles' sea floor is too coarse.

## Numbers: the fjord tile (x -80 to -64, y -70 to -54)

Medians, the same code on ours and on the real places (`measure.py`).

| | 64 m start | 8 m with forms | Real: Norway (Aurland, Naeroy, Eidfjord, Jostedal, Folgefonna) | Real: Fiordland (Milford, Doubtful) |
|---|---|---|---|---|
| Trough wall angle, 10 to 90 % of height | 25.8 | 30.9 | 28.8 to 34.0 | 37.0 to 47.0 |
| Steepest 48 m of wall | 49.0 | 50.2 | 55.6 to 61.1 | 58.0 to 67.3 |
| Cross-section shape b (1 V, 2 U) | 1.27 | 1.59 | 1.30 to 1.58 | 1.54 to 2.07 |
| Depth / width | 0.16 | 0.16 | 0.18 to 0.22 | 0.25 to 0.30 |
| Floor width, m | 344 | 492 | 320 to 576 | 272 to 648 |
| Hanging steps per 100 km2 | 25.4 | 24.2 | 14.4 to 23.8 | 12.9 to 25.8 |
| Hanging step, median drop m | 271 | 319 | 232 to 346 | 367 to 547 |
| Plateau lake share | 0.6 % | 2.3 % | 2.4 % to 10.8 % (Hardangervidda) | |
| Plateau lakes per km2 | 0.2 | 1.5 | 2.2 to 3.8 | |
| Plateau knob relief, m rms | 8.9 | 9.5 | 4.9 to 15.2 (Hardangervidda 8.7) | |
| Bare rock (8 m over 42 degrees) | 11.5 % | 15.0 % | 6.1 to 15.4 % (fjord tiles 12.3 to 15.4) | 29.7 to 42.6 % |
| Median slope, degrees | 21.6 | 20.2 | 8.6 to 23.3 | 34.8 to 38.4 |

Fjords on the tile: three inlets, 153 to 271 m deep, sills set at 31 to 54 m (published: Sognefjord 165 of 1,308 m,
Hardangerfjord 150 of 860, Milford 65 of 290, Doubtful 101 of 421, Lysefjord 13 of 460).

### What did not work (kept for the record)

- Rock steps on trough walls: contour-wise benches drew stripes; patchy wandering steps moved the steepest 48 m only
  from 49 to 52 degrees. Two tries; parked. The 64 m ground has no cliff bands, and real walls also carry gullies every
  few hundred metres, which ours lack.
- Hanging valleys by rule: a lip and a step gathered along each tributary cut trenches and dammed lakes; the 64 m
  ground already has the right number and height of steps (above). Off.
- Cirques by rule: first round pits on plateaus (sites were not valley heads), then horseshoe bowls that read as
  stamped at 5 km (flat disc floors, radial gullies, circular outlines). Kept as `cirques.method: rule`.

## Cirques: rule against real ground (the brief's second candidate)

`sim/cirquestamp.py` (a worker's branch, merged): 23 real cirque hollows are cut once from four SOURCES, never used as
yardsticks: Moskenesoya in Lofoten (14), Jostedalsbreen's ice-free valleys (4), Milford Sound (3) and the Lyngen Alps (2).
Each is the real hollow's depth below a smooth "membrane" spanning its own catchment (Laplace's equation with the ground
at the divide as its edge), so the carve is zero at the divide and leaves no outline. At each site a window is chosen by
world position among the 12 nearest in headwall height and catchment size, turned to the site's down-slope, mirrored by
a position-keyed coin, stretched 0.85 to 1.3 along and 15 % across, and scaled 0.7 to 1.4 in height to the ground behind.

| Median (10th to 90th), m | n | Length | Width | Headwall | L/H | Floor or lip |
|---|---|---|---|---|---|---|
| Real sources (the library) | 23 | 865 (619 to 1,494) | 781 | 480 (354 to 774) | 1.9 (1.3 to 2.4) | 314 |
| Yardstick: Lake District | 4 | 831 | 700 | 361 | 2.3 | 451 |
| Yardstick: Aurland | 13 | 982 | 832 | 573 | 1.8 | 561 |
| Yardstick: Eidfjord | 9 | 1,292 | 802 | 674 | 1.9 | 610 |
| Yardstick: Doubtful Sound | 15 | 1,129 | 1,013 | 561 | 2.0 | 633 |
| Ours, stamp | 12 | 982 (575 to 1,636) | 868 | 563 (192 to 800) | 2.1 (1.4 to 6.0) | 366 |
| Ours, rule | 19 | 1,079 (616 to 1,760) | 1,066 | 311 (156 to 907) | 3.1 (1.5 to 4.6) | 374 |

Published: lengths 400 to 1,800 m, L/H 1.5 to 3.6, floors 400 to 1,400 m. **Chosen (PROPOSAL): the stamp**
(`cirques.method: stamp`). By eye it is the only one that reads as real ground beside the yardsticks
(`pictures/cirques_vs_real.jpg`); by number its headwalls and L/H sit with the real ones, the rule's walls are about 60 %
too low. Remaining: on the smooth 64 m flanks some read as scoops with no arete above them; the two smallest windows make
pits; the library leans on Lofoten; the real data is 40 to 60 m native in Norway, so its fine texture is soft. Floors sit
low (366 m) because North's valley heads near the ice-age snowline lie low on this map. The library is cut from
`out/iceforms/real/` on first use (about 25 s) and is not in git.
- Two traps found and fixed: rotating world coordinates by a position-varying angle makes enormous frequencies (a
  combed texture); normalising noise by a tile's own spread makes tiles disagree.

## Bare rock and barren land (the two known flaws)

`bare_calib.py` takes each real place to 64 m and compares the soil stage's sub-pixel wall model with the true share of
its 8 m ground over 42 degrees. The old setting (slopes inside a 64 m cell centred on 1.15 x its slope, walls above 42
degrees on hard rock) over-predicts by 5.6 points on average (Aurland 23.6 % against 14.8 %); 48 degrees errs by 1.5
points, 1.0 high. `config/soil.yaml` now has `crit_deg: [48, 54]`.

Land capability: soil thinner than 0.15 m was mapped straight to "barren", although thin soil between outcrops carries
heath (Norway's fjell is summer grazing). Now it is rough grazing, and barren comes from the rock share (over 0.6), or
from thin soil only where the year's mean is below -2 C (`thin_barren_below_c`). North: barren 329 -> 81 km2, rough
grazing 173 -> 405 km2.

North's bare rock at 64 m: 16.7 % rock + 4.8 % scree before, 15.3 % + 4.8 % after. On North the 64 m model's bare rock
now comes mostly from thin soil (42 % of it) and ice scour (34 %), not walls (23 %); on the fjord tile it gives 31.6 %
where the 8 m pass, which resolves walls, gives 15.0 %. Proposal: North's bare rock from the 8 m pass.

## Today's snow and ice (module J)

`sim/snow.py`, settings under `snow:` in `config/iceforms.yaml`. The regional snowline from Ohmura, Kasser and Funk (1992),
P = 645 + 296 T + 9 T^2 at the ELA; snow moved by the north-west wind (Winstral's shelter index) and by avalanches off
slopes over 38 degrees; melt cut on shaded ground (2.2 C less for a cell with no direct sun); a glacier wherever a
positive-balance area of 0.1 km2 or more stands, with a tongue down its valley until the ablation area is two-thirds of
the accumulation area (AAR 0.6, Meier and Post 1962).

| Fjord tile | The map's climate | What-if 3 C colder |
|---|---|---|
| Snowline over ground above 1,000 m, 10th / median / 90th, m | 1,875 / 2,406 / 2,651 | about 3 C x 167 m lower |
| Snowline over the whole tile, m | 1,302 / 1,979 / 2,684 | 802 / 1,479 / 2,184 |
| Glaciers | 0.9 km2, one, on the 1,643 m summit's shaded side | 3.3 km2, six cirque glaciers |
| Perennial snow patches | 0.21 km2 | 1.1 km2 |
| Snow lying into August | 0.25 km2 | 6.6 km2 |

The snowline rises from about 1,200 m on the wet west to 2,100 m inland, as Norway's does from Alfotbreen (ELA about
1,200 m) to Jotunheimen (over 2,000 m), here over about 10 km instead of 100.

**For Nick (a 64 m climate question, so a proposal only).** On the map this tile lies at 54 to 57.6 N. Its coast averages
9.9 C a year and its ground at 1,200 to 1,400 m averages +2.4 C. Real places are colder: Fort William's coast 8.8 C and
Ben Nevis (1,345 m) -0.3 C; Finse (1,222 m) -2.1 C. With the map as it is, North reads like western Scotland: one small
glacier and late snow patches, no plateau icefield. A plateau cap like Alfotbreen's or Folgefonna's needs North's uplands
3 to 4 C colder (for example the cooler interior real fjell has: inland Norway is 2 to 3 C colder than the coastal lapse
rate suggests).

## Cost

Measured on this machine (4 cores, shared). A 16 km tile is computed as 23 km with its 3.5 km halo (8.3 million cells).

| Step | Time | Peak memory |
|---|---|---|
| Cut the 64 m ground and the rock at 8 m | 60 to 70 s | 2.8 GB |
| All forms | 50 to 70 s | 4.7 GB |
| Snow | 10 s | 1.0 GB |
| Whole tile | about 2 to 2.5 min | 4.7 GB |

Seams: two 6 km tiles overlapping by 3 km agree on 100 % of land cells within 1 m (largest 0.7 m); every form keyed on
world position, drainage areas for troughs taken from the whole map's flow.

## Pictures

In `pictures/` (full size in `out/iceforms/pics/`): `fjords_64m_vs_8m.jpg` (64 m, 8 m, the forms map, two 5 km
close-ups), `fjords_oblique.jpg` (3/4 view at true height), `fjords_snow.jpg` (today's snow and ice beside a 3 C cooler
what-if, with snowline contours).
