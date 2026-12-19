# The islands at 8 m (iteration 8): PROPOSAL

Side session on branch `claude/m3-islands`, 19 December 2026. Everything here is a proposal; every picture says so.
Lands: the Kostati chain and its atoll trail, the outer ring, the middle island, New Vincentia. The 64 m whole map is
not touched (fingerprint SAME before any work).

## Run it

```bash
VANDIR_CHECKPOINT=1 python3 -m sim.planet full                      # once
VANDIR_SET="region.ice_context_km=3" python3 -m sim.region west 59,73,106,124 trail_high
python3 -m sim.reef8 out/region/L1_trail_high.npz                    # -> L1_trail_high_reef8.npz (+ .json), about 1.5 min
python3 -m studies.islands.real                                      # real yardsticks -> out/islands/real/
python3 -m studies.islands.report out/region/L1_trail_high_reef8.npz high:59,70,112,124:high peak:64,73,105,113.2:high
python3 -m studies.islands.pictures map OUT.jpg TITLE FILE[:label] ... [--box x0,x1,y0,y1] [--span km]
python3 -m studies.islands.pictures section OUT.jpg FILE x0,y0,x1,y1 [FILE ...]
```

`region.ice_context_km=3`: the south edge of the map frame is y 133 km, and the ice step's context box (12 km beyond
the 4 km margin) runs off it for tiles south of y 117 (an assertion in `sim/region.py` `ice_stage`). No ice reached the
tropics, so 3 km of context changes nothing there. Reported to the lead; no code changed in `sim/region.py`.

## The reef step (`sim/reef8.py`, settings `reef8:` in `config/islands.yaml`)

It runs on a finished 8 m tile, so it never touches the erosion kernel or the 64 m map. The regional pass grows coral
with the 64 m rule (`sim/reef.py`: flat banks at -1.6 m). That fixes where the reef platforms are; this step builds
their inside the way real reefs are built:

| Part | Rule | Real reference |
|---|---|---|
| Platform | the regional pass's reef plus shallow sea joined to it; the ring closed at 600 m so lagoons with gaps count; holes filled; the outline moved in and out by up to about 90 m at 50 m to 1.2 km (fbm) | |
| Reef flat | at -1 m (one block of water; the south's tide is 0.8 m), 160 m wide to leeward to 420 m to windward, wandering by 35 %; crest at -0.5 m; rubble thrown up on the windward flat | Moorea 280 m, Raiatea 490, Bora Bora 510, Palau 240 (OSM, measured) |
| Front | spurs and grooves 40 m apart and 2.5 m deep down to a terrace at -14 m (40 to 160 m wide, only where the flank is shallow), then 42 degrees down until it meets the flank; talus thins out over 500 m | fore-reef 30 to 45 degrees; 10 to 20 m terrace off Moorea and Tahiti |
| Lagoon | depth by the island's age class (young 9 m, barrier 30 m, atoll 38 m), full only where the lagoon is 900 m wide, with sand waves; a sand apron of 160 m behind the flat; a fringing flat of 40 to 140 m along the island's shore, broken at stream mouths; small hollows inside a wide flat are moats 2 to 3 m deep | Moorea 1 to 3 m back-reef, 20 to 35 m in the bays; Bora Bora and Raiatea 20 to 50 m; Tuamotu 20 to 60 m |
| Patch reefs | 5 % of the lagoon floor, in fields thickest behind the flat, tops 1 to 4 m down | Tuamotu karena; Bora Bora's coral heads |
| Passes | one opposite every stream of 0.15 m3/s or more (the bigger stream keeps it within 1.8 km), a straight channel to the nearest open sea, 90 to 260 m wide and 10 to 28 m deep; one in the lee of any reef left more than 6 km without one | Moorea's Avaroa and Tareu face Cook's and Opunohu bays; 12 passes, 3 to 6 km apart |
| Motu | islets 1 to 3.5 m high along the middle of the windward flat of barrier reefs and atolls, drawn out along the reef (about 900 m) and parted by shallow channels; storm ridge to windward | Bora Bora's eastern motu; Tuamotu rims |
| Shores | coral sand in the lee, boulders and rubble to windward where no reef shelters the shore, mangrove on sheltered flat mud near streams | |
| Labels | `shore8` codes (in the .json), `reef_platform`; units: coral as `reef`, lagoon sand as `sea_floor` | |

Island age classes come from `class_points` in the config (the trail's high island young, the barrier-reef peak and its
twin barrier).

### A flaw of the regional pass on reef platforms, corrected here

The 64 m map holds the reef flat round the trail's high island at -1 to -2 m. The 8 m pass leaves hills of 14 to 37 m
standing on it: it erodes the ground from before the coral grew, then pins only the long wavelengths to the finished 64 m
ground, and the coral rule only raises ground. The reef step returns land the 64 m map holds as reef-flat sea (more than
100 m from its shore) to the lagoon: 4.9 km2 on the first tile.

## Real yardsticks (`studies/islands/places.py`, `real.py`)

Heights: Mapzen terrarium tiles at zoom 15 resampled to 8 m (Hawaii from USGS 3DEP 1/3 arc-second, about 10 m; French
Polynesia, Mauritius and Palau about 15 to 45 m measured from the spectrum, `native~` in the logs). Reef outlines:
OpenStreetMap `natural=reef` (ODbL), mapped from imagery. Lagoon depths: not in either source; published figures in
`LITERATURE` (from memory, to be checked against charts).

Numbers: `trail_high_numbers.csv` (made by `report.py`).

## First tile: the trail's high island and the barrier-reef peak (19 December)

Box x 59 to 73, y 106 to 124 km (stops 8 and 9 of the atoll trail: the Moorea and Bora Bora kinds). Island settings
(`region8:`): erosion speed-up x4 and creep 0.01 m2/yr instead of West's x10 and 0.005.

| | median slope | p90 slope | valley depth (p90) m | valley spacing m | gully spacing m | ridge side angle | reef flat m | lagoon width m | pass spacing km | lagoon depth median / deepest m |
|---|---|---|---|---|---|---|---|---|---|---|
| ours, high island, West's settings | 34.3 | 50.7 | 430 (560) | 3,577 | 749 | 45.6 | | | | |
| **ours, high island, islands' settings** | **23.7** | **45.4** | **397 (534)** | **3,277** | **699** | **36.4** | **137** | **261** | **3.9** | **6 / 31** |
| **ours, barrier-reef peak** | 10.9 | 24.3 | 201 (222) | | 478 | 9.6 | **152** | **349** | 8.2 | **27 / 36** |
| 64 m map, high island (interpolated) | 19.1 | 36.7 | 407 (512) | | 637 | 20.4 | | | | |
| Moorea | 20.2 | 40.0 | 261 (431) | 3,848 | 564 | 31.5 | 283 | 405 | 4.5 | 1-3 back-reef, 20-35 bays |
| Tahiti (Papenoo side) | 24.6 | 48.4 | 292 (526) | 1,211 | 371 | 21.8 | 208 | 392 | 3.2 | |
| Raiatea and Tahaa | 14.7 | 31.8 | 202 (332) | 2,375 | 645 | 20.3 | 508 | 817 | 4.9 | 20-40 |
| Bora Bora | | 21.8 | 260 (416) | | 814 | 27.0 | 336 | 534 | one pass | 15-50 |
| Kauai, Na Pali | 27.0 | 50.0 | 194 (511) | 812 | 347 | 22.7 | | | | |
| Oahu, windward Koolau | 19.5 | 44.2 | 206 (348) | 1,397 | 375 | 38.4 | 145 | 680 | 1.3 | |
| Mauritius, south-west | 7.4 | 24.2 | 75 (221) | 1,092 | 396 | 6.3 | 112 | 1,216 | 2.1 | |
| Palau, Koror and Rock Islands | 25.1 | 46.1 | 121 (156) | | 1,254 | 30.5 | 244 | 876 | 6.2 | |

Inside the real range: slope, p90 slope, ridge angle (with the islands' settings), valley spacing, reef flat (at the low
end), lagoon width, pass spacing on the high island, lagoon depths. Outside: valley depth for the island's height (397 m
in a 680 m island; the 64 m shape already has 407), gully spacing 699 m against 347 to 645 (fine valleys too far apart).

Cost: regional pass 27 min (relief 8 min, sea cycle 10 min; the machine shared with the tide solve), 4.3 GB peak;
reef step 115 s, 5.9 GB peak; tile file 135 MB.

Pictures (`pictures/`): `trail_64_vs_8.jpg`, `trail_oblique.jpg`, `trail_vs_real.jpg` (one scale, 20 km),
`trail_section.jpg`, `trail_settings.jpg` (West's settings beside the islands').

## Second tile: the atoll trail's atolls (19 December)

Box x 69 to 83, y 76 to 100 km: the two-lobed big atoll (stop 5, the Rangiroa kind) and the atoll south of it (stop 6).
The 64 m map leaves the lee rims of its atolls under water, so the rings read as open C shapes; real atolls are closed
reef rings with passes. The reef step closes each atoll's ring at 2 km where the 64 m sea is shallower than 150 m (the
8 m pass digs these lagoons to 300 m and more at the ice-age low stand, so the 8 m depth cannot tell a lagoon from the
channel between two atolls; the 64 m depth can: lagoons 30 to 60 m there, channels 300 to 600 m).

| | reef flat m | lagoon depth median / deepest m | passes |
|---|---|---|---|
| ours, big atoll | 163 (rim with motu about 400 to 600 m) | 29 / 37 | 3 lee passes |
| ours, southern atoll | 187 | 33 / 41 | 1 |
| Rangiroa (checked) | | at most 35 to 38 | 2 main passes, Tiputa 14 to 45 m deep |
| Fakarava (OSM) | 572 | 20 to 60 (from memory) | 2 |

Atoll rims are wider flats than a high island's (x2), motu stand on the windward rim, at most about 340 m wide and drawn
out along the reef. Pictures: `atoll_8m.jpg`, `atoll_64_vs_8.jpg`, `atoll_oblique.jpg`, `atoll_section.jpg`.

## The bottle harbour at Kostati: a SWITCHED-OFF proposal (checklist 2.28 and 6.4)

`sim/bottle8.py`, settings `bottle8:` in `config/islands.yaml`, `enabled: false`. Nick has not ruled; nothing on the map
uses it. `python3 -m sim.bottle8 out/region/L1_kostati_east.npz --force` draws it for the picture only.

Where: the drowned crater of the tied volcano at the east end of the big Kostati island (centre about x 6.8, y 62.8
km), a bay of 2.5 km2 open to the south-east. The checklist's point (1.4, 63.2) is the sound west of it, a long channel
4 km by 1 to 1.5 km, which the reef step already shelters behind reef flats; the crater is the rounder basin.
Story: the crater's tuff rim once closed it; its lake spilled at the lowest point and the outlet cut a gorge, deepened
when the sea stood low; the sea came back in through the gorge (Pago Pago and St George's are drowned craters;
Santiago de Cuba's neck is about 180 m at its narrowest, Cienfuegos' 300 to 400 m, both from memory). What changes:
a rim ridge 300 m thick and up to about 45 m high across the mouth from the north-east headland (0.38 km2 of new
land), a channel about 200 m wide and 14 m deep between it and the south-west headland, the basin deepened to 22 m.

Picture: `bottle_before_after.jpg` (8 m ground before the reef step). Open: whether Nick wants it; whether the rim
should rather be a sand barrier (a lagoon-mouth bar, as at Cienfuegos' outer coast) than rock.

## Third tile: the outer ring's low limestone islands (19 December)

Box x 13 to 23, y 73 to 85 km: the low limestone island at (19.4, 77.5) and its neighbours on one shallow platform
behind a barrier reef (the Andros and Grand Cayman kind). Island settings (`region8:`).

- Island class by rock: limestone islands under 120 m sit on a carbonate bank (`bank`), whose lagoon keeps the regional
  pass's own floor down to 45 m (the 64 m design holds a 30 to 40 m lagoon behind the ring's barrier reef here) and is
  4 m deep where it has no plausible floor. A first try imposed 4 m everywhere and filled the 30 to 40 m lagoon: wrong,
  undone.
- Seagrass on sheltered lagoon sand 1 to 12 m down (checklist 1.29): 38 km2 on this tile. Mangrove on sheltered low
  tidal flats with no stream, as on Andros' west side (1.03, 1.40): only 0.13 km2 here (the island's shores are steep
  for mangrove; South's swamp shore is the main home).
- A blue hole (2.60) on the bank north-west of the island: 300 m across, 110 m deep (Great Blue Hole 318 m and 124 m).

Numbers: reef flat 182 m, lagoon median 3.3 m and deepest 36 m (Grand Cayman's North Sound 1 to 3 m, Andros' bank 2 to
10 m, from memory), pass spacing 9.8 km. Pictures: `ring_8m.jpg`, `ring_64_vs_8.jpg`, `ring_section.jpg`.

## Fourth tile: the middle island (19 December)

Box x -35 to -25, y 41 to 48 km, West's 8 m settings (a dry limestone island, not tropical basalt). Against Malta and
Menorca's south at 8 m (terrarium zoom 14, about 7 m native):

| | median slope | p90 | valley depth (p90) m | valley spacing m | gully spacing m |
|---|---|---|---|---|---|
| ours, middle island | 4.6 | 15.5 | 28 (56) | 1,061 | 568 |
| Malta | 3.3 | 10.3 | 33 (73) | 1,400 | 491 |
| Menorca, south | 3.8 | 14.0 | 38 (96) | 1,545 | 649 |

All inside or at the edge of the real range. Flaws: two small lakes stand on its limestone arm (closed hollows the 8 m
pass left; on karst in 0.6 m of rain they should be dry dolines); its coast has no cliffs like Malta's Dingli (250 m)
and no calas at the valley mouths like Menorca's; the table-mountain item (2.50) is not built. Pictures:
`middle_64_vs_8.jpg`, `middle_vs_real.jpg` (Menorca's blue bands are gaps in the source), `middle_oblique.jpg`.

## Fifth tile: New Vincentia (19 December)

Box x -112.5 to -104.5, y -44.5 to -33.5 km; no coral at 51 N, so no reef step. Run both ways:

| | median slope | p90 | top m (64 m map) | valley depth (p90) m | gully spacing m | ridge angle |
|---|---|---|---|---|---|---|
| main piece, West's settings | 28.1 | 43.5 | 329 (289) | 192 (269) | 507 | 30.8 |
| **main piece, islands' settings** | **16.2** | **26.8** | **288** (289) | 155 (183) | 411 | 8.9 |
| cone, West's settings | 32.3 | 47.3 | 460 (408) | 320 (382) | 545 | 40.4 |
| **cone, islands' settings** | **22.8** | **32.1** | **400** (408) | 245 (315) | 587 | 16.5 |
| 64 m map, main / cone | 16.0 / 22.0 | 24.3 / 30.4 | | 156 / 228 | 605 / 1,200 | 10.1 / 16.4 |
| St Kitts | 9.3 | 28.0 | 1,133 | 119 (278) | 359 | 18.9 |
| Nevis | 7.0 | 22.6 | 969 | 87 (220) | 318 | 20.6 |
| San Juan Islands | 3.9 | 16.5 | 583 | 67 (159) | 415 | 13.0 |
| Saltspring and the Gulf Islands | 9.3 | 23.5 | 708 | 101 (196) | 359 | 9.3 |

West's settings lift small steep islands' summits 13 to 27 % above the 64 m map (here and on the barrier-reef peak) even
with the summit guard, and over-steepen them. The islands' settings hold the summits and come closer to St Kitts and
Nevis on the steep tail; ridges are then softer than theirs. The San Juans and Gulf Islands are ice-planed sedimentary
islands, a guide to the cool coast's look, not to a volcanic pair's relief. New Vincentia is small (12.5 km2 against
Nevis' 93) and cliffed all round by the open-ocean swell, so it has no broad fan apron like St Kitts and Nevis (the 64 m
design). Pictures: `vincentia_64_vs_8.jpg`, `vincentia_settings.jpg`, `vincentia_vs_real.jpg`, `vincentia_oblique.jpg`.

## Cold review (19 December) and what was done about it

A second agent judged the pictures alone, as a coastal geomorphologist, without the code or these notes. Its points
and the response:

| Point | Response |
|---|---|
| Atoll rims 1 to 1.5 km wide, real 100 to 500 m | Atoll flat factor 2.0 -> 1.35; the measured flat is now about 150 to 200 m, the band with motu and front about 600 to 800 m (Fakarava's OSM rim 572 m) |
| Blue hole a perfect circle with vertical walls and a flat floor | Ragged lip, walls near 70 degrees, a bowl floor |
| Bank interior mottled like noise; real banks have tide-set shoals and channels | Seagrass now in meadows (900 m), bank sand waves scaled by depth. Tide-set sand ridges and channels are not built (open) |
| Bottle rim reads as a plank laid across the bay | Steep inner wall, a gentle outer apron running on under the sea as talus, a ragged crest |
| Lee reef a uniform band | Shallow hoa channels break the lee flat every 500 m or so |
| No coherent barrier reef with a moat round the high island, like Moorea's or Bora Bora's | Disputed in part: the high island is the young kind, and Moorea's own lagoon is narrow (405 m median on OSM). The barrier peak has a 27 to 36 m lagoon. Kept |
| Middle island: no cliffs (Dingli 250 m), no calas | Open: a coast job (sea cliffs by rock and exposure), not the reef step. The island's 64 m height (110 m) limits cliff height |
| New Vincentia narrow and steep, no fan apron or coastal plain like St Kitts and Nevis | The 64 m design (12.5 km2, cliffed by the open swell). Open, for the lead or Nick |
| Grey rock over the high island; no forest | The renderer's slope rule, not the ground; vegetation is a later step |
| Lakes on the limestone | Fixed: dry dolines on limestone under 1.5 m of rain |
| Motu differ between 64 m and 8 m | The 64 m islets are kept as motu where they lie on the reef rim; new ones are added on windward flats. Open |

## Review round of 19 December (lead's points on 529875e and 78b071a), on the fourth cut

Lead branch merged (fourth cut); the ice-context workaround is dropped (the ice box now stops at the map edge).

**Reef step.**
- Land: only 8 m land the 64 m map holds as reef-flat sea, in patches holding no 64 m land at all, is lowered;
  only islets lower than 6 m are reshaped as motu (at least 1 m above the water). Land tables:
  `atoll_land.csv`, `ring_land.csv` (every 64 m island of 2 ha or more keeps 98 % or more of its 8 m land).
- Rims: outline smoothed into arcs at 150 m, wobble only at 30 to 60 m; flats 520 m to windward with motu chains,
  140 m to leeward with hoa and passes (measured medians on the atoll tile 558 and 193 m); sand aprons in from the
  windward side, lobed.
- Lagoon floors shoal to the rim (mean about 0.6 of the deepest) and are deepest along the island side; never deeper
  than 1.3 x the 64 m map's floor plus 2 m, so the design's shallow banks stay shallow; class depths blended over 600 m.
- Atoll depths, checked: Andrefouet and others (2020), Marine Pollution Bulletin 160, 111580, Table 1 (multibeam):
  Mopelia 28.9 km2, mean 26.0 m, deepest 41; Takume 41.0 / 20.4 / 58; Manihiki 45.1 / 29.6 / 76; Takapoto 78.6 / 24.8
  / 43; Takaroa 86.0 / 25.8 / 48; pinnacles 0.50 to 5.42 per km2 of lagoon deeper than 20 m. Ours: big atoll 29.2 km2,
  mean 28.4, deepest 49.2, 2.2 pinnacles per km2; southern atoll 11.6 km2, 29.3 / 48.7, 1.1.
- Patch reefs in fields (on ridges of the drowned floor and in clumps), 1.5 % of the lagoon floor.
- Pictures: `atoll_vs_real.jpg` (beside Maupihaa and Tetiaroa, 16 km), `atoll_8m.jpg`, `atoll_section.jpg`,
  `ring_8m.jpg`, `ring_64_vs_8.jpg`, `ring_section.jpg`.

**High island on the fourth cut.** Summit clip: 357 cells, at most 33.4 m; top 634 m against 629 (+0.8 %), but a flat
table of 0.85 ha (133 cells within 1 m of the top). Gully spacing 637 m, now inside the real 347 to 645.

**Middle island: `sim/lime8.py`** (settings `lime8:`). Barrancs along the tile's own drainage, 30 to 40 m deep downstream
with walls about 70 degrees, drowned into calas; exposed coasts cliffed; dry dolines. Fourth-cut tile:

| | median slope | valley depth m | barranc wall slope p90 | cliffed share of coast |
|---|---|---|---|---|
| 8 m pass | 4.1 | 25 | 22 | 0.10 |
| after the limestone step | 4.4 | 38 | 55 | 0.47 |
| Malta | 3.3 | 33 | not resolved by the source | 0.30 |
| Menorca's south | 3.8 | 38 | not resolved by the source (published 60 to 90) | 0.49 |

Menorca's terrarium data (a 25 m-class model with gaps) shows Algendar as a smooth 70 to 98 m surface, so wall slopes are
taken from published descriptions. Benched plateaus were tried and dropped (they read as contour terraces). The bay in
the island's middle is the 64 m design's drowned valley basin, like Port de Mao: sheltered, shallow, with seagrass.
Pictures: `middle_8m.jpg`, `middle_vs_real.jpg`.

**New Vincentia** (fourth cut, three settings; Saba, the Quill and Nevis as yardsticks):

| cone | median slope | p90 | ridge angle | gully spacing m | top m (64 m 408) | cells within 1 m of top |
|---|---|---|---|---|---|---|
| x4, creep 0.01 | 21.4 | 31.0 | 16.1 | 568 | 401 | 26 |
| **x6, creep 0.007 (adopted)** | **22.9** | **34.2** | **18.3** | **370** | **408** | **16** |
| West's x10 | 30.7 | 44.9 | 36.0 | 554 | 411 | 484 (a 3 ha table under the clip) |
| Saba | 28.6 | 43.6 | 21.8 | 446 | 888 | |
| the Quill | 10.5 | 32.1 | 21.6 | 477 | 587 | |
| Nevis | 7.0 | 22.6 | 20.6 | 318 | 969 | |

Adopted as New Vincentia's own settings (`region8_lands:`, `--land vincentia`). Open: the shelf east of the cone has a
straight edge from the 64 m map. Pictures: `vincentia_vs_real.jpg` (8 km), `vincentia_settings.jpg`, `vincentia_64_vs_8.jpg`.

**Bottle harbour** (still off): crest tied to the headland it joins (18 m), falling to 0.3 of that towards the breach,
inner wall about 35 to 40 degrees in section, a gentle apron outside. `bottle_before_after.jpg`, `bottle_section.jpg`.

## Lead's notes on the atoll (pass) and ring (accepted), 19 December evening

- Grey wedge in the atoll lagoon: two causes, both fixed. Reef flat cut deep by a pass kept its reef-flat label (now
  labelled pass), and a small shallow patch of the 64 m map (an old reef strip) capped the lagoon depth with its 64 m
  pixel edges (the cap now uses the 64 m floor smoothed at 400 m, so only bank-sized shallows count). The lagoon floor's
  distances are also smoothed at 150 m.
- Motu: long thin strips along the outer side of the windward flat (a line 0.4 of the way in), at most about 220 m wide,
  thinner towards their ends, broken by short gaps; green inside a sand or rubble edge (`strand_forest` code 15).
  The 8 m soil and plant chain (`python3 -m sim.tile_chain TILE --box 69,83,76,100`) gives the motu interiors beach
  sand (62 %) and the dunes-and-beach community (65 %; its tropical list is sea grape, seaside mahoe, coconut: a strand
  scrub and forest). It also puts pine rockland and riparian woodland on the atoll's older islets, "young lava" soil
  under coral rubble, and 1.5 km2 of "prime arable": for the chain's owners (`config/fine.yaml`), not changed here.
- Passes: each pass is recorded in the step's .json (kind, place, width, depth) and arrowed on the pictures
  (`--passes`). Lee passes on atolls are 90 m wide and 15 m deep (Maupihaa's about 60 m; Tiputa 14 m on its lagoon
  side). The big atoll has three on its lee (west) side.
- Ring: the 64 m map's islands hold 32.2 km2 and the same islands at 8 m 37.8 km2 (within 150 m of each 64 m island).
  The difference is the 8 m coast lying slightly outward over the 64 m map's reef flats (median 64 m depth under the
  extra land -1.2 m): the 64 m reef flat at -1 to -2 m is at sea level within the 8 m pass's fine relief. The same
  holds on the atoll tile (6.1 to 7.9 km2) and the high island (27.4 to 33.7 km2 over the whole tile), so expect it
  on every reef land. A switch (`drown_attached_flats`, off) returns such ground more than 150 m out to reef flat.
- High island on the latest lead code (squashed summit clip): top 633.6 m (64 m 629), 68 cells within 1 m of the
  top (0.44 ha; the hard clip left 133). The five ponds on its central ridge (300 to 530 m, 0.055 km2) count as caused
  because the 64 m map has lakes there; the island step now drains ponds on porous basalt, tuff and ash higher than
  20 m unless listed as crater lakes (`crater_lakes`, none so far). For Nick's 64 m batch: those 64 m ridge lakes.

## Middle island barranc walls from Spain's 5 m lidar model, and the seam test (19 December, late)

**Barranc walls.** Spain's IGN 5 m elevation model (MDT05, from lidar; WCS `servicios.idee.es/wcs-inspire/mdt`,
coverage `Elevacion4258_5`) does resolve Menorca's barrancs, unlike the terrarium data. Over Barranc d'Algendar,
resampled to 8 m: wall slope median 13.9, p90 35.5, p99 59 degrees; barranc depth below its rims median 47 m, p90 75 m.
The limestone step's walls were too steep against that (p90 55) and are now gentler (`wall_run_m` 55,
`barranc_depth_m` 15 to 55):

| | wall slope median | wall slope p90 | valley depth m (median / p90) | cliffed share of coast |
|---|---|---|---|---|
| middle island now | 11.0 | 34.0 | 40 / 58 | 0.39 |
| Algendar, MDT05 at 8 m | 13.9 | 35.5 | 47 / 75 | |
| Malta (terrarium) | | | 33 | 0.30 |
| Menorca's south (terrarium) | | | 38 | 0.49 |

Gully spacing is still wide (777 m against 490 to 650 m on Malta and Menorca); open. A try at winding the barrancs
(a smooth warp of the channel lines) gave short comb-like spurs at the coast and was dropped.
Pictures: `middle_8m.jpg`, `middle_vs_real.jpg`, `middle_coasts.jpg` (exposed and sheltered), `middle_bay.jpg`
(the sheltered bay shore at 3 km), `middle_oblique.jpg`.

**Seam test.** The Kostati high island tile (A, box x 59 to 73 km) and a neighbour (B, box x 64 to 80 km), each run
alone on the latest lead code with the islands' settings, overlap over 64 to 73 km by 106 to 114 km (72 km2, 7.5 km2
of land). Over the overlap of the finished boxes:

| | land within 1 m | land p99 m | shallow sea (above -60 m) within 1 m | sea p99 m |
|---|---|---|---|---|
| 8 m pass | 97.4 % | 3.1 | 97.8 % | 1.9 |
| after the reef step | 97.4 % | 3.0 | 95.9 % | 5.8 |

After the reef step, the shore and reef codes agree on 98.9 % of coded cells, the reef platform on 99.6 %; code
disagreement is under 4 % in every 1 km column, with no rise towards either tile's edge. 91 % of stream cells (top 3 % of
flow) lie within 24 m of the other tile's, with the same flow (median ratio 1.00). The one real difference: a 0.3 km2
coastal pond on the islet at x 70.6, y 107.5 is open sea in A and a lake held at 2 m in B (its sill closes in one run and
not the other). Inside each computed tile, ground within 1.5 km of the computed edge differs by 7 to 9 m on average; that
is margin, cut away. Picture: `seam_region.jpg`. On these numbers, island tiles can be run side by side and joined.

**Ring seam by the deep tongue: fixed.** The bank rule (a carbonate bank keeps the regional pass's own floor) was a
switch: on where the blended class depth was the bank's and the floor shallower than 45 m, off elsewhere. Where the ring's
deep tongue reaches towards the barrier-reef islands the switch flipped along a straight line, and the floor on one side
was lifted up to 20 m. It is now a weight that fades over 12 m of class depth and 15 m of floor depth
(`bank_keep_band_m`, `bank_blend_depth_m`); the tongue runs on unbroken. Land unchanged (41.76 km2 on the tile).
Picture: `ring_8m.jpg`.

## Lead's reviews of 17:45 and 18:35 (19 December): layout, seam, middle island

**Tile layout** (`studies/islands/layout.py`, `layout8:` in config/islands.yaml; `layout_<land>.csv`,
`pictures/layout_<land>.jpg`). Every island lies wholly inside one tile with its reef (sea shallower than 30 m joined
to it) and 1.5 km of sea round it; tiles meet only over deeper sea. Tiles are capped at 30 km a side and 600 km2
(memory grows with area: the ring's 72 km2 tile peaked at 2.6 GB, its 81 km2 tile at 3.0 GB). Outer ring 7 tiles,
the chain's volcanoes (`arc`) 6, the big Kostati island 2, the middle isles 1, New Vincentia 1. No island is too big
for one tile, so no catchment-cut join is needed.

**Sea from the 64 m map.** The seam test's one real difference (a 0.3 km2 low flat at x 70.6, y 107.5: sea in one tile,
2 m land in the other) was 8 m ground over the 64 m map's open sea 8 m deep. The reef step now returns 8 m ground over
64 m open sea deeper than 4 m to the 64 m floor, with a soft edge (0.4 km2 on the high island tile), and opens coastal
ponds the 64 m map has as sea. The -1 to -2 m reef flats keep their 8 m coast, as accepted for the ring.

**Middle island.**
- Calas: the step's cala corridor never formed (it looked up the nearest cell of a dilated mouth mask, which in the sea is
  almost never a mouth). Fixed; and only barrancs draining 0.4 km2 or more end in a cala (7 now, about one per 3 km of
  coast); smaller barrancs end at the shore. The reef step keeps its reef flat 150 m off each cala (fresh water, sand).
- Shore: no beach and no reef flat at a cliff's foot (ground rising more than 12 m within 40 m of the shore): a bare
  foot, 4 m of water at the foot deepening outward, for 40 to 100 m out; no beach on a steep shore (more than 5 m rise).
  This applies on every island tile (the Na Pali coast has no fringing reef under its cliffs either).
- Cliffed share: Menorca's Migjorn from IGN MDT05 lidar (16 x 9 km at 8 m) 0.21; from terrarium tiles 0.49; Malta 0.30.
  Ours 0.42 after the reef step (cliff exposure threshold raised 0.45 to 0.55).
- Barranc spacing (lidar Migjorn: gully spacing 468 m, wall slope p90 30, valley depth 37 m): three tries failed and
  are left in the code switched off. (1) Winding the channels: comb-like spurs. (2) Furrows along the map's two joint
  sets steering the drainage (`joint_furrow_m`): spacing 581 m, but straight parallel scratches across the dome, and
  walls fell to p90 24. (3) Rough micro-relief on the plateau so drainage branches (`rough_m`): median slope 16.7 against
  4.3, crumpled. Kept: walls as accepted (p90 34.1, median 11.6), spacing 890 m. Proposed: barranc networks to the rock
  fabric session (structure-controlled relief), or a dendritic network grown from the coast inward.
- Pictures: `middle_iso_wide.jpg` (ours beside the lidar Migjorn round Cala Galdana, 9 km, x3, one colour ramp),
  `middle_iso_cala.jpg` (one barranc mouth and its cala beside Cala Galdana, 1.6 km, true height). The lidar panels
  show what is missing: Algendar's floor is 100 to 250 m wide and winds, with tributaries, on a plateau with metres of
  knolls and hollows; ours are narrow straight trenches on a smooth dome.
- Isometric pictures (`studies/islands/isoview.py`) use the lead's `studies/tile/iso.py` `iso()`; any 8 m tile, real
  place or lon/lat GeoTIFF, resampled to 8 m, one scale and one colour ramp.

**New Vincentia** (lead's 17:45 points).
- The rectangular shelf east of the cone is the 64 m layout's volcano `apron` (a circular sector with straight sides and
  an arc front, `sim/tectonics.py`), already in the agreed 64 m map. Cause and a lobed replacement are written up as a
  switched-off proposal for the 64 m batch: `studies/islands/proposals/apron_lobes.md`.
- Sea cliffs (`sim/cliff8.py`, `cliff8:`; run on the tile before the reef step). Same 8 m measure for all
  (`measure.coast_cliffs`: a shore cell is cliffed where the ground within 60 m inland stands more than 15 m above the
  sea; height is the highest ground within 150 m; corrected the same evening: it first measured from the shore cell's
  own height, which hid cliffs whose top is the shore cell):

| | cliffed share | cliff height median m | p90 m | land km2 |
|---|---|---|---|---|
| ours, 8 m pass alone | 0.34 | 61 | 93 | 13.31 |
| **ours, cliff top carried to the shore (adopted; no cut-back)** | **0.74** | **74** | **118** | **13.31** |
| Saba (terrarium, 8 m) | 0.89 | 114 | 165 | |
| Statia, the Quill (terrarium, 8 m) | 0.82 | 55 | 127 | |

  (A 90 m cut-back of the shore was tried first: it cost 7 % of the island's land and was dropped.) Saba is a 887 m
  cone, ours 408 m; ours now lies between Saba and Statia. Guts draining 0.2 km2 keep
  low mouths through the cliffs. Picture: `vincentia_iso_cliffs.jpg` (6 km, true height, beside Saba and Statia).

**Isometric views beside real places** (`isoview.py`, one scale, one colour ramp; real heights despiked of terrarium
no-data columns): `high_iso.jpg` (the high island beside Moorea, 14 km, true height), `atoll_iso.jpg` (the big atoll
beside Mopelia, 12 km, x3), `ring_iso.jpg` (the outer ring beside Palau's Rock Islands, 12 km, x3),
`middle_iso_wide.jpg`, `middle_iso_cala.jpg`, `vincentia_iso_cliffs.jpg`. Read by eye: the high island's valleys and
barrier reef read as Moorea's kind at a smaller scale; the atoll reads as an atoll (its motu are fewer and its lagoon
floor shows patch reefs Mopelia's source cannot show); Palau's Rock Islands are dissected karst towers and are the
wrong yardstick for the ring's low limestone islands on their bank. Low raised-limestone islands (Aldabra, Mangaia's
makatea) would be the fair comparison; open.

**Crumpled near-shore floor (middle island).** Measured: the 8 m tile's sea floor within 1.5 km of the shore has the
same short-wave relief as the 64 m map read bilinearly at 8 m (sd 26 to 31 m against 26 to 29 m), so the crumple is the
64 m floor's facets and low-stand gullies carried through, not made at 8 m. The reef step now smooths the open shelf
outside the reef (shallower than about 80 m) at 250 m, keeping its mean depth (`shelf_smooth_m`), on every island tile:
a shelf of sand, as off Menorca. `middle_iso_wide.jpg` redrawn.

**Ring whole-land run, first tiles.** Tile 6 showed a straight north-south step of 5 to 7 m across its lagoon. Two
causes, both fixed in the reef step: the apron length that shoals the lagoon floor came from noise that turned by three
times within 100 m along a lattice line (now smoothed at 150 m, like the floor's distances), and the drowned-valley rule
kept the old floor only above a hard depth threshold (now a weight). `ring_t6.jpg`. The island assembly
(`studies/islands/assemble.py`) takes each 8 m cell from the tile whose island unit is nearest, so tiles hand over only
midway between islands, over deep sea; heights are feathered over 400 m there and at box edges, and the 64 m map fills in
outside every tile.

**Middle island: the lead's ruling of 20:45 on barrancs.** Menorca's winding barrancs drain 9 to 17 km2 off a platform
tilted seaward over 5 to 8 km (the rock fabric session, 60bc71d, from IGN MDT05); the middle island is a 20 km2 dome
whose largest catchments drain 2.7 and 2.2 km2, so its valleys can only be short and radial. No 8 m step changes that;
"a larger tilted limestone platform, if wanted" goes on Nick's 64 m list. The island is now compared with small
limestone islands of its own size (terrarium tiles at 8 m, despiked; the same code; `small_lime_numbers.json`):

| | land km2 | top m | median slope | valley depth m | gully spacing m | cliffed share | cliff height m |
|---|---|---|---|---|---|---|---|
| **ours** | 19.7 | 110 | 4.9 | 40 | 892 | 0.61 | 48 |
| Comino | 3.4 | 90 | 5.8 | | 1044 | 0.44 | 42 |
| Cabrera | 12.6 | 168 | 12.5 | 95 | 1111 | 0.67 | 58 |
| Formentera's La Mola | 22.1 | 192 | 2.5 | 24 | 225 | 0.52 | 82 |
| Gozo | 65.5 | 183 | 5.4 | 61 | 535 | 0.65 | 80 |
| Malta (20 km window) | 218.5 | 252 | 3.3 | 32 | 485 | 0.54 | 83 |

Ours lies inside the small islands' range on every count; its valleys are shallower than Cabrera's and its cliffs lower
than La Mola's and Gozo's, which stand higher. (Cliffed share by the corrected sea-cliff measure, so 0.61 here and not
the 0.42 of the older limestone measure above.) Barrancs: short radial ravines; the larger ones (0.4 km2 and more) end
in a small cove, cliffs between, as the lead ruled. The three tries stay off.
