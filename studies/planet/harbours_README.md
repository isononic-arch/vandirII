# Harbour and city-site study

Re-run: `python3 -m studies.planet.harbours out/planet/L0_64.npz` (about 50 seconds, one core). It writes `sites.csv`,
`ranks.txt` and three pictures to `out/harbours/`. Nothing in the simulation, config or layout is touched.

The project checklist asks for "a map that scores every coast for shelter, depth, flat ground and fresh water, best and
worst". This is that map, with the extra measures the owner asked for. Positions are world km (x east, y south).
Everything below is **measured on the 64 m whole-map run** unless it says *inferred* or *from memory*.

## What was scored

- 3,749 candidate points: shore water cells beside land pieces of 2 km2 or more, one per 770 m of coast, plus New Vanton's own
  harbour point. Work is on a 128 m grid (a cell is sea if two of its four 64 m cells are sea).
- A site's **score** is the weighted mean of nine group scores, each 0 to 1. The weights are a judgement (inferred); the
  study also re-ranks under four other weightings (below).

| Group (weight) | Measured at the point | 1.0 means |
|---|---|---|
| Shelter (0.18) | Open-water fetch along 32 compass headings out to 120 km; arc open to the ocean; gale sea height (20 m/s, fetch-limited, cosine-weighted over 45 degrees; fully developed 8.6 m) from the prevailing wind and from the worst heading | 0.5 m or less; 0 at 4 m or more |
| Depth (0.16) | Distance to 8 m water; controlling depth and narrowest width of the best sea route (at least 300 m wide) to open water 8 km from land | 8 m water at the shore, 12 m or deeper route, 700 m or wider |
| Anchorage (0.08) | Area of sheltered water (gale sea 1.5 m or less) 8 to 40 m deep within 6 km | 5 km2 or more |
| Access under sail (0.08) | Exits of the sheltered body, their bearings against the wind (an exit within 67.5 degrees of the wind is wind-bound); share of winds that drive a ship from the outer water onto land within 20 km | two exits off the wind, no lee shore |
| Ground (0.16) | Buildable land (slope under 5 percent, 2 to 80 m up) within 3, 8 and 15 km; length of usable waterfront within 5 km | 12, 60 and 200 km2; 12 km |
| Fresh water (0.06) | Largest river mouth (basin 5 km2 or more) within 5 km, in m3/s | 30 m3/s or more |
| Hinterland (0.12) | Land and buildable land reachable without crossing 100 m; lowest pass to the coast on the other side (inner sea or outer ocean) | 2,000 km2 and 400 km2; no pass over 0 m |
| Position (0.10) | Sailing distance to the fault strait (40 percent), mean to the other four main lands (30), to the middle of the inner sea (15), to the open western ocean (15) | 0 km; the scale is 60, 150, 100 and 80 km |
| Climate (0.06) | Mean temperature and rain on low land within 5 km | 9 C or warmer, 0.6 to 2.2 m of rain |

Wind (given): north of 37 N from the north-west (315 degrees), south of 29 N from the east-north-east (67.5), blended between.
Fault strait: the narrowest neck of water between North and West, at (-72.0, -47.9), 5.6 km across by the nearest-land measure.
Middle of the inner sea: the point farthest from land between West and East, (-20.8, -20.2). Inner-sea shore: water nearer
(by sailing) to that point than half the way to the open western ocean.

## Result

New Vanton is the best site within 3 km of (-79.5, -28.8), which is its narrows point (-82.1, -29.0): score **0.773**.
Counting New Vanton's harbour system once (all points within 10 km of it), **it ranks 3rd on the whole map and 2nd of the sites within 40 km sailing of the fault strait**.
Its harbour system's best single shore point is on the big island's side of the outer bay, (-87.0, -27.8), 0.789.

Best 10 distinct sites, picks 10 km apart (full 25 in `ranks.txt`):

| # | x, y | Score | Notes |
|---|---|---|---|
| 1 | -52.3, -30.8 | 0.817 | West's inner-sea shore; flat ground, no river, dry |
| 2 | -53.7, -20.5 | 0.803 | West's inner-sea shore, further south |
| 3 | -87.0, -27.8 | 0.789 | **New Vanton's harbour system** (outer bay) |
| 4 | -71.6, 88.9 | 0.770 | South's north coast; far from everything |
| 5 | -44.5, -50.9 | 0.769 | North's south shore, inner-sea end of the strait |
| 6 | -1.1, 14.4 | 0.769 | East's west coast; biggest lowland |
| 7 | -0.7, -20.3 | 0.738 | East's west coast |
| 8 | -0.8, -6.2 | 0.731 | East's west coast |
| 9 | 2.1, -42.4 | 0.720 | East's north-west |
| 10 | -76.6, -29.4 | 0.720 | the NV basin head (same system as #3) |

New Vanton against its two best rivals (first two numbers per column are measured at the site):

| Measure | New Vanton | Rival 1 (-52.3, -30.8) | Rival 2 (-53.7, -20.5) |
|---|---|---|---|
| Gale sea, prevailing wind / worst | 0.59 / 0.60 m | 0.08 / 0.61 m | 0.19 / 0.52 m |
| Route to open water: depth, narrowest | 30 m, 1.4 km | 30 m, 0.9 km | 12 m, 0.6 km |
| Sheltered anchorage 8 to 40 m | 28.5 km2 | 9.0 km2 | 23.5 km2 |
| Exits (off the wind / all), downwind land | 1 of 4, 2.6 km | 4 of 6, 53 km | 4 of 5, 52 km |
| Buildable land within 3 / 8 / 15 km | 0.6 / 25 / 57 km2 | 11.9 / 72 / 127 km2 | 4.3 / 36 / 107 km2 |
| River at the site | 32 m3/s | 0.05 m3/s | 4 m3/s |
| Land reachable under 100 m (flat part) | 539 km2 (188) | 539 km2 (188) | 539 km2 (188) |
| Sailing to strait / inner-sea middle / open ocean | 29 / 90 / 29 km | 33 / 36 / 70 km | 49 / 33 / 75 km |
| Mean temperature, rain | 10.8 C, 1.79 m | 10.6 C, 0.49 m | 11.5 C, 0.48 m |

New Vanton's group scores and rank among distinct harbours on that measure alone (many sites hit 1.0, so ranks on saturated
measures only mean "tied at the top"):

| Group | Score | Rank | Beaten by (x, y) |
|---|---|---|---|
| Shelter | 0.91 | 54 | (32.6, 58.2), (-8.6, 67.0), (0.6, -5.6), (-91.5, -25.0) all 1.00 |
| Depth | 1.00 | tied 1 | none |
| Anchorage | 1.00 | tied 1 | none |
| Access under sail | 0.37 | 87 | (-11.5, 25.2) 0.91; (24.4, 67.1); (23.0, 21.2); (-46.9, 52.0) |
| Ground | 0.38 | 24 | (-67.9, 91.2) 0.88; (-50.6, -29.9) 0.85; (0.4, -37.1) 0.72; (-60.6, -32.7) 0.68 |
| Fresh water | 1.00 | tied 1 | none |
| Hinterland | 0.81 | 27 | East's west coast at (-4.3, -10.0), (2.0, -20.2), (0.4, 6.7) and (20.8, -35.5), 0.97 |
| Position | 0.60 | 13 | (-72.0, -45.1) 0.75; (-80.2, -51.3) 0.71; (-62.1, -47.2) 0.70; (-80.3, -39.4) 0.70 |
| Climate | 1.00 | tied 1 | none |

Is the rank sensitive to the weights? Yes, but it stays in the top few:

| Weighting | New Vanton | Rank | Best elsewhere |
|---|---|---|---|
| Default | 0.773 | 3 | (-52.3, -30.8) 0.817 |
| Equal | 0.786 | 3 | (-53.8, -20.9) 0.797 |
| Harbour physics heavy | 0.811 | 7 | (-53.8, -20.9) 0.886 |
| City growth heavy (ground, hinterland, water) | 0.735 | 6 | (-0.7, -1.0) 0.754 |
| Trade position heavy | 0.736 | 3 | (-52.3, -30.8) 0.774 |

Best 10 within 40 km sailing of the fault strait (picks 6 km apart): (-52.3, -30.8) 0.817; (-87.0, -27.8) 0.789; New Vanton
narrows 0.769; (-47.7, -25.8) 0.766; (-51.9, -37.8) 0.710; (-39.9, -38.3) 0.703; (-46.4, -41.7) 0.700; (-79.8, -55.7) 0.700;
(-53.4, -49.3) 0.696; (-82.9, -36.3) 0.690. Seven of the ten are on the inner-sea shore of West or North, not on the ocean.

## Would history have picked this site?

*Inferred (a judgement from the numbers and from real cities; real figures are from memory).*

- **Yes for the harbour.** New Vanton's harbour is as good as any on the map on depth (30 m route), anchorage (28 km2 of
  sheltered 8 to 40 m water; Bedford Basin alone is about 17 km2, from memory), shelter
  (a gale makes 0.6 m inside) and a river of 32 m3/s (the Thames is about 65 m3/s and Boston's Charles about a sixth of that, from
  memory). Sydney's Port Jackson and San Francisco Bay are larger, from memory.
- **It is the nearest great harbour to the open western ocean (29 km) and 29 km from the fault strait.** That is the Lisbon,
  New York, Halifax position: the first safe landfall for ships crossing the ocean. The inner-sea shore sites listed here are 70 km or more
  from it.
- **But it would not win by default.** Real commercial capitals have flat ground and a way inland. New York had the
  Hudson-Mohawk gap to the Great Lakes (the Erie Canal, 1825) and flat Manhattan; Boston, with hills and no gap, was
  overtaken. New Vanton has only 0.6 km2 of buildable land within 3 km (Manhattan alone is about 59 km2) and a 50 km2
  river basin that leads nowhere inland. That is Halifax and Brest: superb harbours, small cities.
- **Rival 1 and 2, West's inner-sea shore at (-52.3, -30.8) and (-53.7, -20.5)**, have 20 times the flat ground within 3 km
  (11.9 against 0.6 km2), exits on several bearings and a lee shore 50 km away instead of 2.6, and sit 35 km from the middle of
  the inner sea instead of 90. They have no river (0.05 and 4 m3/s) and 0.5 m of rain a year (rain shadow, Madrid-like), and are
  70 km from the ocean. A historian would call them a Montreal or a Chicago: great once an inland trade exists, not the
  landfall. I expect New Vanton to be the **landfall and gateway city** and one of those shores the **second city**,
  unless the inner sea trade outgrows the ocean trade.
- **Sites on the fault strait itself** (the Istanbul, Copenhagen and Singapore logic: a toll on the one passage) have the
  best position scores (0.75 at (-72.0, -45.1)) but little flat ground (none at the neck itself, at most 3 km2 within 3 km at the four best-position points) and no
  river: the strait is 5.6 km across at its neck, wide against the Bosporus (0.7 km) and the Sound (about 4 km at its narrowest,
  from memory), so a gun battery cannot close it and a toll cannot be enforced from one shore. They would be a customs and
  pilot port, not the capital. The nearest good strait site is (-79.8, -55.7) on North's south-west coast (0.700).
- **East's west coast** wins on land (a 1,436 km2 lowland, 571 km2 of it flat) but is far from the ocean (over 100 km) and
  has only small rivers at the best sites. It is the natural granary and the likeliest *inland* rival in the long run.

So: yes, New Vanton is a credible capital of trade for ships crossing the ocean. It is not the unique best site; the
inner-sea shore of West beats it on land and position and loses on water and ocean access. The weakness list below is what
would decide it.

## New Vanton's real weaknesses, and the smallest cure for each (all PROPOSALS, nothing changed)

| Weakness (measured) | Smallest change | Label |
|---|---|---|
| **Almost no flat ground at the harbour.** 0.6 km2 buildable within 3 km, 25 within 8 km, 57 within 15 km (rank 24 on ground). Within 4 km there are 2.8 km2 at 5 to 8 percent slope and 3.8 km2 at 8 to 12 percent. | Soften about 6 km2 of 5 to 12 percent slope on the terraces beside the narrows and basin head to under 5 percent, taking the 3 km figure to about 6 km2 (Rival 4's level). No new land, no new river. Or fill 2 to 3 km2 of the basin's tidal edge, as Boston did. | PROPOSAL |
| **Every exit but one faces the wind.** Exits at 244, 281, 308 and 339 degrees against a 315 degree wind: 3 of 4 are wind-bound (Brest). The outside water is a lee shore, with land 2.6 km downwind of the outer water. | Cut a south-facing channel through the low isthmus (about 5 m high, 2.4 km of land) near (-89.7, -24.4), 8 km from the narrows, to add an exit on a bearing of about 200 to the 244 degree one. The spot comes from a land-gap search and should be checked on a map first. | PROPOSAL |
| **No easy road or water route to the inner sea.** Direct line east, the ridge crest is 355 to 370 m (saddle near (-68.3, -25.3)). A lower land route exists but is about 30 km round the north to (-52, -38), and its lowest saddle is 41 to 45 m, right behind the narrows at (-81.0, -29.9). The DECISIONS figure of a 145 m, 7 km pass is not what this study finds (60 m by the lowest route here, 45 m on the 64 m grid); the two used different routes. | Notch the 41 m saddle behind the old town at (-81.0, -29.9) to about 10 m over 0.5 km. That makes the whole low route from the city a continuous under-45 m corridor into the 539 km2 lowland and out to the inner-sea shore. A direct east gap would need about 250 m of cut and is not the smallest. | PROPOSAL |
| **Small hinterland and no navigable river.** 539 km2 of land under 100 m (188 km2 flat) against East's 1,436 km2 (571 flat); the river basin is 50 km2. | The same notch (it is what joins the city to the 539 km2 lowland). No river change: Nick settled the river on 18 December. | PROPOSAL |
| **Off-centre.** Mean sailing to the other four lands 68 km (Rival 1: 55), 90 km to the inner-sea middle (Rival 1: 36), though only 29 km to the strait. | None needed: the strait is 29 km away and is the way in. This is the cost of being the ocean landfall, and the reason a second city on the inner sea is likely. | no change |

Not weaknesses (measured): shelter, depth, anchorage, fresh water (32 m3/s), climate (10.8 C mean, the same as Boston's 10.9 C and warmer than Halifax's 6 C, both from memory; both ports stay ice-free).

## Limits, honestly

- **Waves**: fetch-limited gale sea only. Swell and diffraction through narrows are not modelled; a "aperture rule" stops a long
  fetch counting unless the rays within 22.5 degrees of it agree, so one thin ray through a gap cannot raise a bay's waves.
  Tide and surge are not modelled. The harbour inside a narrows is therefore a little over-sheltered.
- **Exits** are found from the sheltered water (gale sea 1.5 m or less) within 25 km; bearings are from the site to the
  exit cluster, not the channel's own axis. Beating out of a narrows is judged by the 67.5 degree rule only.
- **Grid**: 128 m cells. The approach width is cell-counted (about 128 m steps); passes use the lowest 64 m cell of each
  128 m cell. Rivals sit on 770 m steps, so a point can miss the very best spot of a harbour by a few hundred metres.
- **Weights, saturation limits and the inner-sea split are judgements.** The scores of the top dozen sites are within 0.1 of
  each other, so ranks 1 to 8 are close; the weight table above shows how much they move.
- **Rain and temperature** are the run's, not checked here. Rain of 0.5 m on the inner-sea shore is a measured result of
  the rain shadow and would matter for farming, not for the harbour.
- The units of `q` were checked against `river_ladder.py`: m3 per year, flow at river mouths with 5 km2 or more of basin.
  `land_id` was checked too: in this file it matches `lands` directly (West = 1, 1,057 km2), not offset by one.
  A few unassigned land pieces carry 255; each land piece takes the majority id of its cells.
