# Ice-scoured gentle ground at 8 m (PROPOSAL)

Brief: `studies/sessions/scoured_ground.md`. Branch `claude/m3-scoured-ground`. **Everything here is a PROPOSAL until
Nick confirms it.** No names, no lore.

North's high ground between its lakes was scraped by ice. Real ground of that kind is knock-and-lochan: rounded rock
knobs 100 to 300 m across, each its own shape, and hollows between them holding small lakes with lobed shores (the
Isle of Lewis, Hardangervidda's edge, the Canadian Shield). Ours is a smooth sheet with a faint one-way streak. Three
tries from joint planes failed (`studies/fabric/README.md`, PARKED); none of them is repeated here.

## Run it

```bash
python3 -m studies.scoured.real              # fetch the real ground (lidar, at 8 m) -> out/scoured/real/
python3 -m studies.scoured.measure real      # the yardstick table -> out/scoured/real_numbers.json
python3 -m studies.scoured.measure tile out/iceforms/L1_<name>.npz [x0,x1,y0,y1]
```

## Real yardsticks (lidar averaged to 8 m)

| Place | Source | Knob relief m | Tops per km2 | Lakes per km2 | Lake share | Shore ratio | Knob long/short | Knob width m | Knob bearing strength |
|---|---|---|---|---|---|---|---|---|---|
| Lewis, central moor | Scottish lidar 2019, 50 cm | 2.51 | 8.4 | 3.0 | 6.2 % | 1.25 | 1.94 | 143 | 0.66 |
| Hardangervidda, western edge | Kartverket 1 m | 1.52 | 1.9 | 3.1 | 3.5 % | 1.52 | 2.68 | 120 | 0.79 |
| South-east Lewis, Loch Erisort to Loch Seaforth (for Assynt) | Scottish lidar 2019, 50 cm | 2.07 | 6.6 | 0.6 (3.5 on all gentle land) | 0.2 % (4.1 %) | 1.45 | 2.04 | 113 | 0.67 |
| Canadian Shield inland of Parry Sound | NRCan HRDEM 1 m | 2.39 | 15.5 | 2.3 (5.6) | 4.7 % (15.7 %) | 1.30 | 1.95 | 124 | 0.17 |
| Canadian Shield south of Sudbury | NRCan HRDEM 1 m | 2.99 | 16.4 | 1.6 (4.7) | 1.1 % (10.7 %) | 1.29 | 2.03 | 142 | 0.50 |

- Knob relief and tops: `studies.fabric.measure.knobs` (the lead's measure). Lakes: North's plateau measure (upper
  40 % of gentle land); in brackets, all gentle land, which suits low boxes whose lakes lie in the lower ground.
- Shore ratio: shore length over the same shore smoothed along itself with a 100 m window, median by length, lakes of
  0.5 ha and more not cut by the box edge. 1.0 is a smooth oval.
- Knobs: patches standing 1.5 m above their 150 m surroundings, 0.3 to 12 ha. Bearing strength: 0 means no shared
  bearing, 1 all alike. Real knobs line up on a regional bearing (0.5 to 0.8 in four of five places), and that
  bearing is not always the ice flow: on Lewis it lies about 55 degrees off the flow I took from memory, so it is more
  likely the gneiss's own grain. Flow bearings in `places.py` are approximate.
- Assynt has no public lidar (the Scottish collections skip grid squares NC0 to NC2) and EU-DEM at 25 m cannot show
  knobs 100 m across; south-east Lewis, the same Lewisian gneiss in the same rougher, higher ground, stands in for it.

What the five agree on: knobs about 110 to 145 m wide, about twice as long as wide, 1.5 to 3 m of knob-scale relief,
lobed shores (ratio 1.25 to 1.5). Where they differ: closed tops per km2 run from 2 (the Vidda) to 16 (the Shield),
and lake cover from 2 to 16 %.

## Method (`sim/scoured.py`, `config/scoured.yaml`; hook in `sim/iceforms.py`, off by default)

Two fresh approaches, compared on the same North tile:

1. **process**: rock strength in patches 100 to 400 m across (gradient-noise fBm, stretched 1.6 x along one regional
   grain and warped, so no line or lattice shows), then a short ice-erosion run: abrasion faster on weak rock and on
   faces turned up-ice, plucking of steep lee faces, polishing that rounds every knob. Ice flow from the whole map.
2. **texture**: the band under about 300 m of the five real places, mixed on a world-keyed lattice (1.2 km cells,
   one place, offset, mirror and turn per lattice point, blended), each piece turned so its ice flow lies along ours.

Both act only where the ice was at least 80 m thick, the ground gentler than 11 to 15 degrees and the till thinner
than 1 to 3 m, away from the sea and the 64 m lakes; the change keeps nothing longer than 600 m and leaves summits
alone. Lakes come from North's own water step, which runs right after.
