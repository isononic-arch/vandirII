# Coast stage: tides, waves and coast types (PROPOSAL)

Everything here is a proposal. These are background maps for the 8 m coast
pass; nothing moves in the game and no terrain is changed.

## What it is

- `sim/tides.py`: spring and neap tide range, high-water level and peak tidal
  current for every sea and shore cell of the whole map.
  - Real physics: linear frequency-domain shallow-water equations for the two
    main tides (M2 and S2), with Coriolis and quadratic bed friction
    (linearised and iterated). Solved on the game's squeezed sea depths.
  - A 512 m solve of the whole map, then nested 128 m tiles along the coasts,
    then 64 m output. Currents get a shallow-water boost and are capped by the
    head the tide can drive across a narrows (Bernoulli limit).
  - The open ocean is forced at the map rim with one designed amphidromic point
    (the place where the tide has no range), set in `config/coast.yaml`.
- `sim/coast.py`:
  - Waves at every shore cell: fetch-limited wind sea (reuses
    `studies/planet/harbours.py`), ocean swell by openness, depth limit,
    mean and storm wave height, wave power, net longshore drift (CERC).
  - Coast recipe: blended shares (no hard lines) of 13 coast types:
    hard cliff, shore platform, soft cliff, boulder, rocky shore, shingle,
    sand beach, tidal flat, salt marsh, mangrove, skerry, fjord, reef.
    Plus dunes, raised beach, spit and barrier candidates, sizes in metres.
  - River mouths sorted on the Galloway triangle (river, wave, tide):
    funnel estuary, bar-built estuary, ria, wave/river/tide-shaped delta,
    fjord-head delta, with funnel mouth width and length where tidal.
  - `run(fields, dx, x0, z0, large=...)` works at any cell size; lengths are in
    metres and the noise is fixed to world position. `point(x_km, y_km)` gives
    a drop report.
- `studies/coast/features.py`: list of tidal races, spits, tombolos, tidal
  islands, widest flats, marshes, mangroves, dune fields, barriers, skerries,
  stacks and surf coasts, with world-km positions.
- `studies/coast/maps.py`: whole-map tide range, peak current, waves with drift
  arrows, coast types; close-ups of West, North, East's south coast, South and
  the Kostati archipelago.

## How to run

```
python3 -m sim.tides                 # about 8 minutes, 2 GB: out/coast/tides_64.npz
python3 -m sim.coast                 # about 1.5 minutes, 2.7 GB: out/coast/coast_64.npz, mouths.json
python3 -m studies.coast.features    # 15 s: out/coast/features.json, features.txt
python3 -m studies.coast.maps        # 30 s: out/coast/*.jpg
python3 -m sim.tides point X Y       # tide at one spot, km
python3 -m sim.coast point X Y       # coast report at one spot, km
```

Settings: `config/coast.yaml`. Tests: `tests/test_coast.py`.

## Realism checks (figures from memory unless stated)

- Open West and North coasts: spring range 3.5 to 4.4 m. Real: Halifax about
  2 m, west Ireland 3 to 4 m, west Norway 1 to 2 m, Hebrides 4 m.
- New Vanton harbour: 3.5 m, same as its open coast, like Halifax and Bedford
  Basin (no amplification in a deep fjord-like harbour).
- Inner sea: about 2 m, not the 0.5 m first hoped for. It is open at both ends,
  so the ocean tide walks in. A closed sea like the Baltic or Mediterranean
  would need a much narrower mouth.
- South and Kostati: 0.7 to 0.9 m, like the Caribbean or Hawaii (0.5 to 1 m).
- Currents in narrows top out at 3 to 3.5 m/s. Real races are stronger:
  Saltstraumen about 10 m/s, Seymour Narrows about 7.5, Pentland Firth about 8,
  Naruto about 5. Ours are like the Menai Strait or the Gulf of Corryvreckan
  on a mild day.
- Wave power on exposed West coast: about 15 kW/m mean, storm Hs 9 to 10 m.
  Real: west Ireland and Scotland 40 to 70 kW/m offshore, 10 to 25 at the shore.
- Longshore drift on exposed sandy coasts: 1 to 2 million m3/yr. Real: Dutch
  coast 0.5 to 1, Gold Coast Australia about 0.5, Outer Banks 0.5 to 1.

## Weak points

- The amphidromic point is a design choice; it sets where tides are big.
- Inlets narrower than about 128 m are not resolved, so tidal choking in small
  lagoons is missing and funnel estuaries come out short (1 to 6 km).
- Currents are milder than the famous races; the 64 m grid smooths narrows.
- Trade-wind coasts may be under-powered (about 3 kW/m).
- Drift uses the CERC formula without calibration.
- Tidal-flat width is capped at 10 km.
- Mangrove now follows the coldest-month sea temperature (16.5 C start, full at 20 C;
  memory, after Duke and others 1998). It used the annual mean before.
- East's main estuary (checklist E4) reads as a ria because of its limestone
  walls, not a funnel.

## Hooks for vegetation and soil (wired: see `studies/chain/README.md`)

Keys in `out/coast/coast_64.npz` that the later stages could read. Coast-type
shares are one stacked array `shares`, layer order in `class_names`.

- Vegetation: `tide_range_spring`, `tide_high_water` (salt-water reach),
  `shares` layers `salt_marsh`, `mangrove`, `tidal_flat`; `dune`,
  `wave_power_kw` and `exposure` (kelp, salt-spray grassland), `tide_scour`.
- Soil: `shares` layers `sand_beach`, `shingle`, `mangrove`, `tidal_flat`
  (mud); `dune`, `raised_beach`, `sand_supply`, `gravel_supply`.
