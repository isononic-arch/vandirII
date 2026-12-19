# East at 8 m (iteration 7)

**Everything here is a PROPOSAL** until Nick confirms it. Settings live in `config/east.yaml`; the switches that hook the
new steps into the 8 m pass are `region.east_*` in `config/planet.yaml`. Nothing here changes the 64 m whole map.

Base: the agreed whole map (fingerprint SAME: land 8,036.5 km2, East 3,438.8 km2, highest 1,812.5 m), rebuilt here on
19 December from the lead's fix 7539d33.

## Run it

```bash
VANDIR_CHECKPOINT=1 python3 -m sim.planet full        # once; then python3 -m studies.planet.fingerprint must print SAME
python3 -m studies.east.real                          # fetch the real places (about 50 MB of tiles, cached in out/reference)
python3 -m sim.east8 east_dry                         # tile 1 (x 24..40, y -12..4): about 28 min, 5.5 GB
python3 -m sim.east8 east_crater                      # tile 2 with the crater (x 14..30, y -3..13)
VANDIR_SET="region.east_transfer=false,region.east_karst=false,region.east_crater=false,region.east_dry_lakes=false" \
  VANDIR_TAG=_A python3 -m sim.east8 east_dry --resume sea     # the same tile, our kernel's relief only (recipe A), 6 min
python3 -m studies.east.report numbers east_dry       # numbers beside the real places
python3 -m studies.east.report lineup east_dry        # 4 km panels: ours beside real places
python3 -m studies.east.report crater east_crater     # the crater beside Meteor, Tswaing, Wolfe Creek, Lonar
python3 -m studies.east.report karst east_crater      # our limestone beside the Causse Mejean, the Murge, Gador
python3 -m studies.region.seam out/region/L1_east_dry.npz out/region/L1_east_crater.npz out/east/seam.jpg
python3 -m studies.east.blend                         # which recipe where, all of East
python3 -m studies.east.floods prepare; python3 -m studies.east.floods run F east kd=0.004 a_ch_m2=400 k_bare=8 theta=3
python3 -m studies.east.cones                         # the puy cones on a region run (picture only)
```

`--resume sea` redoes everything after the sea-level cycle from the saved state (`out/region/_state_<tile>_sea.npz`), so a
change to the East steps costs minutes, not half an hour.

RESULTS_PLACEHOLDER
