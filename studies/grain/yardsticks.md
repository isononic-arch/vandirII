# Grid grain yardsticks (PROPOSAL)

Real ground: USGS 3DEP 1/3 arc-second (about 10 m) through the project's terrarium fetcher, resampled to 8 m, 16 km boxes.
Axis ratio = power along the diagonals / power along the grid axes (1 = no grain); median of 6 km windows. 'turned' = the same DEM turned 45 degrees (should read about 1/r: a check of the measure).
Straight valleys: share of channel length (channels over 0.1 km2, main stems, traced on the raster turned 22.5 degrees so the tracer's own grid sits off the world's) in runs over 400 m whose cells stay within 12 m of the run's chord. 'on grid' = runs within 5 degrees of 0, 45, 90, 135 (40 degrees in all); 'control' = runs within 2.5 degrees of the eight bearings halfway between the world grid and the tracer's grid (also 40 degrees in all); 'grid excess' = on grid / control (1 = world grid bearings not favoured).

| place | kind | axis 16-40 m | axis 40-80 m | axis 80-160 m | axis 160-256 m | axis 256-640 m | turned 16-40 | turned 40-80 | straight on grid | straight control | grid excess | channel km |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| john_day | dry | 1.25 | 1.06 | 1.04 | 0.92 | 1.25 | 0.81 | 0.96 | 0.005 | 0.004 | 1.03 | 522 |
| diablo | dry | 1.41 | 1.05 | 1.11 | 1.02 | 0.96 | 0.74 | 1.01 | 0.000 | 0.000 | 0.00 | 564 |
| book_cliffs | dry | 1.24 | 1.03 | 0.98 | 1.05 | 0.90 | 0.87 | 1.01 | 0.002 | 0.002 | 0.90 | 639 |
| oregon_coast | wet | 1.20 | 0.95 | 0.89 | 0.92 | 1.02 | 0.85 | 1.11 | 0.008 | 0.007 | 1.04 | 495 |
| olympic_foothills | wet | 1.05 | 0.85 | 0.85 | 0.79 | 0.95 | 1.13 | 1.37 | 0.014 | 0.009 | 1.57 | 498 |
| king_range | wet | 1.10 | 1.06 | 1.06 | 1.08 | 1.01 | 0.97 | 0.98 | 0.001 | 0.004 | 0.28 | 406 |
| klamath_coast | wet | 1.33 | 0.98 | 1.03 | 0.98 | 1.05 | 0.72 | 1.01 | 0.003 | 0.000 | 2840224.75 | 498 |
