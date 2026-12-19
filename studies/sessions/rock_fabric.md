# Task brief

Rock fabric at 8 m: the fine structure of bare rock (part of iteration 9 of ITERATION_PLAN.md, brought forward).
Branch claude/m3-rock-fabric.

Why this exists. Three tries at North's fjord walls by rules (wandering furrows, comb lines, straight chutes with
cones) all leave the same fault: clean scratches on a smooth wall. A short run of our erosion kernel softens the
walls further. The 8 m ground under them is the 64 m ground made smooth, so it has no roughness between about 16
and 250 m. Real rock walls (Naeroyfjord, Aurland, Eidfjord, Milford Sound, Lofoten) are rough at every scale: blocky
ledges, buttresses, ribs, slabs, with gullies along the weak lines. The same lack shows on West's granite knob and
range faces. A fresh approach is wanted, not a fourth gully rule.

Build a general module (new file, for example sim/fabric.py, settings under their own block in config/) that adds
structure-controlled relief to an 8 m tile:
- For each rock unit, a fabric: bedding (strike, dip, bed thickness, hard and soft beds) for layered rock; two or
  three joint sets (direction, spacing, persistence) for massive rock; foliation for gneiss and schist. Take what
  the map's rock units and structure already give (look in the run files and config for dip and strike); propose
  the rest per rock type and say so.
- Relief from that fabric with sharp edges, not smooth noise: steps and ledges where beds or sheeting joints crop
  out, ribs and slots along steep joints, slabs between them. Weak lines gather the gullies; debris collects at
  the foot.
- Strength by exposure: full on steep bare rock, fading under soil, till and scree, none on flats and floors. Ice
  history matters: plucked lee sides are blocky, scoured stoss sides are smooth.
- It must be keyed to world position so overlapping tiles agree to the metre, cost minutes per tile, and leave
  summits, troughs, lakes and the coast where they are (say by how many metres it moves each).

Measure against real ground at 10 m or finer (Norway's 1 m and 10 m national models if you can reach them, USGS
3DEP, New Zealand's 8 m model or lidar; say the source and cell size, and say plainly if a source cannot be reached):
- the power spectrum of wall relief between 16 and 256 m, after removing the wall's mean plane: slope and level;
- sharpness: the share of wall cells (over 30 degrees) within 16 m of a slope break of more than 15 degrees (the
  North session measured real walls at 0.22 to 0.37 and ours at 0.22 with rules);
- the steepest 48 m of wall (real fjord walls 56 to 61 degrees; ours 50 to 51);
- ledge spacing and height by rock type.
Real places to collage (add your own): Naeroyfjord, Aurland, Eidfjord and Lofoten for gneiss and granite walls;
Milford and Doubtful Sound; Yosemite and Squamish for sheeted granite; the Torridon and Assynt sandstone tiers;
the Oregon Coast Range and Paparoa for layered greywacke faces.

Tiles: first North's fjord tile (x -80..-64, y -72..-56 on land `north`; the North session's ice-form steps live on
branch claude/m3-north, which you may merge to start from its ground, or start from the plain 8 m pass and say
which), with a 2 km close-up of one wall beside Naeroyfjord and Eidfjord at the same scale and colours. Second:
West's granite knob at (-81.8, -28.4) and a range face on the harbour tile.

Passes when the 2 km close-ups are hard to tell from the real walls by eye, and the three numbers sit inside the
real ranges.
