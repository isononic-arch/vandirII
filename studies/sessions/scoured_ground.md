# Task: ice-scoured ground at 8 m (19 December 2026)

Read `studies/sessions/COMMON.md` first.

## The problem

North's high ground between its lakes was scraped by ice. In the real world such ground is knock-and-lochan: rounded
rock knobs 100 to 300 m across, each with its own shape, and hollows between them that hold small lakes with smooth
lobed shores. The Isle of Lewis, the edge of Hardangervidda and the Canadian Shield look like this. Ours is a smooth
sheet with a faint one-way streak.

Three tries by the rock fabric session failed, all built from joint planes (branch `claude/m3-rock-fabric`, commit
bf6c6c1, `studies/fabric/README.md`, section PARKED). Do not repeat them:
- blocks rising down-ice and breaking at a joint: a faint dashed grain;
- blocks with stoss ramps: a washboard;
- a knob field between three joint sets: straight grooves outlining every block.

## Yardsticks that exist (same branch, `measure.knobs`)

Relief under about 300 m with the local tilt removed, and closed tops per km2 in a 150 m window:
- Lewis (Scottish public lidar, 50 cm, at 8 m): 2.5 m and 8.4 tops per km2.
- Hardangervidda edge (Kartverket 1 m, at 8 m): 1.5 m and 1.9.
- Ours, ice forms only: 1.3 to 1.7 m and 2.1 to 2.6.
Lakes by North's plateau measure: Lewis 3.0 per km2 and 6.2 % of the ground; Hardangervidda 3.1 and 3.5 %.

Add a third and fourth real place before judging (Assynt in Sutherland; a piece of the Canadian Shield from HRDEM
1 m lidar, which the fabric session found reachable). Add two more measures: how smooth lake shores are (shore
length over the length of the same shore smoothed at 100 m), and how round the knobs are (long axis over short
axis, and its bearing against the ice flow).

## Fresh approaches to try (compare at least two; keep the one that reads real beside the real panels)

1. Process: rock strength varying in PATCHES 100 to 300 m across (not along planes), then a short ice-erosion run
   at 8 m that wears weak rock faster, smooths the up-ice side of each knob and plucks the down-ice side (ice flow
   bearing from the whole map's ice model), then North's lake code on the result.
2. Real detail as texture, as East's recipe C does for dry hills: the short-wave band (under about 300 m) of real
   scoured ground from several places, mixed so no one place can be recognised, turned to our ice flow bearing, laid
   on our own long-wave ground. See `sim/finetools.py` on branch `claude/m3-east`.

## Must hold

- It acts only on ground the ice covered, gentler than about 15 degrees, where rock is bare or under thin till. Walls
  over 28 degrees belong to the rock fabric; valley floors with thick fill stay smooth.
- Summits and trough floors move less than 2 m. No new sea. Lakes come only from North's own lake code.
- Everything is keyed to world coordinates. Two overlapping windows must agree exactly beyond North's 3.5 km halo.
- New module, one hook just before North's water step, off by default. Cost in minutes and GB per tile.

## Send the lead

- The base line (fingerprint SAME).
- The table of real yardsticks with the two new places.
- One 3 km panel of ours before and after beside Lewis, Hardangervidda and the two new places, same scale, colours
  and light, with an honest list of what a geologist would not believe.
