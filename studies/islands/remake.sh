#!/bin/bash
# Re-run the reef step on every island tile and remake the study's pictures (PROPOSAL). Needs the tiles in out/region/.
set -e
cd "$(dirname "$0")/../.."
P=studies/islands/pictures
for t in trail_high_k4 trail_atoll_v4 ring_lime_v4 middle kostati_east; do python3 -m sim.reef8 out/region/L1_$t.npz > /dev/null; done
python3 -m sim.bottle8 out/region/L1_kostati_east.npz --force > /dev/null
F=out/region/L1_trail_high_k4_reef8.npz
python3 -m studies.region.sidebyside out/planet/L0_64.npz $F $P/trail_64_vs_8.jpg "PROPOSAL high island:64.6,117.3,9" "PROPOSAL barrier-reef peak:69,109.5,7"
python3 -m studies.region.views out/planet/L0_64.npz $F $P/trail_oblique.jpg 61,69,112.5,121.5 225 "PROPOSAL - the trail's high island from the south-west"
python3 -m studies.islands.pictures map $P/trail_vs_real.jpg "ours beside real islands at one scale (20 km)" $F:"ours: high island + barrier peak (8 m)" out/islands/real/moorea.npz:"Moorea (OSM reef; no lagoon depths in the source)" out/islands/real/bora_bora.npz:"Bora Bora (OSM reef)" --box 56.6,76.6,105,125 --span 20
python3 -m studies.islands.pictures section $P/trail_section.jpg $F:"after the reef step" 61,121.5,70.5,104.5 out/region/L1_trail_high_k4.npz:"8 m regional pass"
F=out/region/L1_trail_atoll_v4_reef8.npz
python3 -m studies.islands.pictures map $P/atoll_8m.jpg "the atoll trail's big two-lobed atoll and its southern neighbour, before and after the reef step" out/region/L1_trail_atoll_v4.npz:"8 m regional pass" $F:"after the reef step" --box 71,83,78,100
python3 -m studies.region.sidebyside out/planet/L0_64.npz $F $P/atoll_64_vs_8.jpg "PROPOSAL big atoll:77.5,86.5,10" "PROPOSAL southern atoll:77,96.5,7"
python3 -m studies.region.views out/planet/L0_64.npz $F $P/atoll_oblique.jpg 73,82,92.5,99.5 200 "PROPOSAL - the southern atoll from the south"
python3 -m studies.islands.pictures section $P/atoll_section.jpg $F:"after the reef step" 72.5,96.5,82,96.5 out/region/L1_trail_atoll_v4.npz:"8 m regional pass"
F=out/region/L1_ring_lime_v4_reef8.npz
python3 -m studies.islands.pictures map $P/ring_8m.jpg "the outer ring's low limestone islands, before and after the reef step (blue hole at top centre)" out/region/L1_ring_lime_v4.npz:"8 m regional pass" $F:"after the reef step" --box 12,24,72,86
python3 -m studies.region.sidebyside out/planet/L0_64.npz $F $P/ring_64_vs_8.jpg "PROPOSAL outer ring:18,79,12"
python3 -m studies.islands.pictures section $P/ring_section.jpg $F:"after the reef step" 12,75,24,75 out/region/L1_ring_lime_v4.npz:"8 m regional pass"
F=out/region/L1_middle_reef8.npz
python3 -m studies.region.sidebyside out/planet/L0_64.npz $F $P/middle_64_vs_8.jpg "PROPOSAL middle island:-30.2,44.6,9"
python3 -m studies.islands.pictures map $P/middle_vs_real.jpg "the middle island beside Malta and Menorca's south at one scale (14 km)" $F:"ours: the middle island (8 m)" out/islands/real/malta.npz:"Malta (interior and south-west cliffs)" out/islands/real/menorca_south.npz:"Menorca's south (blue bands: gaps in the source)" --box -37.2,-23.2,37.6,51.6 --span 14
python3 -m studies.region.views out/planet/L0_64.npz $F $P/middle_oblique.jpg -34,-26.5,42,47.5 210 "PROPOSAL - the middle island from the south-south-west"
python3 -m studies.islands.pictures map $P/bottle_before_after.jpg "SWITCHED-OFF coast change (Nick has not ruled): a bottle harbour in the tied volcano's drowned crater, 8 m ground before the reef step" out/region/L1_kostati_east.npz:"before: crater open to the south-east" out/region/L1_kostati_east_bottle.npz:"after: tuff rim across the mouth, one gorge" --box 5.5,8.5,61.5,64.5
