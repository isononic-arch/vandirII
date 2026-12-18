# World checklist: biomes, landforms, island kinds and shape features

A working list to review and tick off. Everything on it is a PROPOSAL until Nick confirms it.
Started 17 December 2026 from Nick's own lists and the ideas approved in the layout session.

**Reviewed 18 December 2026** against the whole-map run at 64 m (`out/planet/L0_64.npz`). Every open item now has a stage and a home in
`studies/layout/interest_plan.md` (the "plan" numbers below are its refs). A tick was changed only where the run shows the
item; the plan says how each was checked. Since the list was started: the strait at New Vanton is dropped (Nick, 18
December), the river ladder is done and confirmed, and the northern middle island is removed.

**How to read it**

- `[x]` the whole-map model makes it today (seen on a map or measured).
- `[ ]` not there yet. The note says how far it has got:
  - *in config, weak*: written into `config/planet.yaml`, but the run does not show it clearly.
  - *sketched*: drawn as a proposal in `studies/layout/`.
  - *later step*: too fine for the whole-map model; belongs to a later step of the brief (coasts and reefs, the 8 m
    regional stage, ground cover).
  - *no home*: wanted, but no place has been chosen.
- "Room" for a biome means the model's climate has land in the right temperature and rain range. No step assigns
  plant cover yet, so no biome is truly built.

---

## 1. Biomes

### Nick's list

- [x] **Jungle** (Amazon, Dominica). *Room: 525 km2 above 21 C with over 1.8 m of rain (South 448, the chain 39, Kostati 26), none on the four main lands. Plan 1.01.*
- [ ] **Swamp** (cypress bayou, Okefenokee). *Home: South's calm inner shore (about 45 km2 of low wet flat); also East's wet foreland shore, Colchis-like. Plan 1.02.*
- [ ] **Everglades-type mangrove forest** (Ten Thousand Islands). *Home: South's inner shore. Sketched; later step for the maze itself.*
- [ ] **Sand-dune desert** (Erg Chebbi). *No honest home: no big sand store in the dry country. Substitute: a coastal dune field on South-west's dry south-east. Plan 1.04.*
- [x] **Scrubby desert** (Great Basin, Monegros). *Room: 909 km2 of warm desert scrub, mostly East's basin.*
- [x] **Savanna** (Serengeti). *Room: 178 km2 (South's dry west end, Kostati's dry west, the outer ring); none on the main lands. Plan 1.06.*
- [x] **Steppe** (Kazakh steppe, Castile). *Room: 1,021 km2 of cold steppe.*
- [x] **Prairie** (tallgrass prairie, Hungarian puszta). *Room: 1,240 km2 of grass and open woodland.*
- [x] **Tundra** (Finnmark). *Room: 159 km2, on North.*
- [x] **Temperate forests, many kinds.** *Room: 1,950 km2. The kinds are not split yet.*
- [x] **Coniferous and boreal forests, many kinds.** *Room: 551 km2.*

### Added in review

- [x] **Temperate rainforest** (Olympic Peninsula). *Room: 997 km2, on West and North.*
- [ ] **Mediterranean scrub and woodland** (Provence, Andalusia). *Room now about 260 km2 (East 183, South-west 53). Dry summers are inferred from latitude: the model has no seasons. Plan 1.13.*
- [x] **Cloud and laurel forest** (Madeira). *Room: 273 km2, on South-west.*
- [x] **Subtropical forest.** *Room: 284 km2.*
- [ ] **Alpine zone**: meadows, treeline scrub, scree, snowfields. *Open ground above about 900 m on North (228 km2). East's crest (1,777 m) sits at its treeline; South-west's summit (1,859 m) is dry. Not mapped yet. Plan 1.16.*
- [ ] **An icefield** (Jostedalsbreen). *Checked: North's plateau at (-66.9, -66.4) is below -1 C with 1.7 m of rain over 13 km2, and north-western corries get 3.5 to 4.9 m. Home of a small icefield and cirque glaciers; not built. Plan 1.17.*
- [ ] **Moor, heath and blanket bog** (Scotland, Dartmoor). *Home: North's lee and fjell; blanket bog also on East's wet north cape. Not mapped. Plan 1.18.*
- [ ] **Tropical dry forest and cactus scrub** (dry side of a Caribbean island). *Home: dry west end of the big Kostati island, South's dry islands. Sketched.*
- [ ] **Reed delta** (Danube delta). *East has a delta in the config; later step.*
- [ ] **Salt marsh and tidal flats** (Wadden Sea). *Later step; tides are not modelled.*
- [ ] **Peat bog.** *Home proposed: raised bogs in North's lee hollows, tropical peat on South's swamp shore. Plan 1.22.*
- [ ] **Flooded grassland** (Okavango, Pantanal). *Home proposed: South's lowland floodplain; needs a wet and dry season. Plan 1.23.*
- [ ] **Salt flats and a salt lake** (Bonneville, Lake Enriquillo). *South-west's two lakes (5.5 and 2.4 km2) lie in 0.23 m of rain, so they can only be a salt lake with flats; Kostati's sunk valley is the second home. East's basin drains to the sea, so no salt pan there. Plan 1.24.*
- [ ] **Fog-desert coast**, dunes running into the sea (Namib). *No honest home unless a cold current is added; proposed on South-west's south-west coast (a question for Nick). Plan 1.25.*
- [ ] **Volcanic barrens**, lava and ash plains (Lanzarote, Iceland). *South-west's young lava field is in the config; not mapped as cover, and the rock raster shows it as sea-floor rock. Plan 1.26.*

### Underwater

- [x] **Coral reef and lagoon.** *The reef step grows them; seen round the big Kostati island.*
- [ ] **Kelp forest** (cold west coasts). *Later step.*
- [ ] **Seagrass meadows** (warm shallows). *Later step.*

### Fun extras

- [ ] Redwood groves (California). *Home proposed: East's foreland valleys under the alps (13 C, 2 m of rain, 41 to 44 N). Plan 1.30.*
- [ ] Baobab savanna (Madagascar). *Home proposed: South's dry west end. Plan 1.31.*
- [ ] Bamboo forest. *Home proposed: South's river valleys, Kostati's wet core. Plan 1.32.*
- [ ] Autumn-colour hardwoods (New England). *Home: temperate forest on West or East. Ground-cover step.*
- [ ] Cypress bayou (Louisiana). *Home: South's swamp.*
- [ ] Open oak parkland (Spanish dehesa). *Home: East. Ground-cover step.*

### Transition zones (each wants 1 to 3 km of width)

- [ ] Forest-steppe parkland
- [ ] Treeline scrub (krummholz)
- [ ] Forest-tundra
- [ ] Savanna-forest mosaic
- [ ] Mangrove to marsh to pine flatwoods
- [ ] Desert grassland

---

## 2. Landforms

### Coasts

- [x] **Fjords** (western Norway). *North.*
- [x] **Skerry coast on a wave-cut rock shelf** (Norway's strandflat). *North: 163 islets within 5 km.*
- [ ] **Drowned river mouths, rias** (Galicia, Brittany). *In config for West's south, weak: the coast came out smooth. Option W2.*
- [x] **Finger peninsulas** (Kerry and Cork). *W2's third drawing stands on the run (a knob, a peninsula along the coast, a bent arm).*
- [ ] **Sharp coastal cliffs** (Moher, Etretat). *Scarce at 64 m: shore steeper than 30 degrees is 40% on North, 8% on West and East, 1% on South-west. The 8 m coast step. Plan 2.05.*
- [x] **Wall coast, mountains straight into the sea** (Mallorca's north, Na Pali). *Big Kostati island's ocean side.*
- [ ] **Jagged rocky shore with stacks and arches** (Olympic coast). *Later step.*
- [ ] **Soft sand beaches.** *Later step.*
- [ ] **Cold driftwood beaches under headlands** (Oregon, the Pacific Northwest). *Home: West's west coast. Later step.*
- [ ] **Black-sand beaches** (Iceland, Hawaii). *Home: South-west. Later step.*
- [ ] **Karst coast with limestone inlets** (Marseille's calanques, Algarve). *East's limestone south is in the config; inlets are a later step.*
- [ ] **Barrier islands with lagoons** (Rockaway, Outer Banks, Venice's Lido). *The model builds none. Option E2 and New Vanton. Later step.*
- [ ] **Hooked spits** (Cape Cod, Dungeness, Farewell Spit). *Options E7, W4, N2. Later step.*
- [ ] **A tidal island** (Mont-Saint-Michel). *Home proposed: East's north estuary mouth; tides are not modelled. Plan 2.14.*
- [ ] **Sand neck tying an island to the shore, a tombolo** (Tahiti, Chesil). *Big Kostati island: the neck came out as land.* 
- [ ] **Dune coast** (Dune du Pilat). *Homes proposed: East's foreland coast on the inner sea, South-west's dry south-east. Plan 2.16.*
- [ ] **Tidal flats** (Wadden Sea). *Later step.*
- [ ] **Basalt columns** (Giant's Causeway). *Homes: North's lee basalt by the sea, and South-west's north-west cliffs. Later step. Plan 2.18.*
- [x] **Long thin islands of drowned folds** (Dalmatia). *E3: four islands of 0.7 to 5.6 km2 on the run.*
- [ ] **Tower-karst bay** (Ha Long, Palau). *Island kind H. Sketched.*
- [x] **Flooded caldera** (Santorini). *Island kind Q: a crescent of 6 km2 round a flooded centre on the run.*
- [x] **Drowned crater harbour** (Akaroa on Banks Peninsula). *Big Kostati island's old volcano.*
- [ ] **Drumlin-island bay** (Boston Harbor). *No longer New Vanton's (its harbour is a drowned valley). Home proposed: North's tail bay, weak rock 7 to 21 m deep. Plan 2.23.*
- [ ] **Mangrove maze** (Ten Thousand Islands). *Home: South. Later step.*
- [ ] **Funnel estuary** (Thames, Gironde). *In config for East, weak. Option E4.*
- [ ] **River delta** (Ebro, Po, Camargue). *East's south river (39 m) ends on the old delta plain at (12, 17); South's inner shore. Plan 2.26.*
- [x] **A long rift gulf** (Gulf of California, Gulf of Corinth). *E1 stands on the run.*
- [ ] **Round bay behind a narrow mouth** (Guanabara at Rio, Cienfuegos). *Option E5. Tried on the big Kostati island: came out an open cove.*
- [x] **Sheltered roadstead behind a hooked rock cape** (Pollenca behind Cap Formentor). *Big Kostati island.*
- [x] **Giant collapse bay under high cliffs** (El Golfo on El Hierro). *S2 stands on the run; the cliffs come at 8 m.*
- [x] **A fault strait between two lands** (Cook Strait, the Great Glen). *Between North and West.*
- [ ] **A sheltered maze of islands and sounds** (San Juan Islands, Chiloe). *In config as "Puget Sound", weak: straight coast. Option W3.*
- [ ] **A wall of jagged offshore islands** (Lofoten). *Option N1. Sketched.*
- [ ] **A sound cutting through a low land** (Limfjord). *Option N2. Sketched.*

### Mountains

- [x] **A young alpine chain** (western Alps). *East's west, to 1,664 m.*
- [x] **A coastal range** (Vancouver Island, Olympics). *West, to 1,478 m.*
- [x] **A high rolling plateau of old rock** (Hardangervidda). *North's fjell.*
- [ ] **Long even ridges with water gaps** (Appalachians). *Not felt: every range has the same branching texture.*
- [ ] **Rounded forested old summits** (Smokies, Vosges). *East's rim range is in the config; texture not distinct.*
- [ ] **A lake-dotted old dome** (Adirondacks). *Home proposed: North's fjell (East's massif was not under ice). Plan 2.40.*
- [ ] **Rock towers** (Dolomites). *No honest alpine home (East's alpine limestone stands to only 442 m). Substitute: tropical pinnacles on South's limestone spine. Plan 2.41.*
- [ ] **Granite walls** (Yosemite). *Later step.*
- [ ] **Hanging valleys with high falls** (Lauterbrunnen). *Ice carving exists; not checked.*
- [x] **A mountain front rising straight from a plain** (Tetons). *East's alps rise from a 13 to 59 m foreland to 1,393 m within 3 km.*
- [x] **A great shield volcano with a summit caldera** (Madeira, La Palma). *South-west, 1,866 m.*
- [x] **Old, deeply cut volcano** (Anaga on Tenerife). *South-west's north-west shield.*
- [x] **A lone cone volcano** (Rainier, Fuji). *Island kind V on the chain (446 m) and the trail's live cone; none on a main land, which honestly has none.*
- [ ] **A crater lake** (Crater Lake, Sete Cidades). *Checked: South-west's two lakes are closed lakes on dry tuff, not craters. Homes proposed: South-west's wet old caldera, a maar in East's graben. Plan 2.48.*
- [ ] **Small volcanic cones in a rift** (Chaine des Puys). *In config on East but absent on the run (the graben floor reads 69 to 78 m at the vents). Build at 8 m. Plan 2.49.*
- [ ] **Table mountains** (tepuis, Table Mountain). *Home: East's basalt mesa (29 km2, to 1,296 m). Plan 2.50.*
- [ ] **Granite tors on moorland** (Dartmoor). *Later step.*

### Rock country

- [ ] **Chalk scarps and vales** (Paris Basin, the Weald). *In config on East; not checked on the map.*
- [ ] **Limestone plateau cut by gorges** (the Causses, Verdon). *In config on East; not checked.*
- [ ] **Mesas and badlands** (Bardenas Reales, Dakota Badlands). *In config on East; not checked.*
- [ ] **Canyonlands with entrenched bends** (Grand Canyon, Goosenecks). *Home proposed: East's rising basin sandstone. Plan 2.55.*
- [ ] **Slot canyons, arches and hoodoos** (Zion, Bryce). *Later step.*
- [ ] **Pillar forests** (Zhangjiajie, Meteora). *Home proposed: East's basin sandstone buttes (to 433 m). Plan 2.57.*
- [ ] **Fairy chimneys** (Cappadocia). *Home proposed: South-west's dry tuff flank (153 km2 at 0.24 m of rain). Plan 2.58.*
- [ ] **Cockpit and tower karst** (Jamaica, Guilin). *Big Kostati island has the limestone tableland; cockpits are a later step.*
- [ ] **Sinkhole wells and blue holes** (Yucatan, Andros). *Island kinds L and A. Sketched.*
- [ ] **Travertine lake stairs** (Plitvice). *Home proposed: East's wet alpine limestone front. Plan 2.61.*
- [ ] **Basalt plateau with big falls** (Iceland). *Home proposed: South-west's wet north-west. Plan 2.62.*
- [ ] **Megaflood scablands** (eastern Washington). *Home proposed: one outburst gorge in North's lee. Plan 2.63.*
- [ ] **Geysers and hot-spring terraces** (Yellowstone). *Homes proposed: the chain's rain island, East's graben. Plan 2.64.*
- [ ] **One meteor crater.** *No cause chooses a place; proposed on East's dry causse if Nick wants one. Plan 2.65.*

### Water

- [x] **Life-size rivers, creek to 300 m trunk.** *Done: the ladder of 18 December, confirmed by Nick (98, 90 and 69 m at the top). Small rivers, braids and deltas come at 8 m.*
- [x] **Finger lakes and a lake district** (Lake District, Finger Lakes). *North: four lakes of 3 to 6.5 km2 and 3 to 9 km long, plus about 40 small ones (28 km2).*
- [ ] **A great foot-of-the-range lake** (Geneva, Garda). *Home proposed: the foot of East's north alps, where small ice-dug lakes already stand. Plan 2.68.*
- [ ] **Kettle ponds** (Cape Cod). *Homes proposed: North's lee, West's lee. Plan 2.69.*
- [ ] **Braided gravel rivers** (Canterbury, Tagliamento). *Later step.*
- [ ] **Oxbow floodplains.** *Later step.*
- [ ] **An inland delta** (Okavango). *No honest home (no closed basin with a big river). Substitute: a river fan and marsh in East's graben. Plan 2.72.*
- [ ] **Three kinds of great waterfall** (Iguazu, Niagara, Yosemite). *Homes proposed: North's hanging valleys, East's scarp, South-west's sea cliffs. Plan 2.73.*
- [ ] **A river gorge through a range** (Columbia Gorge). *Checked: no river crosses a range. Substitute: a water gap through East's scarpland ridges. Plan 2.74.*
- [ ] **River islands** (Roosevelt Island). *Later step: two cells wide at whole-map detail.*
- [x] **A long river that runs along a range** (the Po). *East's trunk: 53 km, 98 m at the mouth, 5 to 10 km east of the alps' crest.*

### Dry country

- [ ] **A dune sea** (Erg Chebbi). *No honest home; see sand-dune desert above.*
- [ ] **Dunes against mountains** (Great Sand Dunes). *No honest home at full size; small dunes banked on South-west's young lava. Plan 2.78.*
- [ ] **White gypsum dunes** (White Sands). *Home proposed: a gypsum lunette on the downwind shore of South-west's salt lake. Plan 2.79.*
- [ ] **Alluvial fans and salt pans** (Death Valley). *Home: East's dry basin. Not checked.*
- [ ] **Oases.** *Home proposed: springs on South-west's dry flank where lava meets the old basement. Plan 2.81.*

---

## 3. Island kinds (the Kostati chain, the outer ring, the atoll trail)

Each kind is one line in `studies/layout/double_ring/layout.yaml`. Built in the model on 18 December as PROPOSALS (whole-map run at 128 m; see the three `*_notes.md` files in `studies/layout/double_ring/`). A tick means the kind stands on the map; "in part" says what is still missing.

| done | code | kind | what makes it its own | real reference |
|---|---|---|---|---|
| [x] | K | sand keys on a shallow bank (built: chain: a 45 km2 bank; keys only as strips of windward rim (in part)) | bare sand, turtle grass, no hills | Florida Keys, Exuma cays |
| [x] | F | flat coral island with salt pans (built: chain and outer ring) | salt ponds, flamingos, scrub | Bonaire, Anegada |
| [x] | L | low limestone island (built: chain and outer ring; creeks and blue holes wait for a finer level) | blue holes, tidal creeks, pine barrens | Andros |
| [x] | A | atoll with a blue hole (built: outer ring and trail; no blue hole, shallow lagoon (in part)) | ring reef, one deep round hole | Lighthouse Reef |
| [x] | M | the big island | wall range, hooked cape, harbour bay, sunk valley, tied volcano | a collage; see the double-ring README |
| [x] | D | drowned range (built: chain and outer ring) | steep green islands, deep channels between | Virgin Islands |
| [x] | O | old worn volcano with a coral rim (built: chain) | low hills, scalloped bays, 365 beaches | Antigua |
| [x] | U | lone raised-reef island (built: outer ring, two; terraces do not show at 128 m (in part)) | coral terraces stepping up like stairs | Barbados |
| [x] | B | butterfly island (built: chain) | a volcano half and a limestone half joined by a channel | Guadeloupe |
| [x] | R | rainforest island of several volcanoes (built: chain, 29 km2) | boiling lake, sharp twin peaks | Dominica, St Lucia |
| [x] | V | single young cone (built: chain) | one steep cone, cloud cap, no harbour | Saba, Nevis |
| [ ] | C | drowned-crater harbour (built as an open cove only; the enclosed harbour waits for a finer level) | a town round a flooded crater | St George's, Grenada |
| [x] | G | string of islets (built: chain tail and outer ring) | dozens of rocks and cays on one bank | Grenadines |
| [x] | S | rock pinnacle or undersea volcano (built: chain; undersea volcano on the trail) | a lone spire, a shoal that steams | Kick-'em-Jenny, Redonda |
| [x] | Q | broken caldera ring (built: chain) | cliffs round a sea-filled crater | Santorini |
| [x] | E | lonely sand islet on a drowned ridge (built: chain) | one bar of sand, sea birds | Isla Aves |
| [ ] | H | drowned tower karst (not built: the towers are smaller than a 128 m cell) | hundreds of jungle-capped rock towers | Ha Long Bay, Palau's Rock Islands |
| [x] | W | long outer-wall island (built: outer ring, three; lagoon shores came out smooth (in part)) | low, forested, surf on one side | Siberut, Nias |
| [ ] | X | dry cactus islands (home: the outer ring's dry islets at (32, 38), 0.22 m of rain; plan 3.X) | cactus, goats, divi-divi trees | Aruba, Bonaire, Curacao |
| [x] | T | shelf island cut off from the mainland (East's south island, 44 km2, on the shelf) | a piece of the mainland's range | Trinidad |

More kinds raised earlier, not yet placed:

- [ ] Granite boulder islets (Seychelles)
- [x] A peak inside a reef lagoon (Bora Bora). *Atoll trail, built 18 December.*

### The atoll trail (a hotspot track that fades out)

- [x] 1 undersea volcano (Loihi)
- [x] 2 live cone (Kilauea, Piton de la Fournaise)
- [x] 3 high island (Tahiti, Kauai)
- [x] 4 barrier-reef island (Bora Bora)
- [x] 5 atolls, shrinking northward (Tuamotus, Midway)
- [x] 6 drowned banks (the Emperor seamounts)

### The other southern pieces

- [x] **South**, the big outer-ring island of about 730 km2 (623 km2 on the 18 December whole-map run at 64 m): swamp and mangrove on the calm side, cloud-forest spine, steep ocean side (Seram, Siberut). *Built 18 December: 746 km2, peak about 1,320 m. Its ria filled with mud and waits for a finer level; its lowland is seasonal forest, not jungle, in the model's rain.*
- [x] **Outer ring** of long non-volcanic islands tied by barrier reef (Sumatra's outer islands, Banda outer arc). *Built 18 December: ten islands or groups, about 155 km2 (142 km2 on the 64 m run).*
- [x] **Two middle islands** of about 20 and 12 km2, old granite, big enough for a small culture each (Corsica and Sardinia in small; Menorca to Skye at lore scale). *Built 18 December at about 25 and 12.5 km2: a winged lava island in the north (Skye, Faroes) and a low limestone island round a bay in the south (Menorca, Malta). Not granite as first written. Since 18 December only one: Nick had the northern middle island removed; the southern limestone island stands (18 km2 and an islet).*
- [x] **New Vincentia**, a small old volcanic island in two pieces (St Kitts and Nevis). *Off West.*
- [x] **A small old island beside the big shield** (Porto Santo beside Madeira). *Off South-west.*
- [x] **A limestone island off the south coast** (Menorca). *Off East.*

---

## 4. Outer shapes of the four main lands

Options from `studies/layout/outer_shapes/`. Nick, 17 December: build all of them.

Built on 17 December as a PROPOSAL and proved on region runs (pictures and numbers in `studies/layout/outer_shapes/README.md`). `[x]` = it shows on the map. They also sit together on a whole-map run.

- [x] **E1** long rift gulf making East's east range a peninsula (Gulf of California, Gulf of Corinth). *The old delta plain on the south coast is gone: the river now ends at the gulf's head. Nick, 17 December: keep it.*
- [ ] **E2** lagoon coast with sand-bar islands and a delta (Venice's Lido, Po delta, Curonian Spit). *Not built: coast step.*
- [x] **E3** long thin islands off East's south-west (Dalmatia). *Four islands, small to large.*
- [ ] **E4** funnel estuary, chalk island, shingle spit on East's north (Thames, Isle of Wight, Spurn Head). *Chalk island yes; estuary only a notch; spit is for the coast step.*
- [ ] **E5** round bay behind a narrow mouth, granite dome islets (Guanabara Bay). *An open bight and two islets; not a bottle. Plan: drop, try Kostati's harbour instead (a question for Nick).*
- [x] **E6** three limestone fingers on East's south-east (Halkidiki, the Mani). *Two fingers and an island.*
- [ ] **E7** hooked sand cape on East's north-east (Farewell Spit, Hel). *Not built: coast step.*
- [ ] **S1** a waist between South-west's two volcanoes (Maui). *Weak: a small bay only. No honest cause (the shields' lavas overlap); plan recommends dropping it.*
- [x] **S2** one giant collapse bay (El Golfo on El Hierro, Orotava on Tenerife)
- [ ] **S3** lava islets and a crescent crater (La Graciosa, Molokini). *Not built: the islets came out as sand bars or shoals, and the crescent is too small for this level.*
- [ ] **W1** New Vanton's low basin, strait to the inner sea, offshore islands (Boston Basin, East River, Halifax). *The strait is dropped (Nick, 18 December: "Not still wanted"): the harbour stays a drowned valley that ends in its basin. The 20 m harbour rebuild is still owed.*
- [x] **W2** finger peninsulas and drowned valleys on West's south-west (Kerry, Galicia). *Third drawing, 18 December, after Nick's "too uniform": a knob, a peninsula lying along the coast with a firth behind it, a bent arm, offshore rocks (Cape Ann, Kintyre, Long Island's forks, Firth of Clyde, Cape Cod, Ushant).*
- [ ] **W3** maze of islands on West's sheltered east (San Juan Islands, Chiloe). *Three to five big islands and a bay. Nick: the small ones come when West is run on its own at the finer level.*
- [ ] **W4** hooked sand spit in West's north bay (Dungeness Spit). *Not built: coast step.*
- [x] **N1** wall of jagged islands off North's west (Lofoten). *Four islands.*
- [ ] **N2** sound through North's low tail, sand hook at its tip (Limfjord, Skagen). *A bay about 9 km long into the tail, not a through-sound. Hook: coast step.*

---

## 5. The whole map seen from orbit

- [x] **Limbs**: peninsulas off peninsulas (Iberia, Italy, Jutland). *E1, E6 and W2 stand on the run.*
- [x] **A size ladder** of islands: big, middle, small, swarms. *On the 64 m run: 3,334 / 1,203 / 1,124 / 1,031 / 575 (South) / 94 / 44 / 33 / 31 / 27 / 26 km2 and a long tail.*
- [x] **An enclosed sea with narrow gates** (Mediterranean, Adriatic). *The double ring encloses the southern sea on the run.*
- [ ] **Different textures from orbit**: striped fold ridges, lake-speckled old rock, pocked limestone, rippled dunes, dotted volcanic fields. *One texture today.*
- [ ] **Lakes** (Geneva, the lochs, Finnish lakeland). *Reviewed: 1,163 lakes, 44 km2 (North 28). Lochs yes; a Geneva-type lake is planned (plan 2.68).*
- [ ] **A quiet, flat coast with barrier islands and drowned estuaries** (Carolinas, Chesapeake). *Option E2.*
- [x] **Ranges that dive under a strait and come up as islands** (Italy into Sicily). *E3 and N1 stand on the run.*
- [ ] **A lopsided arrangement**: one dominant land, satellites, a near-touching strait, one empty ocean. *East dominates; the rest is fairly even.*
- [x] **Land in the hot third of the map.** *South (623 km2), the rings and the chain stand on the run.*
- [ ] **Coasts as rough as real ones.** *Measured: North 3.3, West 1.5, East 1.4, South-west 1.3 (real islands run about 1.5 to 5).*
- [ ] **Small islands off every shore.** *North 163, East 19, West 10, South-west 2 within 5 km.*
- [ ] **Tectonics that hold together.** *The west-coast trench is not drawn (18 December). Still open: the southern ring should end in sideways faults.*

---

## 6. Places to settle

- [ ] **New Vanton**: a peninsula of about 4 km2, harbour, narrows, islands, flat ground that does not run into the mountains (Boston, New York, Halifax, Vancouver). *No strait (Nick, 18 December); the 20 m harbour rebuild is still owed.*
- [ ] **Rivsloekr**: a sheltered upper valley behind New Vanton's range. *Lore pin in the brief; not checked on the map.*
- [x] **A deep sheltered roadstead** (Pollenca). *Big Kostati island.*
- [ ] **A bottle harbour** (Cienfuegos, Santiago de Cuba). *Tried; came out an open cove.*
- [ ] **A crater-harbour town site** (St George's). *Island kind C.*
- [ ] **A map that scores every coast** for shelter, depth, flat ground and fresh water, best and worst. *Not started.*
- [ ] **Routes**: mountain passes, river gaps, fords, portages. *Not started.*

---

## 7. What makes it feel real

- [ ] **Rock sets the colour**: white chalk, red sandstone, black basalt, pink granite. *Rock units exist; block palettes are a later step.*
- [ ] **Different waters**: milky glacial rivers, tea-coloured swamp, clear limestone springs, turquoise lagoons, muddy deltas.
- [ ] **Visible history**: raised beaches, river terraces, the line where the ice stopped, old volcano stumps.
- [ ] **Forests with a past**: avalanche tracks, regrowing burns, storm-flattened patches, old growth beside young.
- [ ] **Slope effects**: sunny and shaded sides differ, trees lean with the wind, fog belts sit at one height.
- [ ] **One consistent swell and wind**: spits all point the same way, cliffs on the exposed side, flats in the lee.
- [ ] **Tides**: big on the open ocean coast, almost none in the enclosed seas. *Not modelled.*
- [ ] **Ocean currents**: a cold current for a fog coast, warm water for reefs. *Not modelled.*
- [ ] **Ordinary country between showpieces**, with something small on every walk: a spring, an outcrop, a pond.
- [ ] **Landmarks** you can steer by: a lone cone, a distinctive cape.
- [ ] **Old mountains that look old**: low, rounded, long-ridged, against the sharp young chain.
- [x] **Loose sediment only where it belongs.** *Fixed: on ground above 500 m steeper than 30 degrees the median is 0 m and 0.3% carry over 3 m (18 December run).*
