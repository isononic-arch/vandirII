"""Every checklist item with the stage that builds it and its proposed homes on the map. PROPOSAL.

One row per item of `studies/layout/world_checklist.md`, in its order. `build.py` reads this, looks up what the 64 m
whole-map run holds at each home and writes the tables of `studies/layout/interest_plan.md` and the pin maps.

Fields of I(...):
    ref      checklist section and number, e.g. "1.12"
    name     the checklist's own words, shortened
    was      the tick in the checklist before this review ("x" or " ")
    now      the tick after it ("x" only where verified on the raster or a map; how is in `check`)
    stage    stage codes, first one builds it (see STAGES)
    homes    [(x_km, y_km, label), ...] world km, x east, y south
    why      the cause that puts it there (rock, climate, ice history, exposure)
    size     its size at our scale
    real     two or three real analogues with their real size (the collage)
    needs    what it needs from other stages
    test     how we know it is done
    check    for ticks: how it was verified on today's run (64 m, out/planet/L0_64.npz)
    flag     what must go to Nick (adds land, moves a coast, changes the simulation, or no honest home)
"""

STAGES = {
    "64": "already in the 64 m whole-map run",
    "LAY": "a layout change in a builder under studies/layout/ (FLAG)",
    "SIM": "an addition to the 64 m simulation (FLAG; no layout change)",
    "R1": "8 m: erosion detail (valley shapes, hillslopes, rock-driven relief)",
    "R2": "8 m: ice forms (cirques, troughs, moraines, drumlins, kettles, raised shores)",
    "R3": "8 m: rivers and lakes (small rivers, braids, deltas, oxbows, islands, springs, falls)",
    "R4": "8 m: coasts and tides (cliffs, beaches, spits, barriers, flats, marsh, mangrove, reef detail)",
    "R5": "8 m: rock-specific detail (karst, chalk, columnar basalt, tuff, granite, cones)",
    "R6": "8 m: soil and surface (soil depth, scree, peat, sand, salt, lava age)",
    "R7": "8 m: vegetation communities and their gradients",
    "R8": "8 m: snow and ice today",
    "T": "1 m tile stage (block palettes, stacks, arches, tors, hoodoos, trees)",
    "L": "lore only",
}

ITEMS = []


def I(ref, name, was, now, stage, homes, why="", size="", real="", needs="", test="", check="", flag=""):
    ITEMS.append(dict(ref=ref, name=name, was=was, now=now, stage=stage, homes=homes, why=why, size=size, real=real,
                      needs=needs, test=test, check=check, flag=flag))


# ----------------------------------------------------------------------------------------------------------------
# 1. Biomes
# ----------------------------------------------------------------------------------------------------------------
I("1.01", "Jungle", " ", "x", "R7 R6",
  [(-66.3, 96.0, "South's lowland and north slopes"), (-79.0, 91.0, "South's wet limestone north-west"),
   (-43.0, 61.8, "the chain's rain island"), (64.5, 117.5, "the trail's high island")],
  why="Hot (21 to 25 C) and wet (1.8 to 6.4 m): the trade wind rises over South's spine and the chain's volcanoes",
  size="about 525 km2 with room (South 448)", real="Seram's lowland forest; Dominica; Puerto Princesa's karst forest",
  needs="soil depth and river corridors (R6, R3)", test="canopy height 30 to 45 m, at least three canopy species and palms; "
  "no straight edge where the rain falls below 1.8 m", check="room measured: 525 km2 with T > 21 C and rain > 1.8 m")
I("1.02", "Swamp (cypress bayou)", " ", " ", "R7 R3 R6",
  [(-58.0, 93.0, "South's swamp shore"), (-66.0, 95.0, "South's back-swamp"), (1.0, -12.0, "East's wet foreland shore")],
  why="Flat ground under 5 m with rain above 1.8 m: water stands. Hot on South (freshwater swamp forest), "
  "warm-temperate on East's inner-sea shore (13 C, 2.2 m)",
  size="South about 45 km2 of low wet flat; East's foreland about 36 km2", real="Seram's sago swamps; Georgia's Colchis "
  "lowland (alder and wingnut swamp); Atchafalaya cypress (bald cypress grows at 13 to 21 C)",
  needs="river levels and lakes (R3), peat and clay (R6)", test="water table within 0.5 m of the surface over the mapped "
  "swamp; trees standing in water along at least 3 km of channel")
I("1.03", "Everglades-type mangrove forest", " ", " ", "R4 R7",
  [(-55.0, 89.5, "South's swamp bay"), (3.0, 62.0, "Kostati's neck"), (19.4, 77.5, "outer ring's low limestone island")],
  why="Warm sea above 20 C, calm water behind the outer ring, mud and tidal creeks", size="South's bay about 15 km of shore",
  real="Ten Thousand Islands; Andros' west side; Seram Bay", needs="tide range and wave exposure (R4)",
  test="mangrove only between mean sea level and high tide, only where waves are under 0.5 m")
I("1.04", "Sand-dune desert (erg)", " ", " ", "R6",
  [(-57.0, 35.0, "SUBSTITUTE: South-west's dry south-east coast dunes")],
  why="No honest erg: the driest ground (735 km2 under 0.35 m at T > 14 C) is broken volcanic and folded ground with no "
  "big sand store. A coastal dune field fed by beach sand is the honest substitute",
  size="substitute: 4 to 8 km2 of dunes", real="Maspalomas (4 km2, Gran Canaria); Corralejo (26 km2, Fuerteventura)",
  needs="beach sand and wind (R4)", test="dunes only downwind of a sand beach; crest spacing 50 to 150 m",
  flag="no honest home for an erg; offer the coastal dune field instead")
I("1.05", "Scrubby desert", "x", "x", "R7 R6",
  [(-62.0, 32.0, "South-west's dry south-east flank"), (50.0, 16.0, "East's dry south peninsula")],
  why="Rain 0.22 to 0.35 m at 14 to 18 C in the lee of the shield and of East's ranges",
  size="735 km2 of hot dry ground", real="Monegros; Lanzarote's interior; Almeria's Cabo de Gata",
  test="cover under 30%, shrubs 0.5 to 1.5 m", check="room measured: 735 km2 at rain < 0.35 m, T > 14 C (East 325, South-west 376)")
I("1.06", "Savanna", " ", "x", "R7",
  [(-85.7, 86.9, "South's dry west end"), (-11.7, 69.1, "Kostati's dry west"), (1.0, 92.2, "outer ring's long island")],
  why="Hot (above 20 C) with 0.4 to 1.3 m of rain, in the lee of South's spine and Kostati's range",
  size="about 180 km2 with room", real="Sumba and Timor (Banda arc savanna); the Kimberley", needs="fire history (R7)",
  test="grass cover above 60% with scattered trees 5 to 15 m", check="room measured: 178 km2 (South 71, outer ring 59, Kostati 24)")
I("1.07", "Steppe", "x", "x", "R7",
  [(35.0, -6.0, "East's dry basin east"), (-74.0, 16.0, "South-west's high dry summit ground")],
  why="Rain under 0.45 m below 14 C: East's basin in the lee of the alps; the shield top above the cloud",
  size="1,247 km2 of cold dry ground", real="Castile's paramera; the Kazakh steppe; Teide's Canadas (high dry ground)",
  check="room measured: 1,247 km2 at rain < 0.45 m, T < 14 C (East 811, South-west 280, West 139)")
I("1.08", "Prairie", "x", "x", "R7", [(24.0, -11.0, "East's basin core"), (-55.0, -25.0, "West's lee lowland")],
  why="0.5 to 0.9 m of rain on soft shale lowland", real="the Hungarian puszta; Palouse", check="room in the checklist; East's basin "
  "core reads 0.87 m and West's lee 0.49 m on today's run")
I("1.09", "Tundra", "x", "x", "R7 R8", [(-63.5, -63.0, "North's fjell")],
  why="Above about 900 m on North the mean is below 2.5 C", size="228 km2", real="Finnmark; Hardangervidda's top",
  check="measured: 228 km2 below 2.5 C, all on North; the largest patch 175 km2 at (-63.5,-63.0)")
I("1.10", "Temperate forests, many kinds", "x", "x", "R7",
  [(35.0, -33.0, "East's wet north (beech-oak)"), (13.0, -8.0, "East's alps lee foot (chestnut-oak)"), (-55.0, -14.0, "West's gneiss south (oak-pine)")],
  why="The kinds split by rain and warmth: beech where wet and cool, chestnut and oak warmer, pine on dry poor rock",
  real="the Vosges; Galicia; the Ardennes", needs="soil (R6)", test="at least four forest kinds on the vegetation map, "
  "each over 50 km2", check="room in the checklist; kinds not split yet")
I("1.11", "Coniferous and boreal forests", "x", "x", "R7", [(-48.0, -58.0, "North's lee"), (-61.4, -60.0, "North's upper slopes")],
  why="North's lee at 3 to 7 C", real="Trondelag spruce; Finnish taiga", check="room in the checklist")
I("1.12", "Temperate rainforest", "x", "x", "R7",
  [(-84.0, -22.0, "West's windward coast"), (-75.0, -57.0, "North's south-west fjords"), (3.0, -15.0, "East's alps west slopes")],
  why="Rain above 2 m at 5 to 13 C on every windward slope of the westerlies",
  size="about 850 km2 by rain > 2 m, 5 to 13 C", real="Olympic Peninsula; Fiordland; the Pontic forests of Colchis",
  check="measured: 854 km2 (East 439, North 178, West 113, South-west 115)")
I("1.13", "Mediterranean scrub and woodland", " ", " ", "R7 SIM",
  [(44.3, -0.8, "East's massif south slopes"), (12.2, 9.4, "East's alps south lee"), (-56.9, 14.6, "South-west's north-east"),
   (-9.0, 21.0, "East's Dalmatian islands")],
  why="32 to 43 N with 0.35 to 0.9 m: summer drought under the subtropical high. The model has no season, so dry summers "
  "are inferred from latitude",
  size="about 260 km2 with room (East 183)", real="Provence (0.6 m); the Algarve; Mallorca's lowland",
  needs="a dry-summer index from the climate detail (SIM or module B)", test="evergreen oak and pine with maquis; "
  "summer-dry index above 0.6 where it is placed", check="room measured: 262 km2 (was 80)",
  flag="the 64 m climate has no seasons: a dry-summer index is needed")
I("1.14", "Cloud and laurel forest", "x", "x", "R7", [(-82.0, 10.0, "South-west's wet north-west slopes")],
  why="Trade cloud on the wet north-west of the shield, 600 to 1,400 m", size="117 km2 by the band rule (273 by the old rule)",
  real="Madeira's laurisilva; Anaga on Tenerife", check="room measured: 85 km2 on South-west at 600 to 1,400 m with rain > 1.5 m")
I("1.15", "Subtropical forest", "x", "x", "R7", [(-88.0, 5.0, "South-west's low north-west"), (-34.0, 66.0, "the chain's butterfly island")],
  why="16 to 20 C with rain above 1 m", check="room in the checklist")
I("1.16", "Alpine zone", " ", " ", "R7 R8 R6",
  [(-63.5, -63.0, "North's fjell"), (8.0, 3.0, "East's alps crest"), (-69.5, 17.2, "South-west's summit")],
  why="North: above the treeline (about 900 m). East's crest at 1,639 to 1,777 m is 4.8 C, right at a 41 N treeline, so "
  "only crests and walls are open. South-west's summit is dry (0.28 m): high broom scrub, not meadow",
  size="North 228 km2 open, 178 km2 treeline band", real="Jotunheimen; the Apennines' crests; Teide's broom",
  needs="snow (R8), scree (R6)", test="treeline is a ragged band 100 to 200 m tall, not a contour line")
I("1.17", "An icefield", " ", " ", "R8 R2",
  [(-66.9, -66.4, "North's high plateau: icefield"), (-70.1, -78.7, "North's north-west cirques"), (-78.9, -63.2, "North's west cirques")],
  why="The plateau (1,059 to 1,340 m) is below -1 C with 1.7 m of snow-rich rain; the north-west corries get 3.5 to 4.9 m",
  size="plateau cap 6 to 12 km2 with two to four outlet tongues; cirque glaciers 0.2 to 1 km2",
  real="Alfotbreen (17 km2, ELA about 1,200 m); Hardangerjokulen (73 km2); Folgefonna",
  needs="snowline from a mass balance (R8); ice-carved plateau (R2)",
  test="equilibrium line 1,000 to 1,400 m on the wet west and above 1,700 m on the dry east (no ice on the 1,664 m summit at 0.5 m)",
  check="cold wet ground found on the raster: 13 km2 at (-66.9,-66.4), 5.3 km2 at (-70.1,-78.7)")
I("1.18", "Moor, heath and blanket bog", " ", " ", "R7 R6",
  [(6.8, -48.4, "East's north cape (blanket bog)"), (-72.1, -70.2, "North's lake country"), (-80.2, -52.5, "North's south-west head"),
   (-56.0, -60.0, "North's dry lee fjell (heather moor)")],
  why="Blanket bog where rain is over 1.5 m on flat ground below 9 C; heather moor on the drier lee fjell (0.5 to 0.7 m)",
  size="bog room about 110 km2; moor about 266 km2", real="Connemara; Shetland; the Cairngorms' east side",
  needs="peat depth from wetness and slope (R6)", test="peat 1 to 5 m deep only on slopes under 6 degrees")
I("1.19", "Tropical dry forest and cactus scrub", " ", " ", "R7",
  [(-11.0, 71.0, "Kostati's dry west end"), (-88.0, 85.0, "South's dry west end"), (32.3, 38.4, "outer ring's dry islets")],
  why="Hot ground under 0.6 m of rain in the lee", size="about 114 km2 under 0.6 m above 19 C",
  real="Curacao; the dry side of Hispaniola; Lobos and Alegranza (Euphorbia scrub)", test="columnar cacti and thorn trees; no closed canopy")
I("1.20", "Reed delta", " ", " ", "R3 R4 R7",
  [(12.2, 16.8, "East's south river mouth"), (-60.1, 93.1, "South's inner-shore rivers")],
  why="A 39 m river ends on East's old delta plain (89 km2 of young beds, 30 m) into a sea with small waves",
  size="2 to 6 km2 of active delta", real="the Ebro delta (320 km2); the Camargue; Neretva delta (12 km2)",
  needs="delta switching and tides (R3, R4)", test="three or more distributaries; reed beds below 1 m")
I("1.21", "Salt marsh and tidal flats", " ", " ", "R4 SIM",
  [(21.0, -35.0, "East's north estuary"), (5.0, -41.0, "East's north cape flats"), (-43.0, -51.0, "North's tail bay")],
  why="Muddy shores on the open northern coasts, where tides are larger", real="the Wadden Sea; Morecambe Bay; the Wash",
  needs="a tide range field (SIM or module F)", test="flats only where tide range exceeds 2 m; marsh only above mean high water neaps",
  flag="tides are not modelled")
I("1.22", "Peat bog", " ", " ", "R6 R7",
  [(-62.0, 93.0, "South's swamp: tropical peat"), (-48.0, -52.0, "North's lee hollows: raised bog")],
  why="North's lee (3 to 7 C, 0.6 m) keeps raised bogs in hollows; South's swamp shore makes tropical peat swamp",
  real="Estonia's raised bogs (0.7 m of rain); Sumatra's peat swamp forest", test="domed bog surface 2 to 6 m above its edge",
  flag="was 'no home'; proposed")
I("1.23", "Flooded grassland", " ", " ", "R3 R7 SIM",
  [(-66.0, 95.0, "South's lowland floodplain")],
  why="South's lowland is flat (7 m, slope 1 degree) with 2.1 m of rain; it floods if there is a dry season",
  size="10 to 20 km2", real="Kakadu's floodplains; the Pantanal in small", needs="a wet and dry season (SIM)",
  flag="was 'no home'; needs seasons")
I("1.24", "Salt flats and a salt lake", " ", " ", "R3 R6",
  [(-67.4, 34.1, "South-west's dry-flank lakes"), (-8.5, 67.6, "Kostati's sunk valley")],
  why="The two South-west lakes (5.5 and 2.4 km2, 320 m up, up to 57 m deep) lie in 0.23 m of rain: honest only as a "
  "closed salt lake with salt flats",
  size="salt lake 3 to 5 km2; flats 2 to 3 km2", real="Lake Assal (54 km2); Fuente de Piedra (13 km2); Lake Enriquillo",
  needs="lake water balance (R3)", test="evaporation exceeds inflow; shoreline terraces; white crust", check="cause checked on the raster: closed lakes on dry tuff, not crater lakes")
I("1.25", "Fog-desert coast", " ", " ", "SIM R7",
  [(-75.0, 35.0, "South-west's south-west coast")],
  why="Needs a cold current. At 30 to 40 N on a continent's west coast a cold current is what nature gives (the "
  "California and Canary currents); South-west's south-west coast is already 0.3 to 0.5 m",
  real="the Namib; Baja California's Pacific coast; Lanzarote's west", needs="an ocean current field (SIM)",
  flag="no honest home unless a cold current is added; the brief's warm drift stays further north")
I("1.26", "Volcanic barrens", " ", " ", "R6 R5",
  [(-62.0, 30.0, "South-west's young lava field"), (-59.3, 38.1, "young cone"), (-63.5, 40.8, "young cone"), (-54.5, 29.4, "lava flow")],
  why="Lava under 100,000 years old in 0.22 m of rain has no soil", size="20 to 40 km2 of bare lava",
  real="Timanfaya on Lanzarote; Iceland's Eldhraun", needs="a lava-age mask from the volcano list (R6)",
  test="bare lava has no soil and under 5% cover", flag="the rock raster shows sea-floor rock on the young field (h 382 m): "
  "the 8 m pass needs a young-lava mask")
I("1.27", "Coral reef and lagoon", "x", "x", "64 R4 T",
  [(-6.7, 66.6, "Kostati"), (77.6, 84.2, "atoll trail reef islet"), (-62.0, 91.0, "South's reef flats")],
  check="reef rock 48 km2 on the raster (South 19, outer ring 14, chain 8)")
I("1.28", "Kelp forest", " ", " ", "R4 T", [(-82.0, -66.0, "North's strandflat"), (-88.0, -27.0, "West's windward isles")],
  why="Cold (sea under 18 C) rocky shallows 5 to 20 m deep on exposed coasts", real="the Norwegian kelp coast; Big Sur",
  test="kelp only on rock 5 to 20 m deep")
I("1.29", "Seagrass meadows", " ", " ", "R4 T",
  [(-34.0, 75.0, "Kostati keys bank"), (-9.0, 21.0, "East's Dalmatian channels"), (-30.5, 44.5, "middle island's bay")],
  why="Warm sheltered sand 1 to 15 m deep", real="Posidonia off the Balearics; turtle grass of the Bahamas")
I("1.30", "Redwood groves", " ", " ", "R7 T", [(2.0, -5.0, "East's foreland valleys under the alps")],
  why="Mild (13 to 14 C), 2 m of rain, onshore wind from a sea, 41 to 44 N: the coast-redwood climate", size="2 to 4 groves of 0.5 to 2 km2",
  real="Humboldt Redwoods; Muir Woods", flag="was 'no home'; proposed")
I("1.31", "Baobab savanna", " ", " ", "R7 T", [(-88.0, 85.0, "South's dry west end")],
  why="23 C and 0.39 m: frost-free and dry", real="Menabe in western Madagascar; the Kimberley's boab country", flag="was 'no home'; proposed")
I("1.32", "Bamboo forest", " ", " ", "R7 T", [(-66.0, 100.0, "South's river valleys"), (-6.0, 68.0, "Kostati's wet core")],
  why="Wet tropical valleys with disturbed ground", real="Kauai's valleys; Sichuan's bamboo slopes", flag="was 'no home'; proposed")
I("1.33", "Autumn-colour hardwoods", " ", " ", "R7", [(35.0, -33.0, "East's wet north")],
  why="49 to 50 N, cool and wet: maple-beech country", real="Vermont; the Vosges in October",
  flag="a season choice: the brief shows each climate in its most characteristic state")
I("1.34", "Cypress bayou", " ", " ", "R7", [(1.0, -12.0, "East's foreland shore"), (-58.0, 93.0, "South's swamp")],
  why="See 1.02", real="Atchafalaya; the Colchis wetlands")
I("1.35", "Open oak parkland", " ", " ", "R7", [(26.0, -3.0, "East's basin south")],
  why="0.5 m on rolling shale, 12 C", real="Extremadura's dehesa; California's blue-oak savanna")
I("1.36", "Forest-steppe parkland", " ", " ", "R7", [(20.0, -20.0, "East's basin west edge")],
  why="Where East's rain falls from 1 m to 0.5 m over 10 km", size="band 1 to 3 km wide", real="the Ukrainian forest-steppe; Palouse edges",
  test="tree share falls from 70% to 10% over 1 to 3 km, along a ragged line")
I("1.37", "Treeline scrub (krummholz)", " ", " ", "R7", [(-61.4, -60.0, "North's upper slopes"), (8.0, -16.0, "East's alps crest")],
  why="2.5 to 4 C band", size="178 km2 band on North", real="Norway's birch krummholz; the Apennines' dwarf pine")
I("1.38", "Forest-tundra", " ", " ", "R7", [(-56.0, -58.0, "North's lee upper slopes")], real="Finnmark's birch forest edge")
I("1.39", "Savanna-forest mosaic", " ", " ", "R7", [(-84.0, 88.0, "South's west, where rain rises from 0.4 to 2 m")],
  real="Sumba; Kakadu's monsoon forest patches")
I("1.40", "Mangrove to marsh to pine flatwoods", " ", " ", "R4 R7",
  [(19.4, 77.5, "outer ring's low limestone island"), (-58.0, 92.0, "South's swamp shore")],
  why="Low limestone with a freshwater lens grows pine behind the mangrove", real="Andros' pine barrens; the Everglades' edge")
I("1.41", "Desert grassland", " ", " ", "R7", [(-70.0, 25.0, "South-west's mid flank"), (38.0, -5.0, "East's basin east")],
  why="0.35 to 0.5 m of rain between scrub and steppe", real="New Mexico's desert grassland; Castile's edges")

# ----------------------------------------------------------------------------------------------------------------
# 2. Landforms: coasts
# ----------------------------------------------------------------------------------------------------------------
I("2.01", "Fjords", "x", "x", "64 R2", [(-76.0, -72.0, "North's west fjords")], check="seen on the relief map: sea inlets "
  "and glacial lakes 3 to 9 km long cut into North's west")
I("2.02", "Skerry coast on a strandflat", "x", "x", "64 R4", [(-82.0, -66.0, "North's strandflat")], check="seen on the relief map; "
  "the islet count was not re-measured")
I("2.03", "Drowned river mouths, rias", " ", " ", "R4 R3",
  [(-84.0, -17.0, "West's south-west firth"), (-75.1, 90.7, "South's north-coast river"), (-77.0, -13.0, "West's south coast")],
  why="Valleys cut at low sea level and flooded by the last rise; at 64 m mud fills them", size="inlets 2 to 6 km long, 0.3 to 1 km wide",
  real="the Rias Baixas; the Aulne; Dartmouth's Dart", needs="a sea-level rise replayed on the 8 m valleys (R4)",
  test="at least five inlets on West and South whose heads are 2 km or more inland")
I("2.04", "Finger peninsulas", " ", "x", "64", [(-86.0, -20.0, "West's south-west (W2)")],
  check="W2's third drawing stands on the run: a knob, a peninsula along the coast with a firth behind, a bent arm")
I("2.05", "Sharp coastal cliffs", " ", " ", "R4 R5",
  [(-90.0, 8.0, "South-west's north-west coast"), (31.7, -50.4, "East's chalk island"), (57.0, 27.0, "East's limestone fingers"),
   (-91.0, -27.0, "West's granite isles")],
  why="Hard rock facing the swell: basalt, chalk, limestone, granite",
  size="cliffs 30 to 400 m", real="Madeira's north coast (Cabo Girao 580 m); Etretat (90 m); Moher (214 m)",
  needs="wave exposure (R4)", test="share of shore steeper than 45 degrees: 15 to 40% on exposed hard coasts",
  check="measured at 64 m: shore cells steeper than 30 degrees, North 40%, West 8%, East 8%, South-west 1%")
I("2.06", "Wall coast", "x", "x", "64", [(-8.0, 70.8, "Kostati's south-west wall")],
  check="measured: 462 m within 2 km of the shore and 182 m deep 1 km out at x -8")
I("2.07", "Jagged shore with stacks and arches", " ", " ", "T R4",
  [(-90.0, 8.0, "South-west's north-west"), (32.5, -50.5, "East's chalk island west tip"), (-91.0, -33.0, "West's windward gneiss isle")],
  why="Jointed hard rock cut by waves", size="stacks 10 to 60 m", real="the Olympic coast's sea stacks; the Needles; Ruby Beach")
I("2.08", "Soft sand beaches", " ", " ", "R4", [(-1.0, -15.0, "East's foreland coast"), (1.0, 92.2, "outer ring"), (-34.0, 75.0, "keys bank")],
  why="Sand from the alps' rivers and from reefs", real="Lido di Venezia; Grace Bay")
I("2.09", "Cold driftwood beaches", " ", " ", "R4 T", [(-86.0, -22.0, "West's windward coves")],
  why="Rainforest rivers bring logs to pocket beaches under headlands", real="Ruby Beach; Cannon Beach")
I("2.10", "Black-sand beaches", " ", " ", "R4", [(-85.0, 0.0, "South-west's north coast mouths"), (-58.0, 38.0, "South-west's young-lava coast")],
  why="Basalt and ash ground down by waves", real="Reynisfjara; Punalu'u; La Gomera's Valle Gran Rey")
I("2.11", "Karst coast with limestone inlets", " ", " ", "R4 R5",
  [(57.0, 27.0, "East's limestone fingers"), (63.0, 21.6, "East's finger island")],
  why="Limestone at the sea in a dry climate keeps steep dry valleys drowned as calanques", size="inlets 0.3 to 1.5 km",
  real="Marseille's calanques; the Algarve's Ponta da Piedade")
I("2.12", "Barrier islands with lagoons", " ", " ", "R4",
  [(-1.0, -15.0, "East's foreland coast (E2)"), (-58.0, 91.0, "South's inner shore")],
  why="East's inner-sea coast: low waves, flat foreland, four rivers of 26 to 43 m bringing alpine sand",
  size="barriers 3 to 8 km long, lagoons 0.5 to 2 km wide", real="Venice's Lido; the Po delta's lagoons; the Curonian Spit",
  needs="sediment budget and waves (R4)", test="barriers only where waves and sand supply allow; inlets kept open by tide",
  flag="adds small land offshore")
I("2.13", "Hooked spits", " ", " ", "R4",
  [(-64.5, -34.8, "West's north bay shore (W4)"), (47.0, -40.0, "East's north-east corner (E7), 5 to 8 m shoals"), (-35.0, -40.0, "North's tail tip (N2)")],
  why="Sand driven along shore by the north-west swell, hooking at a headland's end", size="spits 1 to 4 km",
  real="Dungeness Spit (8 km); Hel; Skagen's Grenen", test="every spit points down the drift from the north-west",
  flag="adds small land")
I("2.14", "A tidal island", " ", " ", "R4 SIM", [(21.0, -36.0, "East's north estuary mouth")],
  why="Needs a large tide; East's north coast faces open ocean", real="Mont-Saint-Michel; St Michael's Mount; Lindisfarne",
  needs="tides (SIM)", flag="was 'no home'; tides are not modelled")
I("2.15", "Tombolo", " ", " ", "R4", [(3.0, 62.0, "Kostati's neck")],
  why="The neck is land at 64 m (13 m high, sandstone); its surface becomes beach ridges and dunes", real="Tahiti's Taravao; Chesil Beach")
I("2.16", "Dune coast", " ", " ", "R4 R6", [(-2.0, -20.0, "East's foreland coast"), (-57.0, 35.0, "South-west's south-east coast")],
  why="Onshore westerlies over the inner sea; beach sand", size="dune belt 0.5 to 2 km wide, up to 30 m",
  real="the Landes; Dune du Pilat (100 m); Corralejo", flag="was 'no home'; proposed")
I("2.17", "Tidal flats", " ", " ", "R4 SIM", [(21.0, -35.0, "East's north estuary"), (-43.0, -51.0, "North's tail bay")],
  why="See 1.21", flag="tides are not modelled")
I("2.18", "Basalt columns", " ", " ", "R5 T",
  [(-45.0, -44.0, "North's lee basalt by the sea"), (-90.0, 8.0, "South-west's north-west cliffs")],
  why="Thick ponded lava cools into columns; North's lee has a basalt bed (35 m thick) on sandstone at 52 N",
  size="columns 0.4 to 0.6 m across, cliffs 10 to 40 m", real="the Giant's Causeway; Los Organos on La Gomera; Svartifoss")
I("2.19", "Long thin islands of drowned folds", " ", "x", "64", [(-9.3, 20.9, "East's Dalmatian islands (E3)")],
  check="four islands on the raster: 5.6, 4.9, 5.4 and 0.7 km2")
I("2.20", "Tower-karst bay", " ", " ", "R5 R4",
  [(-80.0, 84.0, "South's wet limestone coast"), (-84.9, 72.7, "outer ring's west limestone island")],
  why="Limestone at sea level under 2 to 6 m of tropical rain dissolves into towers", size="towers 50 to 200 m across, up to 150 m high",
  real="Ha Long Bay; Palau's Rock Islands; El Nido")
I("2.21", "Flooded caldera", " ", "x", "64", [(-52.9, 54.2, "chain island Q")], check="the crescent island (6.1 km2, 165 m) stands on the raster")
I("2.22", "Drowned crater harbour", "x", "x", "64 R4", [(6.0, 61.4, "Kostati's tied volcano")],
  check="a low tuff island of 8 km2 stands there; the enclosed basin was not measured")
I("2.23", "Drumlin-island bay", " ", " ", "R2", [(-43.0, -51.0, "North's tail bay")],
  why="Weak sandstone and shale planed by ice, then drowned to 7 to 21 m (West's east sounds are 150 to 210 m deep: too deep)", size="drumlins 0.5 to 1.5 km long, 20 to 50 m high",
  real="Boston Harbor Islands; Clew Bay; Strangford Lough", needs="the ice record (SIM)")
I("2.24", "Mangrove maze", " ", " ", "R4 R7", [(-55.0, 89.5, "South's swamp bay")], real="Ten Thousand Islands; the Sundarbans in small")
I("2.25", "Funnel estuary", " ", " ", "R4 SIM", [(21.0, -35.0, "East's north estuary (E4)")],
  why="East's 98 m trunk river ends in a drowned valley on the open north coast", size="mouth 1.5 to 3 km, narrowing to 100 m in 10 km",
  real="the Gironde; the Thames; the Severn", needs="tides (SIM)")
I("2.26", "River delta", " ", " ", "R3 R4", [(12.2, 16.8, "East's south river"), (-60.1, 93.1, "South's inner shore")], why="See 1.20")
I("2.27", "Long rift gulf", " ", "x", "64", [(42.0, 10.0, "East's rift gulf (E1)")], check="seen on the relief map")
I("2.28", "Round bay behind a narrow mouth", " ", " ", "LAY R4",
  [(63.0, 4.0, "East's east bight (E5)"), (1.4, 63.2, "Kostati's harbour")],
  why="A bay behind a rock-guarded mouth", real="Guanabara; Cienfuegos", flag="a coast change: tried twice at 64 m, came out an open bight")
I("2.29", "Sheltered roadstead behind a hooked cape", "x", "x", "64", [(-7.0, 60.0, "Kostati's hook")], check="seen on the chain map")
I("2.30", "Giant collapse bay", " ", "x", "64", [(-52.0, 12.0, "South-west's north-east (S2)")], check="the bay under its curved scarp shows on the relief map")
I("2.31", "A fault strait", "x", "x", "64", [(-60.0, -44.0, "North-West strait")], check="seen")
I("2.32", "Sheltered maze of islands and sounds", " ", " ", "R2 R4", [(-42.5, -23.2, "West's east sounds (W3)")],
  why="Ice-scoured gneiss knobs drowned; the sounds are 150 to 210 m deep, so new islets come only from the knobs beside the islands", size="20 to 60 islets of 0.01 to 0.5 km2",
  real="the San Juan Islands; Chiloe's inner sea; Stockholm's skerries", flag="adds islets from shoals")
I("2.33", "Lofoten wall", "x", "x", "64", [(-86.0, -70.5, "North's outer isles (N1)")], check="four islands of 1 to 12 km2 on the raster")
I("2.34", "A sound through a low land", " ", " ", "LAY R4", [(-39.0, -46.0, "North's tail (N2)")],
  why="A bay 9 km long into the tail today", real="Limfjord; the Kyles of Bute", flag="a through-sound cuts the tail in two")

# Mountains
I("2.35", "A young alpine chain", "x", "x", "64", [(8.0, 3.0, "East's alps")], check="1,777 m on the run")
I("2.36", "A coastal range", "x", "x", "64", [(-70.3, -18.3, "West's range")], check="1,611 m on the run")
I("2.37", "High rolling plateau", "x", "x", "64", [(-58.0, -62.0, "North's fjell")], check="98 km2 above 700 m under 8 degrees")
I("2.38", "Long even ridges with water gaps", " ", " ", "R1 R3",
  [(52.0, 14.0, "East's folded south peninsula"), (33.0, -30.0, "East's scarpland water gap")],
  why="Folded limestone and shale: hard beds stand as ridges; a 55 m river crosses the chalk and limestone belt",
  size="ridges 0.5 to 1 km apart, 100 to 250 m high", real="Pennsylvania's Valley and Ridge; the Weald's Mole Gap",
  test="ridge spacing follows the bed thickness; at least two water gaps")
I("2.39", "Rounded forested old summits", " ", " ", "R1 R7", [(52.0, -14.0, "East's old massif"), (55.8, -9.7, "East's rim range (1,383 m)")],
  why="Old gneiss at 950 m with deep soil: slow creep rounds it", real="the Vosges; the Smokies",
  test="hilltop curvature and slope median at least 30% gentler than the alps")
I("2.40", "Lake-dotted old dome", " ", " ", "R2 R3", [(-60.0, -66.0, "North's fjell")],
  why="Ice-scoured gneiss with closed hollows", size="hundreds of tarns of 0.01 to 0.5 km2", real="Hardangervidda; Assynt's knock-and-lochan",
  flag="was 'no home'; East's massif was not under ice, so the honest home is North")
I("2.41", "Rock towers", " ", " ", "R5 T", [(-66.0, 104.0, "SUBSTITUTE: South's limestone spine (pinnacle karst)")],
  why="No honest Dolomites: East's alpine limestone stands only up to 442 m. South's limestone spine (to 975 m, 1 to 6 m of rain) "
  "grows tropical pinnacles", real="Gunung Mulu's pinnacles; Madagascar's tsingy", flag="no honest alpine towers; substitute offered")
I("2.42", "Granite walls", " ", " ", "R5 R2", [(8.0, -16.0, "East's alps granite"), (9.0, 1.0, "East's summit granite")],
  why="Massive granite, steep (42 to 47 degrees), wet (3.3 m), and ice-carved north of 43 N", size="walls 300 to 600 m",
  real="Yosemite; La Pedriza; Chamonix's granite")
I("2.43", "Hanging valleys with high falls", " ", " ", "R2 R3", [(-71.0, -70.5, "North's lake troughs"), (10.0, -30.0, "East's north alps")],
  why="Side valleys left high by trunk glaciers", size="steps 100 to 400 m", real="Lauterbrunnen; Norway's Voringsfossen (182 m)")
I("2.44", "A mountain front rising from a plain", " ", "x", "64", [(5.0, 0.0, "East's alps west face")],
  check="measured: 13 to 59 m foreland, then 659 m and 1,393 m within 3 km at y 0")
I("2.45", "Great shield volcano", "x", "x", "64", [(-69.5, 17.2, "South-west")], check="1,859 m")
I("2.46", "Old, deeply cut volcano", "x", "x", "64", [(-84.0, 5.0, "South-west's north-west shield")], check="seen on the relief map")
I("2.47", "A lone cone volcano", " ", "x", "64", [(8.1, 49.8, "chain cone V"), (63.9, 125.3, "trail live cone")],
  why="No subduction under the main lands, so no stratovolcano there; the cones are on the chain", check="cone V: 3.6 km2, 446 m")
I("2.48", "A crater lake", " ", " ", "R5 R3", [(-84.0, 5.0, "South-west's old caldera"), (43.0, -17.0, "East's graben maar")],
  why="The wet old shield (2.5 m) keeps a caldera lake; a maar in the graben's volcano field", size="0.3 to 1 km2",
  real="Sete Cidades; Lac Pavin (0.44 km2); the Eifel maars",
  check="cause of today's South-west lakes checked: closed lakes on dry tuff, not craters (see 1.24)")
I("2.49", "Small volcanic cones in a rift", " ", " ", "R5", [(42.6, -22.0, "East's graben"), (42.8, -13.6, "East's graben")],
  why="The four cones in the config (160 to 240 m) do not stand on the run: the graben floor reads 69 to 78 m at the vents",
  size="cones 0.5 to 1.5 km across, 80 to 200 m high", real="the Chaine des Puys; the Eifel; Garrotxa",
  flag="written in the config but absent on the 64 m run: build them as 8 m stamps")
I("2.50", "Table mountains", " ", " ", "R5", [(21.0, 1.0, "East's basalt mesa"), (-30.5, 44.5, "middle island")],
  why="A basalt cap (29 km2, to 1,296 m) over soft beds", real="Table Mountain; the Cantal's planezes; Gergovie")
I("2.51", "Granite tors on moorland", " ", " ", "T R5", [(41.5, -8.7, "East's massif granite"), (-22.0, 70.2, "Kostati's granite islets")],
  why="Unglaciated granite, weathered deep and stripped", size="tors 5 to 20 m", real="Dartmoor; the Sidobre; Virgin Gorda's Baths")

# Rock country
I("2.52", "Chalk scarps and vales", " ", " ", "R5 R1",
  [(34.0, -37.0, "East's chalk"), (36.0, -28.0, "East's scarpland"), (31.7, -50.4, "East's chalk island")],
  why="Chalk over clay dipping north", size="scarp 60 to 150 m, 20 to 30 degrees", real="the North Downs; Champagne's cote",
  check="measured: chalk slopes p90 13 degrees, max 22: present but soft")
I("2.53", "Limestone plateau cut by gorges", " ", " ", "R5 R3", [(30.0, 7.0, "East's causse"), (44.8, 0.0, "gulf-head stream")],
  why="The causse (434 to 519 m) is dry (0.33 m) and no river crosses it today; a gorge is honest only where the "
  "3 m3/s stream at the gulf head cuts its east end", size="gorge 200 to 400 m deep", real="the Tarn; the Verdon")
I("2.54", "Mesas and badlands", " ", " ", "R5 R1", [(21.0, 1.0, "basalt mesa"), (50.0, 16.0, "East's dry shale"), (-62.0, 32.0, "South-west's tuff")],
  why="Soft rock under 0.3 m of rain", real="Bardenas Reales; the Dakota badlands; Tabernas")
I("2.55", "Canyonlands with entrenched bends", " ", " ", "R3 R1", [(30.6, -5.6, "East's basin sandstone")],
  why="The basin rises (uplift 0.3 mm a year) under its rivers", real="the Goosenecks; the Duero's Arribes", flag="was 'no home'")
I("2.56", "Slot canyons, arches, hoodoos", " ", " ", "T R5",
  [(30.6, -5.6, "East's basin sandstone (433 m)"), (-62.0, 32.0, "South-west's tuff")],
  real="Zion; Bryce; Tenerife's Paisaje Lunar")
I("2.57", "Pillar forests", " ", " ", "R5 T", [(30.6, -5.6, "East's sandstone buttes")],
  why="A 23 km2 sandstone patch up to 433 m in a dry basin", real="Meteora; Montserrat", flag="was 'no home'")
I("2.58", "Fairy chimneys", " ", " ", "R5 T", [(-62.0, 32.0, "South-west's dry tuff flank")],
  why="153 km2 of tuff at 0.24 m of rain", real="Cappadocia; Tenerife's Paisaje Lunar", flag="was 'no home'")
I("2.59", "Cockpit and tower karst", " ", " ", "R5", [(-8.0, 61.0, "Kostati's tableland"), (-79.0, 91.0, "South's wet limestone")],
  why="Limestone with 1.9 to 6.4 m of tropical rain", real="Jamaica's Cockpit Country; Guilin")
I("2.60", "Sinkhole wells and blue holes", " ", " ", "R5 R4", [(19.4, 77.5, "outer ring's low limestone island"), (77.6, 84.2, "great atoll rim")],
  real="Andros' blue holes; the Great Blue Hole (300 m across)")
I("2.61", "Travertine lake stairs", " ", " ", "R3 R5", [(6.8, -29.6, "East's alps limestone front")],
  why="Limestone (to 395 m) under the wet north alps at 48 N", size="a stair of 6 to 12 lakes over 2 to 4 km", real="Plitvice (44.9 N, 1.5 m); Krka",
  flag="was 'no home'")
I("2.62", "Basalt plateau with big falls", " ", " ", "R3", [(-86.0, 8.0, "South-west's wet north-west")],
  why="Radial ravines and sea cliffs in basalt with 2 m of rain", real="Madeira's Risco; Kauai's Waimea", flag="was 'no home'")
I("2.63", "Megaflood scablands", " ", " ", "R2 R3", [(-50.0, -56.0, "North's lee valley")],
  why="An ice-dammed lake on the fjell bursting down the 29 m river's valley", size="one gorge 3 km long, 60 to 100 m walls",
  real="Asbyrgi; Jokulsargljufur", needs="the ice record (SIM)", flag="was 'no home'")
I("2.64", "Geysers and hot-spring terraces", " ", " ", "R5 T", [(-43.0, 61.8, "the chain's rain island"), (45.0, -14.0, "East's graben")],
  why="Live volcanoes on the chain; fault springs in the graben", real="Dominica's Boiling Lake; Pamukkale; Vichy", flag="was 'no home'")
I("2.65", "One meteor crater", " ", " ", "R1 L", [(30.0, 8.0, "East's dry causse")],
  why="No cause on the map chooses it; dry ground keeps a crater best", size="0.8 to 1.2 km across, 100 to 170 m deep",
  real="Meteor Crater (1.2 km); Lonar (1.8 km)", flag="adds a landform by chance, not by cause")

# Water
I("2.66", "Life-size rivers", " ", "x", "64 R3", [(20.9, -33.8, "East's trunk mouth (98 m)")],
  check="the ladder of 18 December stands: 98, 90 and 69 m at the top; Nick confirmed it")
I("2.67", "Finger lakes and a lake district", " ", "x", "64 R3", [(-73.0, -68.0, "North's lake country")],
  check="measured: four lakes of 3 to 6.5 km2, 3 to 9 km long, plus about 40 small ones (28 km2 on North)")
I("2.68", "A great foot-of-the-range lake", " ", " ", "R2", [(11.0, -38.0, "East's north alps foot")],
  why="Small ice-dug lakes already stand there (0.83 and 0.53 km2)", size="3 to 6 km2, 4 to 7 km long, 80 to 150 m deep",
  real="Annecy (27 km2); Garda", flag="was 'no home'")
I("2.69", "Kettle ponds", " ", " ", "R2", [(-47.0, -50.0, "North's lee outwash"), (-55.0, -30.0, "West's lee lowland")],
  real="Cape Cod; Denmark's dead-ice country")
I("2.70", "Braided gravel rivers", " ", " ", "R3", [(-50.0, -56.0, "North's lee river"), (13.0, -8.0, "East's alps east foot")],
  why="Steep gravel rivers from ice and young mountains", real="the Tagliamento; Canterbury's Rakaia")
I("2.71", "Oxbow floodplains", " ", " ", "R3", [(17.0, -20.0, "East's trunk middle course"), (-66.0, 95.0, "South's lowland")],
  real="the Allier; the Severn's meadows")
I("2.72", "An inland delta", " ", " ", "R3", [(45.0, -14.0, "SUBSTITUTE: East's graben fan and marsh")],
  why="No closed basin with a big river; the honest substitute is a river spreading across the flat graben floor",
  real="the Limagne's old marshes; the Inner Niger in small", flag="no honest inland delta")
I("2.73", "Three kinds of great waterfall", " ", " ", "R3 R2",
  [(-71.0, -70.5, "plunge from a hanging valley"), (36.0, -28.0, "caprock fall on the scarp"), (-90.0, 8.0, "sea-cliff falls")],
  size="heights life-size, 30 to 300 m; flows 1 to 50 m3/s", real="Voringsfossen (182 m); Niagara's caprock; Madeira's sea falls")
I("2.74", "A river gorge through a range", " ", " ", "R3", [(33.0, -30.0, "SUBSTITUTE: East's scarpland water gap")],
  why="No river crosses a range on this map; a water gap through the cuesta is the honest substitute", real="the Mole Gap; the Arun Gap",
  flag="no honest through-range gorge")
I("2.75", "River islands", " ", " ", "R3", [(19.0, -30.0, "East's lower trunk")], real="Roosevelt Island")
I("2.76", "A long river along a range", " ", "x", "64", [(17.0, -20.0, "East's trunk")],
  check="measured: 53 km, 98 m at the mouth, running north 5 to 10 km east of the alps' crest")

# Dry country
I("2.77", "A dune sea", " ", " ", "R6", [(-57.0, 35.0, "SUBSTITUTE: coastal dunes (see 1.04)")], flag="no honest home")
I("2.78", "Dunes against mountains", " ", " ", "R6", [(-60.0, 36.0, "SUBSTITUTE: dunes banked on the young lava")], flag="no honest home at full size")
I("2.79", "White gypsum dunes", " ", " ", "R6", [(-66.0, 35.0, "downwind shore of the salt lake")],
  why="A lunette of gypsum and salt blown from the lake floor", size="0.5 to 1.5 km long", real="White Sands' Lake Lucero; Australia's lunettes")
I("2.80", "Alluvial fans and salt pans", " ", " ", "R3 R6", [(-68.0, 30.0, "South-west's shield foot"), (21.0, 4.0, "basalt mesa foot")],
  why="Steep dry slopes shed gravel onto flats; the salt pan is the salt lake (1.24)", real="Death Valley's fans; Tenerife's south")
I("2.81", "Oases", " ", " ", "R3 R7", [(-63.0, 30.0, "South-west's dry flank, edge of the old basement")],
  why="Rain soaks into the wet north-west and runs under the lava; it comes out where the lava meets the impermeable old basement that crops out on the dry flank", real="the Canaries' palm barrancos; Fuerteventura's Vega de Rio Palmas",
  flag="was 'no home'")

# ----------------------------------------------------------------------------------------------------------------
# 3. Island kinds still open
# ----------------------------------------------------------------------------------------------------------------
I("3.C", "Drowned-crater harbour island", " ", " ", "R4", [(-45.8, 54.3, "chain island C")],
  why="A deep cove on its west side today", real="St George's; Pago Pago", flag="closing the harbour moves a coast")
I("3.H", "Drowned tower karst", " ", " ", "R5", [(-80.0, 84.0, "South's limestone coast")], why="See 2.20")
I("3.X", "Dry cactus islands", " ", " ", "R7", [(32.3, 38.4, "outer ring's dry islets"), (14.8, 42.2, "chain's flat island")],
  why="0.22 to 0.5 m of rain, frost-free", real="Aruba; Bonaire; Alegranza")
I("3.T", "Shelf island cut off from the mainland", " ", "x", "64", [(37.3, 25.5, "East's south island")],
  check="a 44 km2 limestone island of the south fold belt on the shelf, 231 m")
I("3.SEY", "Granite boulder islets", " ", " ", "T R5", [(-22.0, 70.2, "Kostati's granite islets")], real="La Digue; Virgin Gorda")

# ----------------------------------------------------------------------------------------------------------------
# 4. Outer shapes still open
# ----------------------------------------------------------------------------------------------------------------
I("4.E2", "Lagoon coast with sand bars and a delta", " ", " ", "R4 R3", [(-1.0, -15.0, "East's foreland coast")], why="See 2.12", flag="adds small land")
I("4.E4", "Funnel estuary, chalk island, spit", " ", " ", "R4 SIM", [(21.0, -35.0, "estuary"), (31.7, -50.4, "chalk island")], why="Chalk island stands; estuary and spit need tides")
I("4.E5", "Round bay behind a narrow mouth", " ", " ", "LAY", [(63.0, 4.0, "East's east bight")], flag="a coast change; see 2.28")
I("4.E7", "Hooked sand cape on East's north-east", " ", " ", "R4", [(47.0, -40.0, "East's north-east corner")], flag="adds small land")
I("4.S1", "A waist between South-west's volcanoes", " ", " ", "LAY", [(-80.0, 10.0, "between the shields")],
  why="The two shields' lavas overlap, so there is no low saddle to drown", flag="no honest cause: recommend dropping")
I("4.S3", "Lava islets and a crescent crater", " ", " ", "R5 R4", [(-55.0, 40.0, "South-west's south-east sea")],
  real="Molokini; La Graciosa", flag="adds small land")
I("4.W1", "New Vanton's harbour", " ", " ", "R4 R2", [(-80.0, -30.5, "New Vanton")],
  why="The 20 m harbour rebuild owed; no strait (Nick, 18 December)")
I("4.W3", "Island maze on West's east", " ", " ", "R2 R4", [(-42.5, -23.2, "West's east sounds")], why="See 2.32")
I("4.W4", "Hooked spit in West's north bay", " ", " ", "R4", [(-64.5, -34.8, "West's north bay shore")], flag="adds small land")
I("4.N2", "Sound through North's tail", " ", " ", "LAY R4", [(-39.0, -46.0, "North's tail")], flag="through-sound cuts the tail")

# ----------------------------------------------------------------------------------------------------------------
# 5. Seen from orbit
# ----------------------------------------------------------------------------------------------------------------
I("5.1", "Limbs", " ", "x", "64", [(52.0, 20.0, "East's rift peninsula")], check="E1, E6 and W2 stand on the run")
I("5.2", "A size ladder of islands", " ", "x", "64", [(-66.0, 95.0, "South")],
  check="measured: 3,334 / 1,203 / 1,124 / 1,031 / 575 (South) / 94 / 44 / 33 / 31 / 27 / 26 km2 and a long tail")
I("5.3", "An enclosed sea with narrow gates", " ", "x", "64", [(-20.0, 60.0, "the sea inside the double ring")], check="seen on the relief map")
I("5.4", "Different textures from orbit", " ", " ", "R5 R2 R1", [(-62.0, 32.0, "tuff"), (-8.0, 61.0, "karst"), (52.0, 14.0, "folds")],
  why="Fold stripes and lake speckle show; pocked limestone, dunes and cone fields come at 8 m")
I("5.5", "Lakes", " ", " ", "R2 R3", [(-73.0, -68.0, "North"), (11.0, -38.0, "East's alps foot")],
  check="measured: 1,163 lakes, 44 km2 (North 28, South-west 8, South 4)")
I("5.6", "A quiet flat coast with barriers and estuaries", " ", " ", "R4", [(-1.0, -15.0, "East's foreland coast")], why="See 2.12")
I("5.7", "Ranges that dive under a strait", " ", "x", "64", [(-9.3, 20.9, "Dalmatian islands"), (-86.0, -70.5, "Lofoten wall")], check="both stand")
I("5.8", "A lopsided arrangement", " ", " ", "64", [(30.0, -10.0, "East")], why="East holds 42% of the land", flag="a taste call for Nick")
I("5.9", "Land in the hot third", " ", "x", "64", [(-66.0, 95.0, "South and the rings")], check="623 km2 of South plus 376 km2 of rings and chain")
I("5.10", "Coasts as rough as real ones", " ", " ", "R4", [(-1.0, -15.0, "smooth inner shores")], why="Not re-measured; 8 m coasts add the fine roughness")
I("5.11", "Small islands off every shore", " ", " ", "R4 R2", [(-50.0, 10.0, "South-west's north-east")], why="Islets from drowned knobs at 8 m")
I("5.12", "Tectonics that hold together", " ", " ", "LAY", [(-30.0, 105.0, "southern ring's ends")],
  why="West trench dropped (18 Dec); the ring's ends still need sideways faults", flag="a builder change")

# ----------------------------------------------------------------------------------------------------------------
# 6. Places to settle
# ----------------------------------------------------------------------------------------------------------------
I("6.1", "New Vanton", " ", " ", "R4 R2", [(-80.0, -30.5, "New Vanton harbour")], why="20 m rebuild owed; no strait")
I("6.2", "Rivsloekr", " ", " ", "R1 R3", [(-68.0, -27.0, "candidate 13 km east-south-east"), (-65.0, -16.0, "candidate 21 km south-east")],
  why="Both are on the lee side (0.5 to 0.8 m), 416 and 429 m up", needs="8 m relief to judge the valley floor",
  test="a valley floor at least 0.5 km wide and 2 km long, a river over 5 m wide")
I("6.3", "A deep sheltered roadstead", "x", "x", "64", [(-7.0, 60.0, "Kostati's hook")], check="seen")
I("6.4", "A bottle harbour", " ", " ", "LAY R4", [(1.4, 63.2, "Kostati's harbour")], flag="a coast change; see 2.28")
I("6.5", "A crater-harbour town site", " ", " ", "R4", [(-45.8, 54.3, "chain island C")], flag="see 3.C")
I("6.6", "A map scoring every coast", " ", " ", "R4", [(-80.0, -30.5, "every coast")], why="Can start now on the 64 m run")
I("6.7", "Routes", " ", " ", "R3 R1", [(8.0, -10.0, "East's alps passes")], why="Passes, gaps, fords on every land; can start now on the 64 m run")

# ----------------------------------------------------------------------------------------------------------------
# 7. What makes it feel real
# ----------------------------------------------------------------------------------------------------------------
I("7.1", "Rock sets the colour", " ", " ", "T R6", [(31.7, -50.4, "white chalk"), (-62.0, 32.0, "pale tuff"), (-90.0, 8.0, "black basalt")])
I("7.2", "Different waters", " ", " ", "R3 R4 T", [(-50.0, -56.0, "milky glacial"), (-58.0, 93.0, "tea-coloured swamp"), (-34.0, 75.0, "turquoise lagoon")])
I("7.3", "Visible history", " ", " ", "R2 R3 R4", [(-46.0, -54.0, "North's raised beaches"), (17.0, -20.0, "river terraces"), (-84.0, 5.0, "volcano stump")],
  why="North rebounded after the ice, so its shores stand raised; rivers left terraces", needs="the ice record (SIM)")
I("7.4", "Forests with a past", " ", " ", "R7", [(-70.0, -18.3, "West's avalanche tracks"), (-62.0, -16.0, "West's lee burns")])
I("7.5", "Slope effects", " ", " ", "R7 SIM", [(8.0, -8.0, "East's alps"), (-82.0, 10.0, "South-west's cloud belt")],
  why="The 64 m rain is a function of latitude alone over large areas (a straight 0.35 m line at y 3.3 across East's south)")
I("7.6", "One consistent swell and wind", " ", " ", "R4", [(-64.5, -34.8, "every spit")])
I("7.7", "Tides", " ", " ", "SIM R4", [(21.0, -35.0, "open coasts")], flag="not modelled")
I("7.8", "Ocean currents", " ", " ", "SIM", [(-75.0, 35.0, "west coast")], flag="not modelled")
I("7.9", "Ordinary country between showpieces", " ", " ", "R1 R3 R6 R7", [], why="See the interest-density check")
I("7.10", "Landmarks", " ", " ", "64 T", [(8.1, 49.8, "cone V"), (-69.5, 17.2, "the shield"), (-64.9, -51.7, "North's summit")])
I("7.11", "Old mountains that look old", " ", " ", "R1", [(52.0, -14.0, "East's massif")], why="See 2.39")
I("7.12", "Loose sediment only where it belongs", " ", "x", "64", [],
  check="measured: on ground above 500 m steeper than 30 degrees, median 0 m and 0.3% over 3 m (the 17 December flaw is fixed)")
