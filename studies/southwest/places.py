"""Real yardsticks for South-west and South at 8 m (iteration 8). Judged against, never copied (the collage rule).

Heights come from the terrarium tiles through studies/reference/fetch.py. Native cell size differs by country and is
measured per place (`native_m` in out/southwest/real/real.csv): the United States (Hawaii, Death Valley, Mono Lake,
White Sands) from USGS 3DEP at about 10 m; elsewhere mostly SRTM or national 25 to 30 m models.

kind: what the place is a yardstick for. age_ka: the age of the lava surface that dominates the box, from published maps
(Hawaii: USGS geologic map of the State of Hawaii, Sherrod et al. 2007; Lanzarote: IGME; others from memory, rounded).
rain_m: mean annual rain, rounded, from memory of standard climate normals.
"""

from __future__ import annotations

PLACES = [
    # ---- lava of known age in dry country (lava ages as a surface)
    dict(name="kiholo", kind="lava", lat=19.84, lon=-155.90, size_km=10, age_ka=0.2, rain_m=0.3,
         note="Hualalai's 1801 and Mauna Loa's 1859 flows at Kiholo Bay, Hawaii's dry Kona-Kohala coast: bare pahoehoe and a'a"),
    dict(name="kau_desert", kind="lava", lat=19.36, lon=-155.33, size_km=10, age_ka=0.5, rain_m=0.9,
         note="Kilauea's south-west rift and Ka'u Desert: flows and ash under 1,000 years old, rain-shadowed"),
    dict(name="kohala_west", kind="lava", lat=20.06, lon=-155.80, size_km=10, age_ka=300, rain_m=0.3,
         note="Kohala's dry western flank above Kawaihae: flows 250 to 500 thousand years old, soiled and cut by gullies"),
    dict(name="timanfaya", kind="lava", lat=29.01, lon=-13.76, size_km=10, age_ka=0.29, rain_m=0.15,
         note="Timanfaya on Lanzarote: the 1730-36 and 1824 flows and cones, 0.15 m of rain"),
    dict(name="famara", kind="lava", lat=29.13, lon=-13.53, size_km=10, age_ka=10000, rain_m=0.2,
         note="The Famara massif on Lanzarote: Miocene basalt about 10 million years old, deeply weathered, gullied, a sea cliff"),
    dict(name="tenerife_south", kind="fan", lat=28.09, lon=-16.66, size_km=10, age_ka=1000, rain_m=0.15,
         note="Tenerife's dry south above Adeje and Arona: barrancos opening onto fans and lava platforms, 0.1 to 0.2 m"),
    dict(name="fuencaliente", kind="lava", lat=28.50, lon=-17.85, size_km=10, age_ka=5, rain_m=0.3,
         note="La Palma's Cumbre Vieja south end: 1677, 1949 and 1971 flows on a Holocene ridge (data before 2021)"),
    dict(name="reunion_west", kind="lava", lat=-21.10, lon=55.30, size_km=10, age_ka=100, rain_m=0.6,
         note="Reunion's dry west above Saint-Gilles: planezes of old lava cut by ravines, the lee of the trades"),
    dict(name="fernandina", kind="lava", lat=-0.37, lon=-91.55, size_km=10, age_ka=1, rain_m=0.3,
         note="Fernandina in the Galapagos: a young shield of fresh flows with almost no soil"),
    dict(name="maunakea_west", kind="ravines", lat=19.93, lon=-155.72, size_km=10, age_ka=150, rain_m=0.3,
         note="Mauna Kea's dry west flank above Waikoloa: Laupahoehoe and Hamakua flows 65 to 250 ka, 0.25 to 0.5 m of rain"),
    dict(name="haleakala_sw", kind="ravines", lat=20.63, lon=-156.36, size_km=10, age_ka=100, rain_m=0.4,
         note="Haleakala's dry south-west flank above Kihei: Kula and Hana volcanics 30 to 150 ka, 0.3 to 0.6 m of rain"),
    dict(name="gomera_south", kind="ravines", lat=28.06, lon=-17.25, size_km=12, age_ka=5000, rain_m=0.2,
         note="La Gomera's dry south above Playa Santiago: an old shield cut by parallel barrancos, 0.15 to 0.3 m of rain"),
    dict(name="grancanaria_south", kind="ravines", lat=27.83, lon=-15.62, size_km=12, age_ka=10000, rain_m=0.15,
         note="Gran Canaria's dry south above Arguineguin: Miocene shield flank ruled by deep parallel barrancos"),
    dict(name="tenerife_adeje", kind="ravines", lat=28.15, lon=-16.72, size_km=12, age_ka=2000, rain_m=0.2,
         note="Tenerife's south-west flank above Adeje: the Roque del Conde shield cut by barrancos"),
    # ---- fans at a range foot
    dict(name="death_valley", kind="fan", lat=36.22, lon=-116.86, size_km=16, age_ka=None, rain_m=0.05,
         note="Death Valley's west side: Hanaupah and the Badwater fans under the Panamint and Black Mountains"),
    # ---- closed salt lakes
    dict(name="mono_lake", kind="lake", lat=38.01, lon=-119.02, size_km=24, age_ka=None, rain_m=0.3,
         note="Mono Lake, California: a closed salt lake with old shorelines and tufa, 0.3 m of rain at the lake"),
    dict(name="lake_lucero", kind="lake", lat=32.75, lon=-106.40, size_km=16, age_ka=None, rain_m=0.25,
         note="Lake Lucero and White Sands, New Mexico: a gypsum playa with the dune field on its downwind (north-east) side"),
    dict(name="enriquillo", kind="lake", lat=18.48, lon=-71.60, size_km=24, age_ka=None, rain_m=0.6,
         note="Lake Enriquillo, Dominican Republic: a salt lake below sea level in a closed fault valley"),
    dict(name="assal", kind="lake", lat=11.65, lon=42.42, size_km=16, age_ka=None, rain_m=0.1,
         note="Lake Assal, Djibouti: a hypersaline lake below sea level in young basalt, ringed by salt flats"),
    dict(name="fuente_piedra", kind="lake", lat=37.11, lon=-4.76, size_km=12, age_ka=None, rain_m=0.45,
         note="Fuente de Piedra, Andalusia: a shallow seasonal salt lake in a small closed basin"),
    # ---- South: pinnacle karst
    dict(name="mulu", kind="karst", lat=4.13, lon=114.90, size_km=10, age_ka=None, rain_m=5.0,
         note="Gunung Mulu and Gunung Api, Sarawak: limestone mountains with pinnacle fields under 5 m of rain"),
    dict(name="puerto_rico_karst", kind="karst", lat=18.40, lon=-66.72, size_km=10, age_ka=None, rain_m=1.8,
         note="Puerto Rico's northern karst belt near Arecibo: mogotes and cockpits, USGS elevation (about 10 m)"),
    dict(name="tramuntana", kind="karst", lat=39.78, lon=2.78, size_km=10, age_ka=None, rain_m=1.0,
         note="Mallorca's Serra de Tramuntana: a folded limestone spine to 1,445 m, cliffs and karst"),
    dict(name="cockpit_country", kind="karst", lat=18.32, lon=-77.62, size_km=10, age_ka=None, rain_m=2.5,
         note="Jamaica's Cockpit Country: wet tropical cockpit karst, star-shaped hollows between conical hills"),
    dict(name="gunung_sewu", kind="karst", lat=-8.05, lon=110.62, size_km=10, age_ka=None, rain_m=2.0,
         note="Gunung Sewu, Java: a thousand conical limestone hills, seasonal tropical rain"),
    dict(name="bemaraha", kind="karst", lat=-18.70, lon=44.75, size_km=10, age_ka=None, rain_m=1.0,
         note="Tsingy de Bemaraha, Madagascar: a limestone plateau cut into knife pinnacles, seasonal rain"),
    dict(name="seram_north", kind="karst", lat=-2.95, lon=129.45, size_km=12, age_ka=None, rain_m=3.0,
         note="North Seram's limestone ranges above the swamp coast, Indonesia: the Banda arc's own karst"),
]

BY_NAME = {p["name"]: p for p in PLACES}
