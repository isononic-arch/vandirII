"""Real yardstick places for the grid-grain measures (PROPOSAL). Heights from the project's fetcher (studies/reference/
fetch.py: Mapzen/Tilezen terrarium tiles, AWS Open Data), which in the United States carry USGS 3DEP 1/3 arc-second
(about 10 m) data, public domain; resampled to 8 m. Dry places for East, wet steep places for West."""

PLACES = [
    dict(name="john_day", kind="dry", lat=44.62, lon=-120.05,
         note="John Day country, eastern Oregon: soft tuff, mudstone and basalt-capped hills, 0.3 m of rain"),
    dict(name="diablo", kind="dry", lat=37.10, lon=-121.30,
         note="Diablo Range east of San Jose, California: sandstone and shale hills, 0.4 to 0.6 m of rain"),
    dict(name="book_cliffs", kind="dry", lat=39.10, lon=-110.40,
         note="Mancos Shale badlands under the Book Cliffs near Woodside, Utah: 0.2 m of rain"),
    dict(name="oregon_coast", kind="wet", lat=44.28, lon=-124.02,
         note="Oregon Coast Range behind Cape Perpetua: Tyee sandstone, 2 to 2.5 m of rain, steep soil-mantled ridges"),
    dict(name="olympic_foothills", kind="wet", lat=47.70, lon=-123.85,
         note="Olympic foothills on the Queets, Washington: greywacke and siltstone, 3 to 3.5 m of rain"),
    dict(name="king_range", kind="wet", lat=40.12, lon=-124.06,
         note="King Range, California's Lost Coast: Franciscan greywacke, about 2.5 m of rain, very steep"),
    dict(name="klamath_coast", kind="wet", lat=42.20, lon=-124.22,
         note="Klamath Mountains' coast north of Gold Beach, Oregon: greywacke and serpentinite, 2 m of rain"),
]
