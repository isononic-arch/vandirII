"""Real places for East at 8 m (PROPOSAL, iteration 7): yardsticks (only measured and shown) and sources (only give detail
to the transfer in sim/transfer.py). A place is never both, and every kind of country has several sources (the collage
rule of 18 December). Heights: Mapzen/Tilezen terrarium tiles (studies/reference/fetch.py). What lies under the tiles
differs by country: USGS 3DEP 1/3 arc-second (about 10 m) in the United States, EU-DEM (about 25 to 30 m) in Spain,
France and Italy, SRTM (about 30 m) in Israel, South Africa, Australia and India. Licences: 3DEP public domain; EU-DEM
Copernicus (free use with attribution); SRTM public domain. The tiles themselves are served free on AWS (Open Data).

kind:
  east_dry     East's dry soft-rock hills (shale, sandstone, marl): badlands, gullied hills, ramblas
  east_lime    East's dry limestone hills and the causse: dry valleys, canyon edges, dolines
  crater       simple impact craters, about 1 km
"""

from __future__ import annotations

PLACES = [
    # ---- dry soft-rock hills: yardsticks
    dict(name="tabernas", kind="east_dry", role="yard", lat=37.035, lon=-2.405,
         note="Tabernas badlands, Almeria, Spain: Miocene marl and sandstone gullied into badlands, 0.23 m of rain"),
    dict(name="bardenas", kind="east_dry", role="yard", lat=42.175, lon=-1.47,
         note="Bardenas Reales, Navarra, Spain: clay and gypsum badlands under sandstone-capped mesas, 0.35 m of rain"),
    dict(name="gebas", kind="east_dry", role="yard", lat=37.915, lon=-1.43,
         note="Murcia badlands at Gebas, Spain: Miocene marl badlands below the Sierra Espuna, 0.3 m of rain"),
    dict(name="negev", kind="east_dry", role="yard", lat=30.86, lon=34.82,
         note="Negev highlands round Nahal Zin, Israel: chalk, marl and limestone, 0.09 m of rain"),
    dict(name="diablo", kind="east_dry", role="yard", fine=True, lat=37.10, lon=-121.30,
         note="Diablo Range east of San Jose, California: sandstone and shale hills to 1,000 m, 0.4 to 0.6 m of rain"),
    dict(name="john_day", kind="east_dry", role="yard", fine=True, lat=44.62, lon=-120.05,
         note="John Day country, eastern Oregon: soft tuff, mudstone and basalt-capped hills, 0.3 m of rain"),
    # ---- dry soft-rock hills: yardsticks with 10 m data (USGS 3DEP), for the fine measures (the lead's review, 19 December:
    # the Spanish and Negev data, 25 to 30 m, judge long waves only). Each is far from every source
    dict(name="badlands_sd", kind="east_dry", role="yard", fine=True, lat=43.86, lon=-102.25,
         note="Badlands of South Dakota by the Wall: soft mudstone and ash badlands, 0.4 m of rain"),
    dict(name="painted_desert", kind="east_dry", role="yard", fine=True, lat=35.08, lon=-109.78,
         note="Painted Desert, Arizona: Chinle mudstone badlands, 0.25 m of rain"),
    dict(name="mecca_hills", kind="east_dry", role="yard", fine=True, lat=33.62, lon=-115.98,
         note="Mecca Hills, California: folded sandstone and mudstone cut by dry washes, 0.08 m of rain"),
    dict(name="book_cliffs", kind="east_dry", role="yard", fine=True, lat=39.10, lon=-110.40,
         note="Mancos Shale badlands under the Book Cliffs near Woodside, Utah, 90 km from Caineville: 0.2 m of rain"),
    dict(name="panamint", kind="east_dry", role="yard", fine=True, lat=36.13, lon=-117.33,
         note="Panamint Range's western front and its fans over Panamint Valley, California: Basin and Range, 0.1 m of rain"),
    dict(name="zabriskie", kind="east_dry", role="yard", fine=True, inland=True, lat=36.42, lon=-116.80,
         note="Furnace Creek badlands round Zabriskie Point, Death Valley: lake-bed mudstone badlands, 0.05 m of rain"),
    # ---- dry soft-rock hills: sources
    dict(name="temblor", kind="east_dry", role="src", lat=35.32, lon=-119.78,
         note="Temblor Range, California: folded shale and sandstone, 0.2 to 0.3 m of rain, gullied hills to 1,200 m"),
    dict(name="salinas_gabilan", kind="east_dry", role="src", lat=36.10, lon=-120.75,
         note="Inner Coast Ranges south of Coalinga, California: sandstone and shale, 0.3 m of rain"),
    dict(name="ochoco", kind="east_dry", role="src", lat=44.55, lon=-120.55,
         note="Painted Hills and Mitchell, eastern Oregon: soft tuff and mudstone hills, 0.3 m of rain"),
    dict(name="ciervo", kind="east_dry", role="src", lat=36.62, lon=-120.62,
         note="Ciervo and Panoche Hills, California: Cretaceous and Tertiary shale badlands, 0.2 m of rain"),
    dict(name="caineville", kind="east_dry", role="src", lat=38.36, lon=-111.02,
         note="Mancos Shale badlands near Caineville, Utah: grey shale gullied under sandstone caps, 0.15 m of rain"),
    # ---- dry limestone: yardsticks (karst)
    dict(name="causse_mejean", kind="east_lime", role="yard", lat=44.24, lon=3.50,
         note="Causse Mejean and the Tarn gorge, France: Jurassic limestone plateau with dolines and dry valleys, 0.9 m of rain"),
    dict(name="murge", kind="east_lime", role="yard", lat=40.90, lon=16.45,
         note="Alta Murgia, Apulia, Italy: Cretaceous limestone upland with dolines and dry valleys (lame), 0.6 m of rain"),
    dict(name="gador", kind="east_lime", role="yard", lat=36.93, lon=-2.78,
         note="Sierra de Gador, Almeria, Spain: Triassic limestone and dolomite range with dolines on its top, 0.3 to 0.5 m of rain"),
    # ---- dry limestone: sources
    dict(name="hill_country", kind="east_lime", role="src", lat=29.85, lon=-99.70,
         note="Edwards Plateau's canyon edge, Texas Hill Country: limestone, 0.6 to 0.8 m of rain"),
    dict(name="devils_river", kind="east_lime", role="src", lat=29.95, lon=-100.95,
         note="Devils River country, west Texas: flat-bedded limestone cut by dry canyons, 0.45 m of rain"),
    dict(name="carlsbad", kind="east_lime", role="src", lat=32.20, lon=-104.40,
         note="Limestone hills round Carlsbad Caverns, New Mexico: Permian reef limestone cut by dry canyons, 0.35 m of rain"),
    # ---- craters: yardsticks only (the crater is a rule, not a stamp of a real one)
    dict(name="meteor", kind="crater", role="yard", lat=35.0275, lon=-111.0225, size_km=6.0,
         note="Meteor Crater (Barringer), Arizona: 1.19 km, about 50,000 years, in Kaibab limestone and Moenkopi sandstone"),
    dict(name="tswaing", kind="crater", role="yard", lat=-25.4085, lon=28.083, size_km=6.0,
         note="Tswaing, South Africa: 1.13 km, about 220,000 years, in granite, with a salt lake on its floor"),
    dict(name="wolfe_creek", kind="crater", role="yard", lat=-19.172, lon=127.795, size_km=6.0,
         note="Wolfe Creek, Western Australia: 0.88 km, about 120,000 years, in sandstone, half buried by sand, gypsum floor"),
    dict(name="lonar", kind="crater", role="yard", lat=19.976, lon=76.508, size_km=8.0,
         note="Lonar, India: 1.83 km, about 570,000 years, in Deccan basalt, with a saline lake"),
]


def places(kind=None, role=None):
    return [p for p in PLACES if (kind is None or p["kind"] == kind) and (role is None or p["role"] == role)]


def by_name(name):
    return next(p for p in PLACES if p["name"] == name)
