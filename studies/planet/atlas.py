"""The map set of the planet pass: the whole world and a close-up of each landmass.

    python3 -m studies.planet.atlas            ->  out/planet/maps/*.jpg
    python3 -m studies.planet.atlas 128        (use the 128 m run)

Natural colour is land cover from the simulated climate over shaded relief. Relief is height tints.
Geology is the rock at the surface. Rainfall is metres a year.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

from sim import maps
from sim.tectonics import ROOT, load_config

OUT = ROOT / "out" / "planet" / "maps"
# close-ups: x0, x1, y0, y1 in world km, and the real places to hold them against
VIEWS = {
    "north": ((-92, -28, -92, -34), "North: alpine fjord coast. Compare western Norway, south-east Alaska"),
    "west": ((-88, -42, -48, -6), "West: the coastal range and New Vanton's inlet. Compare Vancouver Island, Brittany"),
    "vincentia": ((-110, -92, -36, -14), "New Vincentia: a small old volcanic island in two pieces. Compare St Kitts and Nevis"),
    "east": ((-16, 66, -54, 34), "East: Western Europe in small. Alpine chain, dry basin, old massif, scarplands, limestone south"),
    "southwest": ((-104, -42, -10, 46), "South-west: a hotspot volcano. Compare Madeira, Tenerife, Gran Canaria"),
    "arc": ((-106, 98, 44, 130), "The island arc, laid out on the pattern of the Lesser Antilles at about a quarter of their length"),
    "arc_west": ((-102, -8, 62, 124), "The arc, west: high volcanic islands, the islet swarm, the lone coral island. Compare Grenada to Martinique, Barbados"),
    "arc_east": ((-6, 92, 46, 110), "The arc, east: the two-part island, then volcanoes inside and limestone islands on banks outside. Compare Guadeloupe to Anguilla"),
}


def main(dx: int = 64):
    d = np.load(ROOT / "out" / "planet" / f"L0_{dx}.npz")
    cfg = load_config()
    colours = [u["colour"] for u in cfg["rock"]["units"].values()]
    x0, z0 = float(d["x0"]) / 1000, float(d["z0"]) / 1000
    OUT.mkdir(parents=True, exist_ok=True)

    def crop(box):
        if box is None:
            return (slice(None), slice(None))
        a, b, c, e = box
        return (slice(max(0, int((c - z0) * 1000 / dx)), int((e - z0) * 1000 / dx)), slice(max(0, int((a - x0) * 1000 / dx)), int((b - x0) * 1000 / dx)))

    def draw(kind, sl):
        g = lambda k: d[k][sl]
        h = g("h")
        oc = h < 0
        if kind == "natural":
            return maps.natural(h, oc, g("rain"), g("temp"), g("q"), g("surf"), dx, sed=g("sed"), units=g("units"),
                                unit_names=list(cfg["rock"]["units"]), lat=g("lat"),
                                boost=cfg["run"].get("river_boost"))
        if kind == "relief":
            return maps.relief(h, oc, dx, top=2000.0, q=g("q"), surf=g("surf"))
        if kind == "geology":
            return maps.geology(g("units"), g("sed"), h, oc, dx, colours, cfg["rock"]["alluvium_colour"])
        return maps.rainfall(g("rain"), h, oc, dx)

    note = "PROPOSAL, planet pass at %d m per pixel. Coasts, rivers, relief and ice-age carving are simulated." % dx
    for kind in ("natural", "relief", "geology", "rainfall"):
        img = draw(kind, crop(None))[::2, ::2] if dx <= 64 else draw(kind, crop(None))
        maps.save(img, OUT / f"world_{kind}.jpg", f"Vandir II: the world, {kind}", (2 if dx <= 64 else 1) * dx / 1000, d["lat"][::(2 if dx <= 64 else 1), 0], note)
    for name, (box, title) in VIEWS.items():
        sl = crop(box)
        for kind in ("natural", "relief", "geology"):
            maps.save(draw(kind, sl), OUT / f"{name}_{kind}.jpg", title + f" ({kind})", dx / 1000, d["lat"][sl][:, 0], note)
    names = list(d["lands"])
    land = d["h"] > 0
    lines = ["land, km2, highest m, share under 200 m, 200-500, 500-1000, over 1000"]
    for i, n in enumerate(names):
        hh = d["h"][land & (d["land_id"] == i)]
        lines.append(f"{n}, {hh.size * dx * dx / 1e6:.0f}, {hh.max():.0f}, {(hh < 200).mean():.2f}, {((hh >= 200) & (hh < 500)).mean():.2f}, {((hh >= 500) & (hh < 1000)).mean():.2f}, {(hh >= 1000).mean():.2f}")
    hh = d["h"][land]
    lines.append(f"all, {hh.size * dx * dx / 1e6:.0f}, {hh.max():.0f}, {(hh < 200).mean():.2f}, {((hh >= 200) & (hh < 500)).mean():.2f}, {((hh >= 500) & (hh < 1000)).mean():.2f}, {(hh >= 1000).mean():.2f}")
    (OUT / "numbers.csv").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 64)
