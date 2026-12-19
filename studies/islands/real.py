"""Fetch the islands' real yardsticks: heights (terrarium) and reef and land outlines (OpenStreetMap).

    python3 -m studies.islands.real [name ...]     ->  out/islands/real/<name>.npz (+ .png quick look)

Grid: the place's local equirectangular grid of studies/reference/fetch.py (row 0 north). Keys: h (m), sea, reef (OSM
natural=reef polygons), osm_land (OSM coastline rings, closed ones only), cell_m, native_res_m, zoom.
OSM is read through an Overpass mirror (`VANDIR_OVERPASS`, default maps.mail.ru); responses are cached in
out/islands/osm/. The OSM data is ODbL, (c) OpenStreetMap contributors.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

from studies.islands.places import PLACES
from studies.reference import fetch

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "islands" / "real"
OSM = ROOT / "out" / "islands" / "osm"
OVERPASS = os.environ.get("VANDIR_OVERPASS", "https://maps.mail.ru/osm/tools/overpass/api/interpreter")


def bbox(p):
    half_x = p["size_km"] * 500 / (fetch.M_PER_DEG_LON_EQ * math.cos(math.radians(p["lat"])))
    half_y = p["size_km"] * 500 / fetch.M_PER_DEG_LAT
    return p["lat"] - half_y, p["lon"] - half_x, p["lat"] + half_y, p["lon"] + half_x


def overpass(p):
    OSM.mkdir(parents=True, exist_ok=True)
    path = OSM / f"{p['name']}.json"
    if path.exists():
        return json.loads(path.read_text())
    s, w, n, e = bbox(p)
    q = (f'[out:json][timeout:120];(way["natural"="reef"]({s},{w},{n},{e});rel["natural"="reef"]({s},{w},{n},{e});'
         f'way["natural"="coastline"]({s},{w},{n},{e}););out geom;')
    url = OVERPASS + "?" + urllib.parse.urlencode({"data": q})
    for k in range(5):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "terrain-reference-fetch"})
            with urllib.request.urlopen(req, timeout=180, context=fetch.CTX) as r:
                data = json.loads(r.read())
            path.write_text(json.dumps(data))
            return data
        except Exception as ex:  # mirrors drop connections now and then
            print("overpass retry", k, ex, flush=True)
            time.sleep(5 * (k + 1))
    raise RuntimeError("overpass failed for " + p["name"])


def rings(ways):
    """Join way geometries (lists of (lat, lon)) end to end into rings; open chains are returned as they are."""
    segs = [list(w) for w in ways if len(w) >= 2]
    out = []
    while segs:
        ring = segs.pop()
        changed = True
        while changed and ring[0] != ring[-1]:
            changed = False
            for i, s in enumerate(segs):
                if s[0] == ring[-1]:
                    ring += s[1:]
                elif s[-1] == ring[-1]:
                    ring += s[::-1][1:]
                elif s[-1] == ring[0]:
                    ring = s[:-1] + ring
                elif s[0] == ring[0]:
                    ring = s[::-1][:-1] + ring
                else:
                    continue
                segs.pop(i)
                changed = True
                break
        out.append(ring)
    return out


def to_px(p, ring):
    lat = np.array([q[0] for q in ring])
    lon = np.array([q[1] for q in ring])
    cell = p["cell_m"]
    n = int(round(p["size_km"] * 1000 / cell))
    x = (lon - p["lon"]) * fetch.M_PER_DEG_LON_EQ * math.cos(math.radians(p["lat"])) / cell + n / 2
    y = -(lat - p["lat"]) * fetch.M_PER_DEG_LAT / cell + n / 2
    return list(zip(x, y))


def rasterise(p, data):
    n = int(round(p["size_km"] * 1000 / p["cell_m"]))
    reef = Image.new("L", (n, n), 0)
    land = Image.new("L", (n, n), 0)
    dr, dl = ImageDraw.Draw(reef), ImageDraw.Draw(land)
    geom = lambda el: [(g["lat"], g["lon"]) for g in el.get("geometry", []) if g]
    coast = []
    for el in data.get("elements", []):
        tags = el.get("tags", {})
        if el["type"] == "way" and tags.get("natural") == "reef":
            g = geom(el)
            if len(g) > 2 and g[0] == g[-1]:
                dr.polygon(to_px(p, g), fill=255)
        elif el["type"] == "relation" and tags.get("natural") == "reef":
            outer = [[(g["lat"], g["lon"]) for g in m.get("geometry", []) if g] for m in el.get("members", []) if m.get("role") == "outer"]
            inner = [[(g["lat"], g["lon"]) for g in m.get("geometry", []) if g] for m in el.get("members", []) if m.get("role") == "inner"]
            for r in rings(outer):
                if len(r) > 2 and r[0] == r[-1]:
                    dr.polygon(to_px(p, r), fill=255)
            for r in rings(inner):
                if len(r) > 2 and r[0] == r[-1]:
                    dr.polygon(to_px(p, r), fill=0)
        elif el["type"] == "way" and tags.get("natural") == "coastline":
            coast.append(geom(el))
    rs = rings(coast)
    if any(len(r) > 2 and r[0] != r[-1] for r in rs):              # the coast runs out of the box: OSM land is not usable
        return np.array(reef) > 0, np.zeros((n, n), bool)
    for r in rs:
        if len(r) > 2 and r[0] == r[-1]:
            dl.polygon(to_px(p, r), fill=255)
    return np.array(reef) > 0, np.array(land) > 0


def fetch_place(p):
    q = dict(name=p["name"], lat=p["lat"], lon=p["lon"], width_km=p["size_km"], height_km=p["size_km"], cell_m=p["cell_m"])
    r = fetch.build(q, 6, fetch.Stats())
    h = r["height"].astype(np.float32)
    reef, osm_land = rasterise(p, overpass(p))
    sea = (r["sea_filled"] | (h <= 0.0)) & ~osm_land
    if osm_land.sum() > 0.05 * (~sea).sum():          # closed OSM coastline rings are the better shore: the coarse sea fill
        sea = ~osm_land                                 # reads blocks of 'land' round small islands
        h = np.where(sea, np.minimum(h, -0.5), np.maximum(h, 0.5))
    return dict(h=h, sea=sea, reef=reef, osm_land=osm_land, cell_m=np.float32(p["cell_m"]), zoom=r["zoom"],
                native_res_m=r["native_res_m"])


def main(names):
    from sim import maps
    import matplotlib.pyplot as plt

    OUT.mkdir(parents=True, exist_ok=True)
    for p in PLACES:
        if names and p["name"] not in names:
            continue
        t0 = time.time()
        d = fetch_place(p)
        np.savez_compressed(OUT / f"{p['name']}.npz", **d)
        h, sea = d["h"], d["sea"]
        img = maps.relief(np.where(sea, np.minimum(h, -0.5), h), sea, float(p["cell_m"]), top=float(max(np.nanmax(h), 600)))
        img = np.asarray(img, np.float32)
        if img.max() > 1.5:
            img = img / 255.0
        img[d["reef"] & sea] = 0.6 * img[d["reef"] & sea] + 0.4 * np.array([0.95, 0.55, 0.45])[: img.shape[2]] if img.shape[2] == 3 else img[d["reef"] & sea]
        step = max(1, h.shape[0] // 1200)
        plt.imsave(OUT / f"{p['name']}.png", np.clip(img[::step, ::step], 0, 1))
        print(p["name"], "zoom", int(d["zoom"]), "native", round(float(d["native_res_m"]), 1), "m; top", round(float(np.nanmax(h))),
              "m; land", round(float((~sea).mean() * p["size_km"] ** 2), 1), "km2; reef", round(float(d["reef"].mean() * p["size_km"] ** 2), 1),
              "km2;", round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
