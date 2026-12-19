"""Pictures and read-back checks for the West test tile (render/tile.py).

    python3 -m render.tile pictures OUT_DIR PICTURE_DIR SMALL_DIR    # maps and an oblique view
    python3 -m render.tile verify OUT_DIR [OUT.json]                 # region files read back and checked
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from . import anvil, chunks
from .tile import WATER_TOP, Blocks, box_blocks, detached_water, regions

# Approximate top-down colours of the blocks (Minecraft's map colours, lightened where they read too dark)
COLOUR = {
    "grass_block": (105, 148, 64), "podzol": (122, 88, 52), "moss_block": (88, 120, 50), "coarse_dirt": (119, 85, 59), "packed_mud": (142, 106, 79),
    "rooted_dirt": (144, 103, 76), "dirt": (134, 96, 67), "mud": (60, 57, 60), "clay": (160, 166, 179),
    "sand": (219, 207, 163), "gravel": (136, 126, 126), "stone": (125, 125, 125), "andesite": (136, 136, 137),
    "diorite": (188, 188, 188), "granite": (149, 103, 85), "tuff": (108, 109, 102), "deepslate": (80, 80, 82),
    "cobblestone": (120, 120, 120), "cobbled_deepslate": (77, 77, 80), "calcite": (223, 224, 220),
    "sandstone": (216, 203, 155), "smooth_sandstone": (223, 214, 170), "smooth_basalt": (72, 72, 78),
    "basalt": (80, 81, 86),  "snow_block": (249, 254, 254), "bedrock": (60, 60, 60),
}
PLANT = {"leaf_litter": (139, 100, 50), "fern": (70, 120, 45), "large_fern": (70, 120, 45), "short_grass": (110, 160, 70),
         "tall_grass": (110, 160, 70), "bush": (60, 105, 40), "wildflowers": (230, 210, 80), "moss_carpet": (88, 120, 50),
         "dandelion": (240, 220, 40), "blue_orchid": (60, 160, 220), "short_dry_grass": (190, 170, 110),
         "tall_dry_grass": (190, 170, 110)}


def _short(name):
    return name.split(":")[-1].split("[")[0]


def assemble(out_dir, cfg, ring=True):
    """Core arrays of every written region stitched together: dict of (ny, nx) arrays and the block origin."""
    inner, rr = regions(cfg)
    regs = inner + (rr if ring else [])
    rx0 = min(r[0] for r in regs)
    rz0 = min(r[1] for r in regs)
    nxr = max(r[0] for r in regs) - rx0 + 1
    nzr = max(r[1] for r in regs) - rz0 + 1
    out = {}
    snames = list(cfg["styles"])
    for rx, rz in regs:
        d = dict(np.load(Path(out_dir) / "cols" / f"r.{rx}.{rz}.npz"))
        u, inv = np.unique(d["style"], return_inverse=True)
        d["style"] = np.array([snames.index(str(v)) for v in u], np.uint8)[inv.reshape(512, 512)]
        for k in ("top", "wtop", "flow", "surf", "plant", "style", "unit"):
            if k not in out:
                out[k] = np.zeros((nzr * 512, nxr * 512), d[k].dtype)
            out[k][(rz - rz0) * 512:(rz - rz0 + 1) * 512, (rx - rx0) * 512:(rx - rx0 + 1) * 512] = d[k]
    out["style_names"] = snames
    return out, rx0 * 512, rz0 * 512


def colour_map(a, B, shade=None):
    names = [_short(B.name(i)) for i in range(len(B.states))]
    lut = np.array([COLOUR.get(n, (255, 0, 255)) for n in names], np.float32)
    plut = np.array([PLANT.get(n, (0, 0, 0)) for n in names], np.float32)
    rgb = lut[a["surf"]]
    pl = a["plant"]
    has = (pl > 0) & (plut[pl].sum(-1) > 0)
    rgb[has] = 0.55 * rgb[has] + 0.45 * plut[pl][has]
    depth = (a["wtop"].astype(np.int32) - a["top"]).astype(np.float32)
    wet = depth > 0
    wc = np.array([62, 104, 180], np.float32)
    t = np.clip(0.55 + depth / 25.0, 0.55, 0.92)[..., None]
    rgb[wet] = (1 - t[wet]) * rgb[wet] + t[wet] * wc
    rgb[a["flow"] > 0] = (150, 190, 235)
    if shade is not None:
        rgb = rgb * (0.55 + 0.6 * shade[..., None])
    return np.clip(rgb, 0, 255).astype(np.uint8)


def hillshade(z, az=315, alt=45, dx=1.0, exag=1.0):
    gy, gx = np.gradient(z.astype(np.float64) * exag, dx)
    slope = np.arctan(np.hypot(gx, gy))
    aspect = np.arctan2(-gx, gy)
    a, e = np.radians(az), np.radians(alt)
    s = np.sin(e) * np.cos(slope) + np.cos(e) * np.sin(slope) * np.cos(a - aspect - np.pi / 2)
    return np.clip(s, 0, 1)


def oblique(top, rgb, step=2, elev_deg=32, exag=1.0, haze=(200, 214, 230)):
    """A view from the south looking north at true height: rows far (north) to near (south), painted with a
    y-buffer per column."""
    z = top[::step, ::step].astype(np.float64) - WATER_TOP
    c = rgb[::step, ::step].astype(np.float32)
    ny, nx = z.shape
    e = np.radians(elev_deg)
    v = (np.arange(ny)[:, None] * np.sin(e) - z / step * exag * np.cos(e))
    v = v - v.min() + 10
    Hh = int(np.ceil(v.max())) + 10
    img = np.zeros((Hh, nx, 3), np.float32)
    img[:] = haze
    ymin = np.full(nx, Hh, np.int64)
    cols = np.arange(nx)
    for r in range(ny - 1, -1, -1):                                # near to far
        vr = np.floor(v[r]).astype(np.int64)
        fog = 0.35 * (1 - r / ny) ** 1.5                            # light haze with distance
        col = c[r] * (1 - fog) + np.array(haze) * fog
        k = 0
        while True:
            m = ymin - 1 - k >= vr
            if not m.any():
                break
            img[ymin[m] - 1 - k, cols[m]] = col[m]
            k += 1
        ymin = np.minimum(ymin, vr)
    img = img[:int(np.floor(v[-1].min())) + 1]                     # drop the cut face below the near edge
    return np.clip(img, 0, 255).astype(np.uint8)


def _save(img, path, maxw=None):
    from PIL import Image
    im = Image.fromarray(img)
    if maxw and im.width > maxw:
        im = im.resize((maxw, int(im.height * maxw / im.width)), Image.LANCZOS)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    im.save(path, quality=88)


def pictures(out_dir, pic_dir, small_dir, cfg, tile_path, places=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from PIL import Image, ImageDraw

    B = Blocks(cfg)
    a, X0, Z0 = assemble(out_dir, cfg, ring=True)
    bx0, bz0, bx1, bz1 = box_blocks(cfg)
    c0, r0 = bx0 - X0, bz0 - Z0
    box = np.s_[r0:r0 + bz1 - bz0, c0:c0 + bx1 - bx0]
    top = a["top"].astype(np.int32)
    sh = hillshade(top)
    rgb_all = colour_map(a, B, sh)
    rgb = rgb_all[box]
    pic_dir, small_dir = Path(pic_dir), Path(small_dir)
    pic_dir.mkdir(parents=True, exist_ok=True)
    small_dir.mkdir(parents=True, exist_ok=True)
    pfile = Path(out_dir) / "places.json"
    if places is None:
        places = json.loads(pfile.read_text()) if pfile.exists() else []

    # 1. surface map with a grid every 512 blocks and the places
    im = Image.fromarray(rgb)
    dr = ImageDraw.Draw(im)
    for k in range(0, 4097, 512):
        dr.line([(k, 0), (k, 4096)], fill=(255, 255, 255), width=2)
        dr.line([(0, k), (4096, k)], fill=(255, 255, 255), width=2)
    for p in places:
        x, z = p["x"] - bx0, p["z"] - bz0
        dr.ellipse([x - 22, z - 22, x + 22, z + 22], outline=(255, 30, 30), width=6)
        dr.text((x + 28, z - 20), p["label"], fill=(255, 255, 255))
    im.save(pic_dir / "tile_surface_full.jpg", quality=90)
    _save(np.asarray(im), small_dir / "tile_surface.jpg", 1400)
    # legend of surface blocks with shares
    surf = a["surf"][box]
    ids, cnt = np.unique(surf, return_counts=True)
    order = np.argsort(-cnt)
    fig, ax = plt.subplots(figsize=(6, 7))
    for i, j in enumerate(order[:22]):
        n = _short(B.name(int(ids[j])))
        ax.add_patch(plt.Rectangle((0, -i), 0.8, 0.8, color=np.array(COLOUR.get(n, (255, 0, 255))) / 255))
        ax.text(1.0, -i + 0.3, f"{n}  {100 * cnt[j] / surf.size:.1f}%", fontsize=10)
    ax.set_xlim(0, 6)
    ax.set_ylim(-22, 1)
    ax.axis("off")
    ax.set_title("Top block, share of the tile (water shown over its floor)")
    fig.savefig(pic_dir / "tile_surface_legend.png", dpi=90, bbox_inches="tight")
    fig.savefig(small_dir / "tile_surface_legend.png", dpi=70, bbox_inches="tight")
    plt.close(fig)

    # 2. shaded relief: 1 m beside 8 m, whole box and a 1 km close-up
    T = np.load(tile_path)
    tx0, tz0 = int(T["x0"]), int(T["z0"])
    cs = np.s_[(bz0 - tz0) // 8:(bz1 - tz0) // 8, (bx0 - tx0) // 8:(bx1 - tx0) // 8]
    h8 = T["h"][cs].astype(np.float64)
    oc8 = T["ocean"][cs]
    z1 = np.maximum(top[box], WATER_TOP).astype(np.float64)
    z8 = np.maximum(h8, 0)
    def relief(z, dx, water):
        s = hillshade(z, dx=dx)
        base = plt.cm.terrain(np.clip((z - 0) / 520 * 0.75 + 0.25, 0.25, 1.0))[..., :3]
        rgb_ = base * (0.45 + 0.65 * s[..., None])
        rgb_[water] = np.array([70, 115, 185]) / 255
        return (np.clip(rgb_, 0, 1) * 255).astype(np.uint8)
    r1 = relief(z1, 1.0, a["wtop"][box] > a["top"][box])
    r8 = relief(z8, 8.0, oc8 | (T["riv_lake"][cs]))
    r8_up = np.asarray(Image.fromarray(r8).resize((4096, 4096), Image.NEAREST))
    side = np.concatenate([r8_up[::2, ::2], np.full((2048, 24, 3), 255, np.uint8), r1[::2, ::2]], 1)
    _save(side, pic_dir / "tile_relief_8m_vs_1m_full.jpg")
    _save(side, small_dir / "tile_relief_8m_vs_1m.jpg", 1600)
    # close-up 1 km
    cz, cx = (places[0]["z"] - bz0, places[0]["x"] - bx0) if places else (2048, 2048)
    cz, cx = int(np.clip(cz, 512, 3584)), int(np.clip(cx, 512, 3584))
    win = np.s_[cz - 512:cz + 512, cx - 512:cx + 512]
    close = np.concatenate([r8_up[win], np.full((1024, 16, 3), 255, np.uint8), r1[win]], 1)
    _save(close, pic_dir / "tile_relief_closeup_full.jpg")
    _save(close, small_dir / "tile_relief_closeup.jpg", 1600)
    # close-up of the surface map at the same place
    _save(rgb[win], pic_dir / "tile_surface_closeup_full.jpg")
    _save(rgb[win], small_dir / "tile_surface_closeup.jpg", 900)

    # 3. oblique views: the whole box from the south, and the river mouth close
    ob = oblique(top[box], rgb, step=2, elev_deg=30)
    _save(ob, pic_dir / "tile_oblique_full.jpg")
    _save(ob, small_dir / "tile_oblique.jpg", 1600)
    ob2 = oblique(top[box][win], rgb[win], step=1, elev_deg=28)
    _save(ob2, pic_dir / "tile_oblique_closeup_full.jpg")
    _save(ob2, small_dir / "tile_oblique_closeup.jpg", 1400)

    # 4. where the box sits: the 8 m harbour tile with the box, the ring and New Vanton's site
    hh = T["h"][::4, ::4].astype(np.float64)
    s = hillshade(np.maximum(hh, 0), dx=32)
    fig, ax = plt.subplots(figsize=(10, 10))
    ext = [tx0 / 1000, (tx0 + T["h"].shape[1] * 8) / 1000, (tz0 + T["h"].shape[0] * 8) / 1000, tz0 / 1000]
    ax.imshow(s, cmap="gray", extent=ext)
    ax.imshow(np.ma.masked_where(~T["ocean"][::4, ::4], hh), cmap="Blues_r", extent=ext, vmin=-120, vmax=10, alpha=0.85)
    ax.add_patch(plt.Rectangle((bx0 / 1000, bz0 / 1000), (bx1 - bx0) / 1000, (bz1 - bz0) / 1000, fill=False, ec="r", lw=2))
    rg = cfg["box"]["ring_regions"] * 0.512
    ax.add_patch(plt.Rectangle((bx0 / 1000 - rg, bz0 / 1000 - rg), (bx1 - bx0) / 1000 + 2 * rg, (bz1 - bz0) / 1000 + 2 * rg,
                               fill=False, ec="orange", lw=1, ls="--"))
    ax.plot([-80.0], [-30.5], "y*", ms=16)
    ax.text(-79.8, -30.7, "New Vanton's site", color="y", fontsize=11)
    ax.text(bx0 / 1000, bz0 / 1000 - 0.25, "test tile (red), hand-over ring (orange)", color="r", fontsize=11)
    ax.set_xlim(-90, -68)
    ax.set_ylim(-17, -39)
    ax.set_xlabel("world km east")
    ax.set_ylabel("world km south")
    ax.set_title("Where the test tile sits: New Vanton's harbour, 8 m regional pass")
    fig.savefig(pic_dir / "tile_location.jpg", dpi=110, bbox_inches="tight")
    fig.savefig(small_dir / "tile_location.jpg", dpi=70, bbox_inches="tight")
    plt.close(fig)


# ----------------------------------------------------------------------------------------------------- verify
def verify(out_dir, out_json, cfg, tile_path, chunks_per_region=24, seed=3):
    """Decode chunks from the written region files and check them against what the writer meant (cols/*.npz) and
    against the 8 m tile."""
    B = Blocks(cfg)
    inner, ring = regions(cfg)
    rng = np.random.default_rng(seed)
    res = {"regions": 0, "chunks": 0, "columns": 0, "top_ok": 0, "water_ok": 0, "surf_ok": 0, "bedrock_ok": 0,
           "palette_unknown": [], "fail_examples": []}
    names_used = set()
    known = {_short(B.name(i)) for i in range(len(B.states))}
    t0 = time.time()
    for rx, rz in inner + ring:
        f = Path(out_dir) / "region" / anvil.region_name(rx, rz)
        cols = np.load(Path(out_dir) / "cols" / f"r.{rx}.{rz}.npz")
        raw = anvil.read_region(f)
        res["regions"] += 1
        picks = [tuple(p) for p in rng.integers(0, 32, (chunks_per_region, 2))]
        for (lx, lz) in picks:
            ch = chunks.decode_chunk(raw[(lx, lz)])
            res["chunks"] += 1
            for sec in ch["sections"].values():
                names_used.update(_short(n) for n in sec[0])
            for _ in range(8):
                x, z = (int(v) for v in rng.integers(0, 16, 2))
                gx, gz = lx * 16 + x, lz * 16 + z
                want_top = int(cols["top"][gz, gx])
                want_w = int(cols["wtop"][gz, gx])
                res["columns"] += 1
                got_top = chunks.block_at(ch, x, want_top, z)
                above = chunks.block_at(ch, x, want_top + 1, z)
                ok_top = got_top not in ("minecraft:air", "minecraft:water") and \
                    _short(got_top) == _short(B.name(int(cols["surf"][gz, gx])))
                res["top_ok"] += ok_top
                res["surf_ok"] += ok_top
                if want_w > want_top:
                    ok_w = chunks.block_at(ch, x, want_w, z).startswith("minecraft:water") or \
                        chunks.block_at(ch, x, want_w, z) == "minecraft:seagrass"
                    ok_w &= not chunks.block_at(ch, x, want_w + 1, z).startswith("minecraft:water") or int(cols["flow"][gz, gx]) > 0
                else:
                    ok_w = not above.startswith("minecraft:water")
                res["water_ok"] += bool(ok_w)
                res["bedrock_ok"] += chunks.block_at(ch, x, chunks.MIN_Y, z) == "minecraft:bedrock"
                if not (ok_top and ok_w) and len(res["fail_examples"]) < 20:
                    res["fail_examples"].append([rx * 512 + gx, want_top, rz * 512 + gz, got_top, above])
    res["palette_unknown"] = sorted(names_used - known)
    res["names_used"] = sorted(names_used)
    res["decode_s"] = time.time() - t0

    # against the 8 m tile: mean ground per 8 m cell, box only, land cells away from channels
    a, X0, Z0 = assemble(out_dir, cfg, ring=False)
    T = np.load(tile_path)
    tx0, tz0 = int(T["x0"]), int(T["z0"])
    bx0, bz0, bx1, bz1 = box_blocks(cfg)
    cs = np.s_[(bz0 - tz0) // 8:(bz1 - tz0) // 8, (bx0 - tx0) // 8:(bx1 - tx0) // 8]
    h8 = T["h"][cs].astype(np.float64)
    top = a["top"].astype(np.float64) - WATER_TOP
    m1 = top.reshape(512, 8, 512, 8).mean(axis=(1, 3))
    land8 = (h8 > 2) & ~T["ocean"][cs] & (T["riv_class"][cs] == 0)
    d = (m1 - h8)[land8]
    res["vs_8m_land"] = {"cells": int(land8.sum()), "median_m": float(np.median(d)), "mean_abs_m": float(np.abs(d).mean()),
                         "p99_abs_m": float(np.percentile(np.abs(d), 99)), "max_abs_m": float(np.abs(d).max())}
    sea8 = T["ocean"][cs]
    wt = a["wtop"].reshape(512, 8, 512, 8)
    sea_ok = (wt[sea8.nonzero()[0], :, sea8.nonzero()[1], :] == WATER_TOP).mean() if sea8.any() else 1.0
    res["sea_cells_water_top_62_share"] = float(sea_ok)
    # water that touches air sideways at the same height (would spill when updated)
    wtop, tp, fl = a["wtop"].astype(np.int32), a["top"].astype(np.int32), a["flow"]
    surf_y = np.where(fl > 0, wtop + 1, wtop)
    wet = wtop > tp
    leaks = 0
    for dz, dx in ((0, 1), (0, -1), (1, 0), (-1, 0)):
        nb_top = np.roll(np.roll(np.maximum(tp, wtop) + (fl > 0), dz, 0), dx, 1)
        nb_wet = np.roll(np.roll(wet, dz, 0), dx, 1)
        leak = wet & ~nb_wet & (np.roll(np.roll(tp, dz, 0), dx, 1) < surf_y)
        leak[[0, -1], :] = False
        leak[:, [0, -1]] = False
        leaks += int(leak.sum())
    res["water_faces_open_to_air"] = leaks
    # seams between regions: steps across region lines against steps inside
    dzs = np.abs(np.diff(tp, axis=1))
    cols_seam = np.arange(511, tp.shape[1] - 1, 512)
    res["seam_step_p99"] = float(np.percentile(dzs[:, cols_seam], 99))
    res["inside_step_p99"] = float(np.percentile(dzs, 99))
    res["seam_step_max"] = int(dzs[:, cols_seam].max())
    sid = lambda nm: a["style_names"].index(nm) if nm in a["style_names"] else -1
    ox_m, pan_m = a["style"] == sid("oxbow_bed"), a["style"] == sid("marsh_pan")
    n_all = len(detached_water(wtop, tp))
    det_ox = detached_water(wtop, tp, allowed=ox_m)
    det = detached_water(wtop, tp, allowed=ox_m | pan_m)
    res["oxbow_bodies_allowed"] = n_all - len(det_ox)
    res["marsh_pans_allowed"] = len(det_ox) - len(det)
    pans = [d[0] for d in det_ox if pan_m[d[1][0]:d[1][1], d[1][2]:d[1][3]].any()]
    res["marsh_pan_blocks_min_max"] = [min(pans), max(pans)] if pans else []
    res["detached_water_bodies"] = len(det)
    res["detached_water_over_50"] = sum(d[0] > 50 for d in det)
    res["detached_water_blocks"] = int(sum(d[0] for d in det))
    res["detached_water_largest"] = [[d[0], X0 + d[1][2], Z0 + d[1][0], d[2], d[3]] for d in det[:12]]
    res["grass_under_water"] = int(((a["surf"] == B["grass_block"]) & wet).sum())
    styles, cnt = np.unique(a["style"], return_counts=True)
    res["style_share"] = {a["style_names"][int(s)]: round(float(c) / a["style"].size, 4) for s, c in zip(styles, cnt)}
    sids, scnt = np.unique(a["surf"], return_counts=True)
    res["top_block_share"] = {_short(B.name(int(s))): round(float(c) / a["surf"].size, 4) for s, c in zip(sids, scnt)}
    pids, pcnt = np.unique(a["plant"], return_counts=True)
    res["plant_share"] = {_short(B.name(int(s))): round(float(c) / a["plant"].size, 4) for s, c in zip(pids, pcnt) if s}
    res["box_top_y"] = [int(tp.min()), int(tp.max())]
    res["flowing_blocks"] = int((fl > 0).sum())
    res["water_share"] = float(wet.mean())
    if out_json:
        Path(out_json).write_text(json.dumps(res, indent=1))
    print(json.dumps({k: v for k, v in res.items() if k not in ("names_used",)}, indent=1))
    if res["detached_water_over_50"]:
        raise SystemExit(f"FAIL: {res['detached_water_over_50']} water bodies over 50 blocks are not joined to the sea, "
                         f"the rivers or a lake (only old cut-off loops may stand alone): {res['detached_water_largest']}")
    return res
