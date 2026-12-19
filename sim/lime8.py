"""Limestone islands at 8 m: tabular plateaus, barrancs, calas and cliffs (PROPOSAL, iteration 8).

    python3 -m sim.lime8 out/region/L1_<name>.npz      ->  L1_<name>_lime.npz (then sim/reef8.py runs on that)

The regional pass erodes limestone like any rock, so a limestone island comes out a smooth dome with faint gullies. Real
limestone islands in a dry climate (Menorca's south, Malta, Mallorca's Migjorn, Cayman Brac) are different, because
limestone drains underground and fails in vertical joints:

- the surface is a tabular plateau: interfluves stay flat (the beds are near horizontal), slopes are short;
- the few streams that run in floods cut narrow, winding, steep-walled canyons (barrancs) 30 to 80 m deep with flat
  floors, deepening downstream (Barranc d'Algendar, Menorca: 70 m deep, walls 60 to 90 degrees, floor 20 to 60 m);
- where a barranc reaches the sea it was drowned by the sea's rise: a cala, a narrow inlet 50 to 200 m wide and a few
  hundred metres long (Cala Galdana, Cala Macarella);
- exposed coasts are cliffed: the plateau runs to the edge and drops (Malta's Dingli cliffs, 250 m; Menorca's south
  coast, 20 to 40 m).

The step reads the 8 m tile, works only on land whose rock is limestone (or chalk), and keeps the 64 m shape: the
plateau is the island's own height smoothed at its large scale, barrancs follow the tile's own drainage, calas
continue the barranc floors below the sea. Settings: `lime8:` in config/islands.yaml.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[1]


def smoothstep(t):
    t = np.clip(t, 0.0, 1.0)
    return t * t * (3 - 2 * t)


def flow_area(h, sea, dx):
    """Drainage area (km2) on the priority-flooded ground, D8."""
    from studies.planet import metrics as mt
    from studies.relief.common import pflood
    old = mt.DX
    mt.DX = float(dx)
    try:
        out = sea.copy()
        out[0], out[-1], out[:, 0], out[:, -1] = True, True, True, True
        hf = np.where(sea, np.minimum(h, 0), pflood(np.where(sea, np.minimum(h, 0), h).astype(np.float64), out, dx))
        F = mt.fields(hf, sea)
    finally:
        mt.DX = old                                                   # a module-wide setting: put back for other users
    return F["area"], F["rec"]


def build(d, c, log=print):
    h0 = d["h"].astype(np.float64)
    dx = float(d["dx"])
    sea = d["ocean"].astype(bool) | ((d["h"] < 0) & (d["surf"] <= 0.05))
    land = ~sea
    names = list(yaml.safe_load(open(ROOT / "config" / "planet.yaml"))["rock"]["units"].keys())
    lime = np.isin(d["units"], [names.index(n) for n in c["rocks"] if n in names])
    lime = ndi.maximum_filter(lime, size=9) & land                       # fill and soil over limestone count as limestone
    # only islands mostly of limestone
    lab, n = ndi.label(land)
    share = ndi.mean(lime.astype(np.float32), lab, np.arange(1, n + 1)) if n else np.zeros(0)
    keep = np.concatenate([[False], share > 0.5])[lab]
    if not keep.any():
        log("lime8: no limestone island on this tile")
        return h0.astype(np.float32), d["ocean"], {}
    ny, nx = h0.shape
    X, Y = np.meshgrid(float(d["x0"]) + (np.arange(nx) + 0.5) * dx, float(d["z0"]) + (np.arange(ny) + 0.5) * dx)
    from studies.relief.common import gradient_noise
    h = h0.copy()
    ds = ndi.distance_transform_edt(land) * dx                            # inland distance from the shore

    # 1. the tabular plateau: the island's own heights in benches (near-flat treads on the beds, short risers between),
    # smoothed first so the treads are broad; nothing is lifted above the ground's own large-scale height
    bench = c["bench_m"]
    hs = ndi.gaussian_filter(np.where(keep, h0, 0.0), c["plateau_smooth_m"] / dx)
    frac = (hs % bench) / bench
    benched = np.floor(hs / bench) * bench + bench * smoothstep(frac) ** 4
    target = c["plateau_share"] * benched + (1 - c["plateau_share"]) * h0
    rim = smoothstep(ds / c["edge_m"])
    h = np.where(keep & (h0 > 0), np.maximum(h0 + (target - h0) * rim, 0.5), h)

    # 2. barrancs along the tile's own drainage, deepening downstream. On a smooth dome D8 flow gathers into a few lines
    # 800 m and more apart; Menorca's Migjorn barrancs are 300 to 600 m apart because they follow joints in the slab.
    # So the drainage is found on the ground with shallow furrows along the map's two joint sets (`rock: joints:` in
    # config/planet.yaml), each set weighted by how near its strike lies to the local downslope direction; the furrows only steer
    # the flow, the ground itself is cut by the barrancs alone.
    # the plateau's own rough micro-relief (the lidar shows 2 to 5 m of knolls and hollows on the Migjorn slab): put on the
    # ground, so the drainage found on it branches like the real barrancs instead of running down the dome's fall lines
    if c["rough_m"] > 0:
        from studies.relief.common import fbm
        rough = c["rough_m"] * fbm(X, Y, c["rough_wl_m"], 24.0, 2.0, 81) * smoothstep(ds / 80.0) * keep
        h = np.where(keep & (h > 0), np.maximum(h + rough, 0.5), h)
    guide = h
    if c["joint_furrow_m"] > 0:
        az = yaml.safe_load(open(ROOT / "config" / "planet.yaml"))["rock"]["joints"]["azimuths_deg"]
        hs_ = ndi.gaussian_filter(np.where(keep, h, 0.0), c["joint_dip_smooth_m"] / dx)
        gy, gx = np.gradient(hs_, dx)
        gn = np.hypot(gx, gy) + 1e-9
        furrow, wsum = np.zeros_like(h), np.zeros_like(h)
        sp = c["joint_spacing_m"]
        for k, a in enumerate(az):
            sx_, sy_ = np.cos(np.radians(a)), np.sin(np.radians(a))           # strike
            u = -X * sy_ + Y * sx_                                              # across the strike
            t = X * sx_ + Y * sy_                                               # along it
            u = u + c["joint_wander_m"] * gradient_noise(X, Y, 900.0, 70 + k) / 0.3 \
                + 0.3 * sp * gradient_noise(t, np.full_like(t, 37.0 * k), 2000.0, 72 + k) / 0.3   # uneven spacing
            dist = np.abs(((u / sp) % 1.0) - 0.5) * sp                          # to the nearest joint line
            f = 1 - smoothstep(dist / c["joint_width_m"])
            w = (np.abs(gx * sx_ + gy * sy_) / gn) ** 4                         # strike along the dip
            furrow += w * f
            wsum += w
        furrow = furrow / np.maximum(wsum, 1e-6)
        guide = np.where(keep & (h > 0), h - c["joint_furrow_m"] * furrow * smoothstep(ds / 50.0), h)
    A, rec = flow_area(guide, sea, dx)
    ch = keep & (A >= c["barranc_area_km2"])
    depth = np.clip(c["barranc_depth_m"][0] + (c["barranc_depth_m"][1] - c["barranc_depth_m"][0])
                    * np.log10(np.maximum(A, 1e-6) / c["barranc_area_km2"]) / 2.0, 0, c["barranc_depth_m"][1])
    # near the coast the floor may run below the sea (a cala); inland never deeper than the plateau allows
    # (only barrancs big enough for a cala: smaller ones end at the shore, at a cliff or a pocket of shingle)
    big = smoothstep(2 * np.log10(np.maximum(A, 1e-6) / c["cala_area_km2"]) + 1)
    depth = np.minimum(depth, np.maximum(h, 0) * c["max_cut_share"] + big * c["cala_depth_m"] * (1 - smoothstep(ds / c["cala_length_m"])))
    dch, (iy, ix) = ndi.distance_transform_edt(~ch, return_indices=True)
    dch = dch * dx
    D = depth[iy, ix]
    floor_half = (c["floor_width_m"][0] + (c["floor_width_m"][1] - c["floor_width_m"][0]) * smoothstep(np.log10(np.maximum(A[iy, ix], 1e-6) / c["barranc_area_km2"]) / 2)) / 2
    wall = c["wall_run_m"] * (1 + 0.3 * gradient_noise(X, Y, 150.0, 61))   # horizontal run of the wall: steep, 60 to 75 degrees
    cut = D * (1 - smoothstep((dch - floor_half) / np.maximum(wall, dx)))
    zone = keep & (dch < floor_half + wall + dx)
    floor_z = h[iy, ix] - D
    h = np.where(zone, np.minimum(h, np.maximum(floor_z, h - cut)), h)

    # 3. calas: the barranc floors continue below the sea for a few hundred metres, a narrow drowned inlet
    mouths = ch & (ds <= 2 * dx) & (A >= c["cala_area_km2"])                # only the larger barrancs end in a cala
    sea_d, (sy, sx) = ndi.distance_transform_edt(~mouths, return_indices=True)   # (not dilated: its index must be a mouth)
    sea_d = sea_d * dx
    Am = A[sy, sx]
    cala_len = c["cala_length_m"] * smoothstep(np.log10(np.maximum(Am, 1e-6) / c["barranc_area_km2"]) / 2 + 0.3)
    dshore_sea = ndi.distance_transform_edt(sea) * dx                    # out from the shore
    # the inlet: a corridor out from each mouth, as wide as the barranc floor plus its walls, sloping to cala_depth
    inlet = sea & (sea_d < floor_half[sy, sx] + c["wall_run_m"]) & (dshore_sea < cala_len) & (mouths[sy, sx])
    # carve the inlet into the land too: the last stretch of the barranc floor sinks below the sea
    last = keep & zone & (ds < cala_len * 0.6) & (dch < floor_half + 1) & (A[iy, ix] >= c["cala_area_km2"])
    h = np.where(last, np.minimum(h, -c["cala_depth_m"] * smoothstep(1 - ds / np.maximum(cala_len * 0.6, 1))), h)
    h = np.where(inlet, np.minimum(h, -c["cala_depth_m"] - dshore_sea * 0.02), h)

    # 4. cliffs on exposed coasts: the plateau runs to the shore and drops; a notch and a narrow platform at the foot
    open_sea = sea & (ndi.distance_transform_edt(~land) * dx > 0)
    expo = ndi.uniform_filter(sea.astype(np.float32), size=int(c["exposure_window_m"] / dx))   # open water round a stretch
    cliffy = keep & (ds < c["cliff_edge_m"]) & (expo > c["cliff_exposure"]) & ~ndi.binary_dilation(last | zone, iterations=3)
    inland = ndi.grey_dilation(np.where(keep & (ds >= c["cliff_edge_m"]) & (ds < 3 * c["cliff_edge_m"]), h, 0),
                               size=int(2 * c["cliff_edge_m"] / dx) + 1)
    h = np.where(cliffy, np.maximum(h, inland * smoothstep(ds / (2 * dx)) * (0.85 + 0.15 * gradient_noise(X, Y, 80.0, 62))), h)
    foot = sea & ndi.binary_dilation(cliffy, iterations=2)
    h = np.where(foot, np.minimum(h, -c["cliff_foot_m"]), h)

    ocean = (sea | (h < 0) & (last | inlet)) & ~(h > 0)
    cut_cells = keep & (h < h0 - 1)
    coast = land & ~ndi.binary_erosion(land)
    stats = dict(barranc_km=round(float((ch & keep).sum() * dx / 1000), 1),
                 barranc_depth_med_m=round(float(np.median((h0 - h)[ch & keep & (ds > 200)])), 1) if (ch & keep & (ds > 200)).any() else None,
                 calas=int(ndi.label(inlet)[1]), cliff_share=round(float((coast & ndi.binary_dilation(cliffy, iterations=2)).sum() / max(coast.sum(), 1)), 2),
                 lowered_km2=round(float(cut_cells.sum() * dx * dx / 1e6), 2), raised_km2=round(float((keep & (h > h0 + 1)).sum() * dx * dx / 1e6), 2))
    log(stats)
    stats["_cala"] = ndi.binary_dilation(inlet | last, iterations=2)
    return h.astype(np.float32), ocean, stats


def main(argv):
    path = Path(argv[0])
    c = yaml.safe_load(open(ROOT / "config" / "islands.yaml"))["lime8"]
    d = dict(np.load(path))
    h, ocean, stats = build(d, c)
    d["cala8"] = stats.pop("_cala", np.zeros(h.shape, bool))           # the reef step keeps its reef off the calas
    changed = np.abs(h - d["h"]) > 1e-3
    d["h"], d["ocean"] = h, ocean
    d["surf"] = np.where(ocean, np.maximum(h, 0), np.where(changed, h, np.maximum(d["surf"], h)))
    out = path.with_name(path.stem + "_lime.npz")
    np.savez_compressed(out, **d)
    out.with_suffix(".json").write_text(json.dumps(stats, indent=1))
    print(out)


if __name__ == "__main__":
    main(sys.argv[1:])
