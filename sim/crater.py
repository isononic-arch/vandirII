"""The meteor crater at spot B on East's dry limestone hills (PROPOSAL, iteration 7; settings in config/east.yaml `crater`).

Nick chose the place on 19 December ("B for crater"): about 1.2 km across, near x 21.9, y 4.7 km, hard rim rock like
Meteor Crater's. Nothing on the map causes a crater, so it is stamped, but as a rule from the measured shape of real
simple craters, not as a copy of one:

- Fresh shape (Pike 1977, simple craters on Earth): true depth rim crest to floor 0.196 D, rim crest 0.036 D above the
  old ground. A share of the cavity is filled at once by fall-back breccia (Meteor Crater: about a third).
- Rim and ejecta: the rim is the overturned flap plus the ejecta, falling off as (r / R)^-3 (McGetchin, Settle and Head
  1973) to about 2.5 radii, in lobes. In jointed limestone the outline turns squarish (Meteor Crater's is set by two joint
  sets); the joint directions are a position-keyed draw.
- Ageing to `age_kyr` in a dry climate: slope wear (linear creep, kd x age), gullies cut down the inner wall with small
  fans at their feet, and playa silt and dust settling on the floor.
- The floor: whatever water the bowl collects (rain x runoff share over the area inside the rim) against evaporation and
  seepage into the breccia decides whether it holds a pond, and how big (`water_balance`).

Yardsticks, measured from real elevation data in studies/east/crater.py: Meteor Crater (Arizona), Tswaing (South
Africa), Wolfe Creek (Western Australia), Lonar (India). Ours is a mix: Meteor's limestone and squarish rim, Wolfe Creek's
dry climate and filled floor, an age between them.
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi

from sim.transfer import CFG as ECFG, seed_of, smoothstep


def _u(*parts):
    return (seed_of("east", "crater", *parts) & 0xFFFFFF) / float(0x1000000)


def profile(r_norm, theta, cfg=None):
    """Fresh crater relief (m) relative to the old ground at normalised radius r/R and bearing theta (radians): bowl
    inside, rim and ejecta outside. Returns (relief, ejecta thickness)."""
    c = cfg or ECFG["crater"]
    D = float(c["diameter_m"])
    rim = float(c["rim_ratio_fresh"]) * D
    depth = float(c["depth_ratio_fresh"]) * D * (1 - float(c["breccia_fill"]))     # rim crest to the breccia floor
    floor = rim - depth
    # a squarish outline in jointed rock, and lobes in the ejecta, both keyed on the crater's place
    j0 = 2 * np.pi * _u("joints")
    r = r_norm / (1 + 0.045 * np.cos(4 * (theta - j0)))
    lobes = np.zeros_like(theta)
    for k in range(int(c["rays"])):
        a = 2 * np.pi * _u("ray", k)
        lobes += np.exp(-0.5 * (np.angle(np.exp(1j * (theta - a))) / 0.35) ** 2)
    lobes = 0.65 + 0.7 * lobes / max(1.0, lobes.max())
    rimvar = 1 + 0.12 * np.cos(3 * (theta - 2 * np.pi * _u("rim3"))) + 0.06 * np.cos(5 * (theta - 2 * np.pi * _u("rim5")))
    s = np.clip((r - 0.08) / 0.92, 0, 1)
    # a cone low down (so playa silt makes a floor of about a fifth of the width, as at Meteor and Wolfe Creek) under steep
    # upper walls of the rock flap (36 to 45 degrees at Meteor Crater)
    inside = floor + (rim * rimvar - floor) * (0.55 * s ** 1.3 + 0.45 * s ** 3.5)
    # the blanket's outer edge is lobed, not a circle: its reach follows the lobes (from 0.7 to 1.2 of ejecta_reach)
    reach = float(c["ejecta_reach"]) * (0.7 + 0.5 * (lobes - 0.65) / 0.7)
    taper = smoothstep((reach - r) / np.maximum(reach - 1.0, 0.2) * 2.0)
    lobe = 1 + (lobes - 1) * smoothstep((r - 1.05) / 0.4)
    out_rel = rim * rimvar * np.maximum(r, 1.0) ** -float(c["ejecta_exp"]) * taper * lobe
    rel = np.where(r <= 1.0, inside, out_rel)
    ejecta = np.where(r > 1.0, out_rel * 0.7, 0.0)                     # outside the rim, 70 % is loose ejecta (blocks, breccia)
    return rel, ejecta


def gullies(r_norm, theta, R, cfg=None):
    """Lowering (m, positive down) by radial gullies on the inner wall, cut over the crater's age."""
    c = cfg or ECFG["crater"]
    age = float(c["age_kyr"])
    out = np.zeros_like(r_norm)
    for k in range(int(c["gullies"])):
        a = 2 * np.pi * _u("gully", k)
        d = 1.5 + 8.5 * _u("gully_d", k) ** 2                          # most shallow, a few cut 6 to 10 m deep
        d *= min(1.0, age / 100.0) ** 0.5
        width = (10.0 + 18 * _u("gully_w", k)) / R                     # radians at the rim, about 10 to 28 m
        bend = (_u("gully_b", k) - 0.5) * 0.5                          # gullies follow joints and wander, not spokes
        start = 0.45 + 0.3 * _u("gully_s", k)                          # some reach the floor, most die out on the wall
        ang = np.angle(np.exp(1j * (theta - a - bend * (1 - r_norm) ** 2 * 4)))
        along = smoothstep((r_norm - start) / 0.15) * smoothstep((1.0 + 0.04 * _u("gully_e", k) - r_norm) / 0.1)
        out += d * along * np.exp(-0.5 * (ang * np.maximum(r_norm, 0.3) / width) ** 2)
    return out


def stamp(h, sed, ocean, x0, z0, dx, cfg=None, fresh=False):
    """Stamp the aged crater on an 8 m raster whose first cell's corner is at (x0, z0) metres. Returns h, sed and a record
    (crater, rim crest, ejecta, playa, the floor level). The raster is returned unchanged if the crater is not on it."""
    c = cfg or ECFG["crater"]
    D = float(c["diameter_m"])
    R = D / 2
    cx, cz = float(c["x_km"]) * 1000.0, float(c["y_km"]) * 1000.0
    ny, nx = h.shape
    reach = float(c["ejecta_reach"]) * R * 1.3                        # the longest lobes reach 1.2 x ejecta_reach
    c0, c1 = int((cx - reach - x0) / dx), int(np.ceil((cx + reach - x0) / dx))
    r0, r1 = int((cz - reach - z0) / dx), int(np.ceil((cz + reach - z0) / dx))
    if c1 <= 0 or r1 <= 0 or c0 >= nx or r0 >= ny:
        return h, sed, {}
    pad = int(np.ceil(3 * np.sqrt(2 * float(c["kd_m2yr"]) * float(c["age_kyr"]) * 1e3) / dx)) + 4
    a0, a1, b0, b1 = max(r0 - pad, 0), min(r1 + pad, ny), max(c0 - pad, 0), min(c1 + pad, nx)
    sl = (slice(a0, a1), slice(b0, b1))
    hh = np.asarray(h[sl], np.float64)
    X = x0 + (np.arange(b0, b1) + 0.5) * dx
    Z = z0 + (np.arange(a0, a1) + 0.5) * dx
    XX, ZZ = np.meshgrid(X, Z)
    rn = np.hypot(XX - cx, ZZ - cz) / R
    th = np.arctan2(ZZ - cz, XX - cx)
    # the old ground under the crater: the ground smoothed over about half a radius, so the crater sits in rolling ground
    # as it is (on a slope its rim stands higher on the downhill side, as Meteor Crater's does); inside the rim the cavity
    # is cut from that smooth ground, outside the rim the rim and ejecta lie on the real ground
    smooth = ndi.gaussian_filter(hh, 0.4 * R / dx, mode="nearest")
    base = smooth + smoothstep((rn - 0.9) / 0.4) * (hh - smooth)
    rel, ej = profile(rn, th, c)
    # streams keep their valleys open through the ejecta apron: in 100,000 years a creek cuts down through 5 to 20 m of
    # rubble, so the apron is stripped from valley floors (8 m drainage area of the old ground, from about 0.01 km2 up;
    # the routing is keyed on world position, so every box strips the same cells)
    from sim.grid import Grid
    from sim.transfer import drainage_area
    g0 = Grid.load()
    A, _ = drainage_area(hh, ocean[sl], dx, (int((z0 + a0 * dx - g0.z0) // dx), int((x0 + b0 * dx - g0.x0) // dx)))
    keep_ej = 1 - smoothstep(np.log10(np.maximum(A, 1e-9) / 0.01) / 1.2)
    # ... and it survives on spurs and ridges, while hollows and valley sides lose it to wash (height above the ground
    # smoothed over 150 m: 0 m or less keeps none, 8 m or more all)
    pos = hh - ndi.gaussian_filter(hh, 150.0 / dx, mode="nearest")
    keep_ej = np.minimum(keep_ej, smoothstep(pos / 8.0))
    keep_ej = ndi.gaussian_filter(keep_ej, 16.0 / dx)
    keep_ej = np.where(rn < 1.3, np.maximum(keep_ej, smoothstep((1.3 - rn) / 0.3)), keep_ej)   # the rim flap itself stays
    outside = rn > 1.0
    rel = np.where(outside, rel * keep_ej, rel)
    ej = np.where(outside, ej * keep_ej, ej)
    # ageing: slope wear smooths the fresh relief (linear creep: a Gaussian of variance 2 kd t), gullies cut the inner wall,
    # and the floor fills with playa silt to a level
    age = float(c["age_kyr"]) * 1e3
    sig = np.sqrt(2 * float(c["kd_m2yr"]) * age) / dx
    if not fresh:                                                       # fresh: the kernel ages it (sim/east8.crater)
        rel = ndi.gaussian_filter(rel, sig, mode="nearest")
        rel -= gullies(rn, th, R, c) * (rn < 1.05)
    # rock ledges and talus on the walls, blocky hummocks on the ejecta (position-keyed noise, 16 to 120 m)
    from sim.finetools import fbm
    nz = fbm(XX, ZZ, 120.0, 16.0, 2.8, seed_of("east", "crater", "rough") & 0x7FFFFFFF)
    wall = smoothstep((rn - 0.35) / 0.25) * smoothstep((1.1 - rn) / 0.1)
    # blocky hummocks on the apron in proportion to the ejecta's thickness, so they thin out with it (a fixed size made a
    # disc of stipple with a hard round edge)
    rel += nz * (2.5 * wall + np.minimum(1.8, 0.12 * ej / 0.7) * (rn > 1.0))
    ledge = 3.0 * np.round(rel / 6.0) * 2 - rel                          # strata benches: the wall steps every 6 m
    rel += 0.25 * wall * smoothstep((rn - 0.55) / 0.2) * ledge
    new = base + rel
    fill = 0.0 if fresh else float(c["infill_mm_yr"]) * 1e-3 * age
    inner = rn < 0.95
    low = float(np.min(new[inner]))
    level = low + fill
    playa = inner & (new < level)
    # the playa is not dead flat: it dips 0.6 m towards its middle, where the last water stands
    dip = 0.6 * (1 - np.clip(rn / max(float(np.sqrt(playa.sum() * dx * dx / np.pi)) / R, 1e-3), 0, 1) ** 2)
    new = np.where(playa, level - dip, new)
    # fans of gully debris on the floor's edge are part of the fill; the floor's deposits are loose
    # what the apron still dams (small hollows between its lobes) has filled with silt over the crater's age
    from sim.finetools import clean_drainage
    g, _, _ = clean_drainage(new, ocean[sl], dx, 1e9, 1e12)
    filled = (rn > 1.0) & (g > new + 0.01) & (not fresh)
    silt = np.where(filled, g - new, 0.0)
    new = np.where(filled, g, new)
    out_h = np.array(h, np.float64)
    out_s = np.array(sed, np.float32)
    keep = ocean[sl]
    out_h[sl] = np.where(keep, hh, new)
    s_new = np.where(playa, np.maximum(out_s[sl], fill), out_s[sl] + np.where(rn > 1.0, ej, 0.0).astype(np.float32))
    s_new = s_new + silt.astype(np.float32)
    s_new = np.where(inner & ~playa, np.minimum(out_s[sl], 0.5), s_new)            # bare rock walls
    out_s[sl] = np.where(keep, out_s[sl], s_new).astype(np.float32)
    rec = dict(crater=np.zeros(h.shape, bool), ejecta=np.zeros(h.shape, np.float32), playa=np.zeros(h.shape, bool))
    rec["crater"][sl] = rn <= 1.0
    rec["ejecta"][sl] = np.where(rn > 1.0, ej, 0.0)
    rec["playa"][sl] = playa
    rec["floor_level"] = float(level)
    rec["centre_rc"] = ((cz - z0) / dx, (cx - x0) / dx)
    rec["window"] = (a0, a1, b0, b1)
    return out_h, out_s, rec


def water_balance(rain_m, temp_c, inside_km2, cfg=None):
    """Mean area of standing water (m2) the bowl can keep: what runs in (rain x runoff share over the bowl) against what
    leaves (open-water evaporation less rain on the pond, plus seepage into the breccia). Evaporation from temperature
    (about 1.4 m/yr at 15 C, the Almeria and Murcia coast's pans; config `evap_m` is that value at 15 C)."""
    c = cfg or ECFG["crater"]
    inflow = float(c["runoff_coef"]) * rain_m * inside_km2 * 1e6
    evap = float(c["evap_m"]) * (0.6 + 0.4 * temp_c / 15.0)
    loss = max(evap - rain_m + float(c["seep_m"]), 0.05)
    return inflow / loss, dict(inflow_m3yr=inflow, evap_m=evap, loss_m=loss)
