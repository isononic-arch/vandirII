"""East's missing puy cones, stamped at 8 m (PROPOSAL, iteration 7; settings in config/east.yaml `cones`).

The design (config/planet.yaml, volcanoes puy_1 to puy_4) puts four young scoria cones with six vents in East's graben,
160 to 240 m high above the sea, 10,000 to 40,000 years old: the Chaine des Puys of the Limagne, the Eifel, Garrotxa. On
the 64 m whole map they do not stand (the graben floor reads 69 to 78 m at their vents): a cone 1 km across is about 15
cells of 64 m and the 64 m erosion wears it down. They belong in the 64 m map (Nick's batch of changes that need it);
until then this module draws them on an 8 m region run only, for a picture. It is not hooked into sim/region.py.

Shape, from measured scoria cones (Wood 1980; Porter 1972): basal width W, height 0.18 W, summit crater 0.4 W across and
about a third of the height deep, flanks at the angle of repose of loose scoria (30 to 33 degrees); young ones are not
yet gullied. Each cone sends a lava flow (a "cheire" in Auvergne) down the slope of the ground: a lobed tongue a few
hundred metres wide and about 10 m thick with levees, and the cone nearest the flow is breached on that side, as Puy de
Louchadiere and Puy de la Vache are.
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi

from sim.transfer import CFG as ECFG, seed_of, smoothstep


def _u(*p):
    return (seed_of("east", "cones", *p) & 0xFFFFFF) / float(0x1000000)


def stamp(h, sed, ocean, x0, z0, dx, cfg_planet, cfg=None):
    """Draw every puy vent that falls on the raster. Returns h, sed and masks (cone, flow)."""
    c = cfg or ECFG["cones"]
    vols = cfg_planet.get("volcanoes") or []
    h = np.array(h, np.float64)
    sed = np.array(sed, np.float32)
    ny, nx = h.shape
    X = x0 + (np.arange(nx) + 0.5) * dx
    Z = z0 + (np.arange(ny) + 0.5) * dx
    XX, ZZ = np.meshgrid(X, Z)
    cone = np.zeros(h.shape, bool)
    flow = np.zeros(h.shape, bool)
    hs = ndi.gaussian_filter(h, 300.0 / dx)
    gy, gx = np.gradient(hs, dx)
    info = []
    for v in vols:
        if not str(v.get("name", "")).startswith("puy_"):
            continue
        for k, (xk, yk, wgt) in enumerate(v["vents"]):
            x, z = xk * 1000.0, yk * 1000.0
            if not (x0 <= x < x0 + nx * dx and z0 <= z < z0 + ny * dx):
                continue
            r0, c0 = int((z - z0) / dx), int((x - x0) / dx)
            ground = float(hs[r0, c0])
            H = max(float(v["summit_m"]) * (0.75 + 0.25 * wgt) - ground, 40.0)
            W = H / float(c["height_ratio"])
            R = W / 2
            rr = np.hypot(XX - x, ZZ - z)
            th = np.arctan2(ZZ - z, XX - x)
            # down the ground's slope: the lava's way, and the side a breached cone opens to
            down = np.arctan2(-gy[r0, c0], -gx[r0, c0])
            breach = _u(v["name"], k, "breach") < 0.35
            # a little oval, as real cones are (Puy de Come 1.0 x 0.85 km): axes 1.1 and 0.9 on a keyed bearing
            ob = 2 * np.pi * _u(v["name"], k, "oval")
            uu = (XX - x) * np.cos(ob) + (ZZ - z) * np.sin(ob)
            vv = -(XX - x) * np.sin(ob) + (ZZ - z) * np.cos(ob)
            q = np.hypot(uu / 1.1, vv / 0.9) / R
            cr = float(c["crater_ratio"]) / 2
            prof = np.where(q < 1, H * np.clip((1 - q) / (1 - cr), 0, 1) ** 1.05, 0.0)
            prof = np.where(q < cr, H - H * 0.35 * (1 - (q / cr) ** 2), prof)                 # the summit crater
            if breach:                                                                     # a horseshoe open down the slope
                ang = np.abs(np.angle(np.exp(1j * (th - down))))
                prof *= 1 - 0.8 * smoothstep((1.0 - ang) / 0.7) * smoothstep((1.05 - q) / 0.9)   # a wide horseshoe
            skirt = np.where((q >= 1) & (q < 1.6), H * 0.04 * smoothstep((1.6 - q) / 0.6), 0.0)   # ash and scoria apron
            add = ndi.gaussian_filter(prof + skirt, 12.0 / dx)
            h += add
            sed += (0.5 * add).astype(np.float32)
            cone |= q < 1
            # the lava flow: walk down the smoothed ground from the cone's foot, laying a lobed tongue
            L = float(c["flow_km"]) * 1000 * (0.6 + 0.8 * _u(v["name"], k, "len"))
            wid, thick = float(c["flow_width_m"]), float(c["flow_thick_m"])
            px, pz = x + R * np.cos(down), z + R * np.sin(down)
            path = []
            for s in range(int(L / dx)):
                rr_, cc_ = int((pz - z0) / dx), int((px - x0) / dx)
                if not (1 <= rr_ < ny - 1 and 1 <= cc_ < nx - 1) or ocean[rr_, cc_]:
                    break
                path.append((px, pz, s * dx / L))
                g = np.array([-gx[rr_, cc_], -gy[rr_, cc_]])
                n = np.hypot(*g)
                d = g / n if n > 1e-4 else np.array([np.cos(down), np.sin(down)])
                wob = 0.25 * np.sin(s * dx / 230.0 + 6.28 * _u(v["name"], k, "wob"))
                ca, sa = np.cos(wob), np.sin(wob)
                d = np.array([ca * d[0] - sa * d[1], sa * d[0] + ca * d[1]])
                px, pz = px + d[0] * dx, pz + d[1] * dx
            if path:
                P = np.array(path)
                m = np.zeros(h.shape, bool)
                ri = ((P[:, 1] - z0) / dx).astype(int)
                ci = ((P[:, 0] - x0) / dx).astype(int)
                m[ri, ci] = True
                dist = ndi.distance_transform_edt(~m) * dx
                frac = np.zeros(h.shape)
                frac[ri, ci] = P[:, 2]
                _, (ir, ic) = ndi.distance_transform_edt(~m, return_indices=True)
                f = frac[ir, ic]
                _, (ir2, ic2) = ndi.distance_transform_edt(~m, return_indices=True)
                zp = hs[ir2, ic2]                                                        # the ground under the flow's axis
                from sim.finetools import fbm
                edge = fbm(XX, ZZ, 240.0, 30.0, 2.4, seed_of("east", "cones", v["name"], k, "edge") & 0x7FFFFFFF)
                # wider downstream, a broad lobed front, a ragged edge; lava fills the low ground beside its axis and does
                # not climb (it narrows between higher ground, spreads where the floor is open: the Cheire d'Aydat)
                half = 0.5 * wid * (0.55 + 0.75 * f) * (1 + 0.6 * smoothstep((f - 0.8) / 0.2)) * (1 + 0.3 * edge)
                hm = ndi.gaussian_filter(h, 40.0 / dx)                                    # a 20 m flow drowns small bumps
                inside = (dist < half) & (hm <= zp + 1.3 * thick)
                inside = ndi.binary_fill_holes(ndi.binary_closing(inside, iterations=3))
                lab, nl = ndi.label(inside)                                              # one body, joined to its axis
                if nl > 1:
                    keep = np.unique(lab[m & inside])
                    inside = np.isin(lab, keep[keep > 0])
                tk = thick * (0.7 + 0.5 * f)                                             # thicker where it piled at the front
                tongue = tk * np.sqrt(np.clip(1 - (dist / np.maximum(half, 1.0)) ** 2, 0, 1)) * inside
                levee = 0.25 * tk * np.exp(-((dist - 0.85 * half) / (0.1 * np.maximum(half, 1.0))) ** 2) * inside
                rough = 1.5 * fbm(XX, ZZ, 200.0, 30.0, 2.6, seed_of("east", "cones", "aa") & 0x7FFFFFFF)   # blocky aa surface
                lay = ndi.gaussian_filter(tongue + levee + rough * inside, 8.0 / dx)
                h += lay
                flow |= inside
            info.append((v["name"], k, round(H), round(W), bool(breach)))
    return h, sed, dict(cone=cone, flow=flow, info=info)
