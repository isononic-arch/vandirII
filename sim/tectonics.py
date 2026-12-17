"""Plates and rock: turns the design in config/planet.yaml into fields on a raster of the world.

The design is drawn as geological provinces (blocks of crust with their own uplift and rock), mountain
belts, faults, volcanoes and island chains. It is painted once on a fixed 128 m raster, then read on to
any cell size through a wandering warp, so no drawn line stays straight and every resolution sees the
same world. The rock model answers "what rock is at this place and this height", so a river cutting
down meets the layers in order and both sides of a valley show the same beds.

    python3 -m sim.tectonics      ->  out/planet/design.png, a quick look at the drawn design
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import yaml
from scipy import ndimage as ndi
from scipy.interpolate import splev, splprep
from PIL import Image, ImageDraw

from sim.grid import Grid

ROOT = Path(__file__).resolve().parent.parent
DESIGN_DX = 128          # metres per pixel of the raster the design is painted on
NONE = 255


def load_config(path: Path = ROOT / "config" / "planet.yaml") -> dict:
    return yaml.safe_load(Path(path).read_text())


def smoothstep(t):
    t = np.clip(t, 0, 1)
    return t * t * (3 - 2 * t)


class Noise:
    """Smooth random fields from lattices fixed in world km, so any raster samples the same field."""

    def __init__(self, grid: Grid):
        self.grid, self.lat = grid, {}

    def __call__(self, name, X, Y, wavelength_km, octaves=1, min_wl=0.0):
        out = np.zeros(np.shape(X), np.float32)
        amp, tot = 1.0, 0.0
        for o in range(octaves):
            wl = wavelength_km / 2 ** o
            if wl < min_wl:
                break
            if (name, o) not in self.lat:
                rng = np.random.default_rng(self.grid.seed_for(f"noise:{name}:{o}"))
                self.lat[name, o] = rng.standard_normal((256, 256)).astype(np.float32)
            out += amp * ndi.map_coordinates(self.lat[name, o], [np.mod(Y / wl, 256), np.mod(X / wl, 256)], order=3, mode="grid-wrap")
            tot += amp * amp
            amp *= 0.5
        return out / np.sqrt(tot) / 0.72 if tot else out


def curve(pts, closed=False, step_km=0.1):
    """A smooth curve through the given points, as closely spaced points."""
    p = np.asarray(pts, float)
    if closed:
        p = np.vstack([p, p[:1]])
    if len(p) < 3:
        n = max(2, int(np.hypot(*(p[-1] - p[0])) / step_km))
        return np.linspace(p[0], p[-1], n)
    tck, _ = splprep([p[:, 0], p[:, 1]], s=0, k=3 if len(p) > 3 else 2, per=closed)
    length = np.hypot(*np.diff(p, axis=0).T).sum()
    return np.array(splev(np.linspace(0, 1, max(8, int(1.3 * length / step_km))), tck)).T


class Design:
    """The drawn design, painted on the fixed raster."""

    def __init__(self, grid: Grid, cfg: dict):
        self.grid, self.cfg = grid, cfg
        d = self.dx = DESIGN_DX
        self.nx, self.ny = (grid.x1 - grid.x0) // d, (grid.z1 - grid.z0) // d
        self.xk = ((grid.x0 + (np.arange(self.nx) + 0.5) * d) / 1000.0).astype(np.float32)
        self.yk = ((grid.z0 + (np.arange(self.ny) + 0.5) * d) / 1000.0).astype(np.float32)
        self.X, self.Y = np.meshgrid(self.xk, self.yk)
        self.noise = Noise(grid)
        self.lands = list(cfg["lands"])
        self.provinces = [dict(p) for p in cfg["provinces"]]
        self.volcanoes = [dict(v) for v in cfg["volcanoes"]]
        self.areas = [dict(a) for a in cfg["seafloor"]["areas"]]
        self.banks = []                                                  # carbonate banks: (area name, top level, has a reef rim)
        for ch in cfg.get("chains", []):
            (self._stations if "stations" in ch else self._chain)(ch)
        self._paint()

    # ------------------------------------------------------------------ geometry on the design raster
    def rc(self, pts):
        p = np.asarray(pts, float)
        return (p[:, 1] - self.yk[0]) * 1000 / self.dx, (p[:, 0] - self.xk[0]) * 1000 / self.dx

    def window(self, pts, margin_km):
        p = np.asarray(pts, float)
        r, c = self.rc(p)
        m = margin_km * 1000 / self.dx
        r0, r1 = int(max(0, r.min() - m)), int(min(self.ny, r.max() + m + 1))
        c0, c1 = int(max(0, c.min() - m)), int(min(self.nx, c.max() + m + 1))
        return slice(r0, max(r1, r0 + 1)), slice(c0, max(c1, c0 + 1))

    def signed(self, outline, margin_km, smooth=True):
        """Km inside (+) or outside (-) a smooth closed outline, on a window around it."""
        p = curve(outline, closed=True) if smooth else np.asarray(outline, float)
        sl = self.window(p, margin_km)
        r, c = self.rc(p)
        img = Image.new("1", (sl[1].stop - sl[1].start, sl[0].stop - sl[0].start), 0)
        ImageDraw.Draw(img).polygon(list(zip((c - sl[1].start).tolist(), (r - sl[0].start).tolist())), fill=1)
        m = np.asarray(img, bool)
        if not m.any() or m.all():
            return sl, np.where(m, 1.0, -1e3).astype(np.float32)
        return sl, ((ndi.distance_transform_edt(m) - ndi.distance_transform_edt(~m)) * self.dx / 1000.0).astype(np.float32)

    def line_mask(self, p, sl=None):
        r, c = self.rc(p)
        if sl is not None:
            r, c = r - sl[0].start, c - sl[1].start
            shape = (sl[0].stop - sl[0].start, sl[1].stop - sl[1].start)
        else:
            shape = (self.ny, self.nx)
        m = np.zeros(shape, bool)
        for i in range(len(r) - 1):
            n = int(max(abs(r[i + 1] - r[i]), abs(c[i + 1] - c[i]))) * 2 + 2
            ri, ci = np.linspace(r[i], r[i + 1], n).round().astype(int), np.linspace(c[i], c[i + 1], n).round().astype(int)
            ok = (ri >= 0) & (ci >= 0) & (ri < shape[0]) & (ci < shape[1])
            m[ri[ok], ci[ok]] = True
        return m

    def dist(self, p):
        return (ndi.distance_transform_edt(~self.line_mask(p)) * self.dx / 1000.0).astype(np.float32)

    def across(self, pts):
        """Signed distance in km from a curve: negative on its left-hand side looking along it, positive on its right."""
        p = curve(pts)
        d = self.dist(p)
        t = np.gradient(p, axis=0)
        nrm = np.stack([-t[:, 1], t[:, 0]], 1) / np.maximum(np.hypot(t[:, 0], t[:, 1]), 1e-9)[:, None]
        right = self.dist(p + 0.5 * nrm) < self.dist(p - 0.5 * nrm)
        return np.where(right, d, -d).astype(np.float32)

    # ------------------------------------------------------------------ island chains, drawn by rule
    def _chain(self, ch):
        """Islands strung along a curve: volcanoes or low limestone tables, with sizes drawn from the given ranges."""
        rng = np.random.default_rng(self.grid.seed_for(f"chain:{ch['name']}"))
        p = curve(ch["line"], step_km=0.25)
        if "span_km" in ch:                                               # only part of the curve
            s = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(p, axis=0).T))])
            p = p[(s >= ch["span_km"][0]) & (s <= ch["span_km"][1])]
        n = ch["count"]
        big = ch.get("biggest_at", 0.5)
        for i in range(n):
            t = (i + 0.5 + rng.uniform(-1, 1) * ch.get("jitter", 0.3)) / n
            j = int(np.clip(t, 0, 1) * (len(p) - 1))
            tang = p[min(j + 1, len(p) - 1)] - p[max(j - 1, 0)]
            tang = tang / max(np.hypot(*tang), 1e-9)
            c = p[j] + rng.normal(0, ch.get("scatter_km", 1.0)) * np.array([-tang[1], tang[0]])
            lo, hi = ch["size"]
            size = rng.uniform(lo, hi) if lo <= 0 else np.exp(rng.uniform(np.log(lo), np.log(hi))) * (1 - ch.get("taper", 0.5) * min(1.0, abs(t - big) * 2))
            name = f"{ch['name']}_{i + 1}"
            if ch["kind"] == "volcano":
                vents = [[float(c[0]), float(c[1]), 1.0]]
                for _ in range(rng.integers(0, 3)):                       # extra vents along the chain make long islands
                    s = rng.uniform(-1, 1) * (1.5 + size / 400.0)
                    q = c + s * tang + rng.normal(0, 0.5, 2)
                    vents.append([float(q[0]), float(q[1]), float(rng.uniform(0.45, 0.9))])
                self.volcanoes.append(dict(name=name, land=ch["land"], vents=vents, summit_m=float(size),
                                           radius_km=float(ch["radius_km"][0] + ch["radius_km"][1] * size / 1000.0),
                                           age_myr=float(np.exp(rng.uniform(*np.log(ch["age_myr"])))), shape=ch.get("shape", "strato"),
                                           runoff_share=ch.get("runoff_share", 0.6), floor_m=ch.get("floor_m"), uplift=ch.get("uplift", 0.0)))
            else:                                                         # a low table of limestone
                r = np.sqrt(size / np.pi)
                a = rng.uniform(0, np.pi)
                el = rng.uniform(1.0, 2.2)
                th = np.linspace(0, 2 * np.pi, 9)[:-1]
                rad = r * (1 + 0.28 * rng.standard_normal(8))
                ex, ey = rad * np.cos(th) * np.sqrt(el), rad * np.sin(th) / np.sqrt(el)
                ang = np.arctan2(tang[1], tang[0]) + 0.4 * (a - np.pi / 2)
                out = np.stack([c[0] + ex * np.cos(ang) - ey * np.sin(ang), c[1] + ex * np.sin(ang) + ey * np.cos(ang)], 1)
                self.provinces.append(dict(name=name, land=ch["land"], outline=out.tolist(), edge_km=ch.get("edge_km", 0.5),
                                           uplift=float(rng.uniform(*ch["uplift"])), start_m=float(rng.uniform(*ch["start_m"])),
                                           rock=ch["rock"], runoff_share=ch.get("runoff_share", 1.0)))

    def _stations(self, ch):
        """Islands set at named places along a curve, as on a real arc: each one drawn to a given size and shape.

        at_km is the distance along the curve; off_km moves the island sideways (positive = right-hand side
        looking along the curve). A volcano is given its width, length and summit, and its cone is sized so
        the shoreline comes out there; a limestone table is given its area and how long it is for its width.
        """
        rng = np.random.default_rng(self.grid.seed_for(f"chain:{ch['name']}"))
        p = curve(ch["line"], step_km=0.25)
        s = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(p, axis=0).T))])
        for st in ch["stations"]:
            j = int(np.argmin(np.abs(s - st["at_km"])))
            tang = p[min(j + 2, len(p) - 1)] - p[max(j - 2, 0)]
            tang = tang / max(np.hypot(*tang), 1e-9)
            c = p[j] + st.get("off_km", 0.0) * np.array([-tang[1], tang[0]])
            ang = np.arctan2(tang[1], tang[0]) + np.deg2rad(st.get("turn_deg", 0.0))
            axis = np.array([np.cos(ang), np.sin(ang)])
            name = f"{ch['name']}_{st['name']}"
            if st["kind"] == "bank":                                      # a shallow platform of the sea floor
                r, el = np.sqrt(st["area_km2"] / np.pi), st.get("elong", 1.5)
                th = np.linspace(0, 2 * np.pi, 25)[:-1]
                wob = rng.standard_normal(24)
                for _ in range(3):                                        # a rounded, wandering edge, not a polygon
                    wob = 0.25 * np.roll(wob, 1) + 0.5 * wob + 0.25 * np.roll(wob, -1)
                rad = r * (1 + 0.5 * wob)
                ex, ey = rad * np.cos(th) * np.sqrt(el), rad * np.sin(th) / np.sqrt(el)
                out = np.stack([c[0] + ex * axis[0] - ey * axis[1], c[1] + ex * axis[1] + ey * axis[0]], 1)
                self.areas.append(dict(name=name, outline=out.tolist(), depth_m=st["depth_m"], edge_km=st.get("edge_km", 1.2), rough_m=st.get("rough_m", 5)))
                if "top_m" in st:
                    self.banks.append(dict(area=name, top_m=st["top_m"], reef=st.get("reef", True)))
            elif st["kind"] == "volcano":
                S, D = st["summit_m"], -st.get("floor_m", ch.get("floor_m", -400))
                w, L = st["width_km"], st.get("length_km", st["width_km"])
                w = w + st.get("shelf_km", ch.get("shelf_km", 0.4))          # the sea will cut a shelf this wide all round
                cc = st.get("concave", ch.get("concave", 1.0))              # how hollow the flanks are: 2.2 is a steep-topped cone
                e = np.exp(-cc)
                ts = -np.log(D / (S + D) * (1 - e) + e) / cc                # where the cone's profile crosses sea level
                n = max(1, int(round((L - w) / (0.5 * w))) + 1)
                peak = int(np.clip(round(st.get("peak", rng.uniform(0.2, 0.8)) * (n - 1)), 0, n - 1))
                vents = []
                for i in range(n):
                    a = ((i / (n - 1)) - 0.5) * (L - w) if n > 1 else 0.0
                    q = c + a * axis + rng.normal(0, 0.06 * w) * np.array([-axis[1], axis[0]])
                    vents.append([float(q[0]), float(q[1]), 1.0 if i == peak else float(rng.uniform(0.6, 0.88))])
                self.volcanoes.append(dict(name=name, land=ch["land"], vents=vents, summit_m=float(S), radius_km=float(w / 2 / ts),
                                           age_myr=st["age_myr"], shape="strato", concave=cc, floor_m=-D, lobes=st.get("lobes", ch.get("lobes", 0.12)),
                                           runoff_share=st.get("runoff_share", ch.get("runoff_share", 0.6)), uplift=st.get("uplift", 0.0)))
            else:                                                         # a table of raised reef limestone: it came out of the sea late
                S, D = st["top_m"], -st.get("floor_m", ch.get("floor_m", -400))
                el = st.get("elong", 1.5)
                w = np.sqrt(4 * st["area_km2"] / (np.pi * el))
                L = w * el
                w, L = w + ch.get("shelf_km", 0.4), L + ch.get("shelf_km", 0.4)
                rim = st.get("rim", 0.3)
                R = w / 2 / (1 - rim * D / (S + D))                       # so the shoreline comes out at the given size
                n = max(1, int(round((L - w) / (0.45 * w))) + 1)
                vents = []
                for i in range(n):
                    along = ((i / (n - 1)) - 0.5) * (L - w) if n > 1 else 0.0
                    q = c + along * axis + rng.normal(0, 0.08 * w) * np.array([-axis[1], axis[0]])
                    vents.append([float(q[0]), float(q[1]), float(rng.uniform(0.8, 1.0))])
                self.volcanoes.append(dict(name=name, land=ch["land"], vents=vents, summit_m=float(S), radius_km=float(R), rim=rim,
                                           age_myr=st["age_myr"], shape="table", floor_m=-D, lobes=st.get("ragged", 0.2),
                                           terraces_m=st.get("terraces_m"), pile=st.get("rock", ch.get("rock")),
                                           runoff_share=st.get("runoff_share", 0.15), uplift=st.get("uplift", 0.0)))

    def strip(self, line, half_width_km):
        """The outline of a band of the given half-width along a curve."""
        p = curve(line, step_km=1.0)
        t = np.gradient(p, axis=0)
        nrm = np.stack([-t[:, 1], t[:, 0]], 1) / np.maximum(np.hypot(t[:, 0], t[:, 1]), 1e-9)[:, None]
        return np.vstack([p - half_width_km * nrm, (p + half_width_km * nrm)[::-1]])

    # ------------------------------------------------------------------ painting
    def _paint(self):
        c = self.cfg
        base = float(c["run"]["base_level_m"])
        sf = c["seafloor"]
        shape = (self.ny, self.nx)
        h0 = np.full(shape, float(sf["abyss_m"]), np.float32) + sf.get("hills_m", 0) * self.noise("abyss", self.X, self.Y, 7, 3)
        for s in self.areas:
            e = s.get("edge_km", 5.0)
            outline = s["outline"] if "outline" in s else self.strip(s["line"], s["half_width_km"])
            sl, sd = self.signed(outline, 2 * e + 1, smooth="outline" in s)
            w = smoothstep((sd + e) / (2 * e))
            h0[sl] = h0[sl] * (1 - w) + (s["depth_m"] + s.get("rough_m", 8) * self.noise("shelf", self.X[sl], self.Y[sl], 5, 3)) * w
        U = np.zeros(shape, np.float32)
        prov = np.full(shape, NONE, np.uint8)
        land = np.full(shape, NONE, np.uint8)
        landw = np.zeros(shape, np.float32)
        runoff = np.ones(shape, np.float32)

        def province(i, p):
            e = p.get("edge_km", 1.5)
            sl, sd = self.signed(p["outline"], 2 * e + 1)
            w = smoothstep((sd + e) / (2 * e))
            u = p["uplift"]
            if "rough" in p:                                             # a mosaic of blocks that rise at different rates
                u = u * np.clip(1 + p["rough"][0] * self.noise("rough_" + p["name"], self.X[sl], self.Y[sl], p["rough"][1], 2), 0.1, 3)
            U[sl] = U[sl] * (1 - w) + u * w
            start = base + p.get("start_m", 40) + p.get("start_rough_m", 6) * self.noise("start", self.X[sl], self.Y[sl], 3, 3)
            h0[sl] = h0[sl] * (1 - w) + start * w
            prov[sl][w > 0.5] = i
            land[sl][w > 0.5] = self.lands.index(p["land"])
            landw[sl] = np.maximum(landw[sl], w)
            runoff[sl] = runoff[sl] * (1 - w) + p.get("runoff_share", 1.0) * w

        for i, p in enumerate(self.provinces):
            if not p.get("after_belts"):
                province(i, p)

        # faults: curved, broken into overlapping segments that step sideways
        self.fault_lines = []
        faultz = np.zeros(shape, np.float32)
        allf = np.zeros(shape, bool)
        hw = c["fault_half_width_km"]
        for name, f in c["faults"].items():
            rng = np.random.default_rng(self.grid.seed_for(f"fault:{name}"))
            p = curve(f["line"], step_km=0.1)
            s = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(p, axis=0).T))])
            t = np.gradient(p, axis=0)
            nrm = np.stack([-t[:, 1], t[:, 0]], 1) / np.maximum(np.hypot(t[:, 0], t[:, 1]), 1e-9)[:, None]
            wob = np.zeros(len(s))
            for wl, a in ((14.0, 0.9), (4.0, 0.3), (1.2, 0.08)):       # the trace wanders at every scale
                knots = rng.standard_normal(int(s[-1] / wl) + 4)
                wob += a * ndi.map_coordinates(knots, [s / wl + 1], order=3, mode="nearest")
            p = p + (wob * f.get("wander", 1.0))[:, None] * nrm
            a = 0.0
            while a < s[-1]:
                L = rng.uniform(*f.get("segment_km", [3.0, 9.0]))
                sel = (s >= a - 0.4) & (s <= a + L)
                if sel.sum() > 3:
                    seg = p[sel] + rng.normal(0, f.get("step_km", 0.35)) * nrm[sel]
                    strength = rng.uniform(0.55, 1.0) * f.get("strength", 1.0)
                    sl = self.window(seg, 2.5)
                    m = self.line_mask(seg, sl)
                    if m.any():                                          # broken rock fades with distance from the fault (Savage & Brodsky 2011)
                        d = ndi.distance_transform_edt(~m) * self.dx / 1000.0
                        faultz[sl] = np.maximum(faultz[sl], strength * (1 + d / hw) ** -0.8 * smoothstep((2.4 - d) / 1.2))
                        allf[sl] |= m
                    self.fault_lines.append(seg)
                a += L + rng.uniform(-0.3, 0.9)                           # overlap or gap before the next segment
        fault_d = ndi.distance_transform_edt(~allf) * self.dx / 1000.0 if allf.any() else np.full(shape, 1e3)

        # mountain belts
        self.across_of = {}
        saddle = np.clip(1 + c["belt_saddles"] * self.noise("saddles", self.X, self.Y, 9, 2), 0.3, 1.9)
        for name, b in c["belts"].items():
            u = self.across(b["line"])
            self.across_of[name] = u
            wl_, wr_ = b["half_width_km"]
            prof = np.where(u < 0, np.exp(-(u / wl_) ** 2), np.exp(-(u / wr_) ** 2))
            if "strands_km" in b:                                         # parallel sub-ranges with long valleys between
                prof = prof * (1 + b.get("strand_depth", 0.3) * np.cos(2 * np.pi * u / b["strands_km"] + 1.5 * self.noise("strand_" + name, self.X, self.Y, 8, 2)))
            ends = 1.0
            if b.get("taper_km"):                                         # the belt dies away toward its ends
                p = curve(b["line"])
                d0, d1 = np.hypot(self.X - p[0, 0], self.Y - p[0, 1]), np.hypot(self.X - p[-1, 0], self.Y - p[-1, 1])
                ends = smoothstep(np.minimum(d0, d1) / b["taper_km"])
            U += b["uplift"] * prof * saddle * landw * ends
        U *= 1 - 0.35 * np.exp(-(fault_d / 1.2) ** 2)                    # ranges sag where faults cross them

        for i, p in enumerate(self.provinces):
            if p.get("after_belts"):
                province(i, p)

        # volcanoes: each is a pile built at its own time; kept as its own small raster
        self.vol = []
        for v in self.volcanoes:
            vents = np.asarray(v["vents"], float)
            R = v["radius_km"]
            sl = self.window(vents[:, :2], R * 2.3 + 1)
            X, Y = self.X[sl], self.Y[sl]
            lobes = np.clip(np.exp(v.get("lobes", 0.22) * self.noise("lobes_" + v["name"], X, Y, max(R / 1.6, 1.0), 3)), 0.7, 1.5)
            r0, c0 = self.rc(vents[:1, :2])
            floor = v.get("floor_m")
            if floor is None:
                floor = float(np.clip(h0[int(np.clip(r0[0], 0, self.ny - 1)), int(np.clip(c0[0], 0, self.nx - 1))], -1200, -60))
            additive = bool(v.get("on_land"))
            height = v["summit_m"] - (0.0 if additive else floor)
            skirt = max(1.2, 900.0 / max(height, 1.0))                    # how fast the flank drops once past its foot
            f = np.full(X.shape, -10.0, np.float32)
            for vx, vy, wt in vents:                                      # past its foot the flank carries on down to the sea floor
                t = np.hypot(X - vx, Y - vy) * lobes / R
                if v.get("shape") == "table":                           # flat-topped, gently domed, with a steep rim
                    g = np.where(t < 1, np.minimum(1 - 0.25 * t * t, (1 - t) / v["rim"]), -skirt * (t - 1))
                elif v.get("shape", "shield") == "strato":
                    a = v.get("concave", 2.2)
                    g = np.where(t < 1, (np.exp(-a * t) - np.exp(-a)) / (1 - np.exp(-a)), -skirt * (t - 1))
                else:
                    g = np.where(t < 1, 1 - t ** 0.9, -skirt * (t - 1))
                f = np.maximum(f, wt * g)
            for rift in v.get("rifts", []):
                d = self.dist_window(curve(rift), sl)
                f += 0.10 * np.exp(-(d / 2.0) ** 2) * np.clip(f * 3, 0, 1)
            f *= 1.0 / max(float(f.max()), 1e-6)
            rise = height * f
            if "caldera" in v:
                cx, cy, cr, cd = v["caldera"]
                rise -= cd * smoothstep(1.6 - np.hypot(X - cx, Y - cy) * lobes / cr)
            if v.get("terraces_m"):                                       # old shorelines raised in steps, as on Barbados
                T, z = v["terraces_m"], floor + rise
                rise = np.where(z > 0, z + 0.75 * (T * np.round(z / T) - z), z) - floor
            rise = (np.clip(rise, 0, None) if additive else rise).astype(np.float32)
            wv = np.clip(rise / 60.0, 0, 1)
            U[sl] = U[sl] * (1 - wv) + v.get("uplift", 0.0) * wv
            if not additive:
                on = (floor + rise) > -60
                land[sl][on] = self.lands.index(v["land"])
                prov[sl][on & (rise > 1)] = NONE
            self.vol.append(dict(name=v["name"], sl=sl, rise=rise, floor=floor, additive=additive, age=v["age_myr"] * 1e6,
                                 runoff=v.get("runoff_share", 1.0), land=v["land"], pile=v.get("pile")))
        self.U, self.h0, self.prov, self.land, self.landw, self.faultz, self.runoff = U, h0, prov, land, landw, faultz, runoff

    def dist_window(self, p, sl):
        m = self.line_mask(p, sl)
        return ndi.distance_transform_edt(~m) * self.dx / 1000.0 if m.any() else np.full(m.shape, 1e3)


_DESIGNS: dict = {}


def design(grid: Grid, cfg: dict) -> Design:
    key = hashlib.sha256((json.dumps(cfg, sort_keys=True) + repr(grid)).encode()).hexdigest()
    if key not in _DESIGNS:
        _DESIGNS.clear()
        _DESIGNS[key] = Design(grid, cfg)
    return _DESIGNS[key]


class World:
    """The design read on to a raster with square cells of `dx` metres covering the world grid.

    `box` (x0, x1, y0, y1 in world km) reads only that part of the world, for trying things on one region.
    """

    def __init__(self, dx: int, grid: Grid | None = None, cfg: dict | None = None, box=None):
        g = self.grid = grid or Grid.load()
        c = self.cfg = cfg or load_config()
        self.dx = dx
        D = self.design = design(g, c)
        self.lands = D.lands
        self.x0, self.x1, self.z0, self.z1 = g.x0, g.x1, g.z0, g.z1      # metres; a box is snapped to 1024 m lines of the grid
        if box is not None:
            snap = lambda v, o, lo, hi: int(min(max(o + round((v * 1000 - o) / 1024) * 1024, lo), hi))
            self.x0, self.x1 = snap(box[0], g.x0, g.x0, g.x1), snap(box[1], g.x0, g.x0, g.x1)
            self.z0, self.z1 = snap(box[2], g.z0, g.z0, g.z1), snap(box[3], g.z0, g.z0, g.z1)
        self.nx, self.ny = (self.x1 - self.x0) // dx, (self.z1 - self.z0) // dx
        self.xk = ((self.x0 + (np.arange(self.nx) + 0.5) * dx) / 1000.0).astype(np.float32)
        self.yk = ((self.z0 + (np.arange(self.ny) + 0.5) * dx) / 1000.0).astype(np.float32)
        self.X, self.Y = np.meshgrid(self.xk, self.yk)
        self._noise = D.noise
        lat = c["latitude"]
        self.lat = (lat["north_deg"] + (self.Y - lat["north_km"]) * (lat["south_deg"] - lat["north_deg"]) / (lat["south_km"] - lat["north_km"])).astype(np.float32)

        # the warp: every drawn shape wanders by a few km over tens of km, and by less over shorter distances
        wx, wy = np.zeros_like(self.X), np.zeros_like(self.X)
        for amp, wl in c["warp_km"]:
            wx += amp * self.noise(f"warp_x_{wl}", wl, 2)
            wy += amp * self.noise(f"warp_y_{wl}", wl, 2)
        self.Xw, self.Yw = self.X + wx, self.Y + wy
        self._dc = [((self.Yw - D.yk[0]) * 1000 / D.dx).astype(np.float32), ((self.Xw - D.xk[0]) * 1000 / D.dx).astype(np.float32)]
        rd = lambda a, order=1: ndi.map_coordinates(a, self._dc, order=order, mode="nearest")

        self.U = rd(D.U).astype(np.float64) * 1e-3                       # m per year
        self.prov, self.land_id = rd(D.prov, 0), rd(D.land, 0)
        self.landw = rd(D.landw)
        self.h0 = rd(D.h0) + 4 * self.noise("h0", 1.5, 3) * (self.landw > 0.5)
        if box is not None:                                              # land cut by the box edge is sunk, so nothing piles up against the edge
            e = np.minimum(np.minimum(np.arange(self.nx)[None, :], np.arange(self.nx)[None, ::-1]),
                           np.minimum(np.arange(self.ny)[:, None], np.arange(self.ny)[::-1, None])) * dx / 1000.0
            rim = 1 - smoothstep(e / 3.0)
            self.h0 = self.h0 * (1 - rim) + np.minimum(self.h0, -200.0) * rim
            self.U = self.U * (1 - rim)
        self.faultz = rd(D.faultz) * (self.prov != NONE)
        self.fault = self.faultz > 0.62
        self._across = {}
        self.runoff_share = rd(D.runoff)
        self.vol = []
        k = D.dx / dx
        pad = int(8000 / dx)
        for v in D.vol:                                                   # each volcano on its own window of this raster
            ro, co_ = (self.z0 - g.z0) // dx, (self.x0 - g.x0) // dx
            r0, r1 = max(0, int(v["sl"][0].start * k) - ro - pad), min(self.ny, int(v["sl"][0].stop * k) - ro + pad)
            c0, c1 = max(0, int(v["sl"][1].start * k) - co_ - pad), min(self.nx, int(v["sl"][1].stop * k) - co_ + pad)
            if r1 <= r0 or c1 <= c0:                                      # outside the box being read
                continue
            sl = (slice(r0, r1), slice(c0, c1))
            co = [self._dc[0][sl] - v["sl"][0].start, self._dc[1][sl] - v["sl"][1].start]
            rise = ndi.map_coordinates(v["rise"], co, order=1, mode="constant", cval=0.0 if v["additive"] else -1e4)
            if rise.max() < 1:
                continue
            self.runoff_share[sl][rise > 1] = v["runoff"]
            self.vol.append(dict(v, sl=sl, rise=rise))
        self.vol.sort(key=lambda v: -v["age"])
        self._rock_fields()

    def noise(self, name, wavelength_km, octaves=1):
        return self._noise(name, self.X, self.Y, wavelength_km, octaves, min_wl=2.5 * self.dx / 1000.0)

    def across(self, belt):
        if belt not in self._across:
            self._across[belt] = ndi.map_coordinates(self.design.across_of[belt], self._dc, order=1, mode="nearest")
        return self._across[belt]

    def inside(self, outline, smooth=True):
        """Km inside (+) or outside (-) a drawn outline, on this raster, wandering with the warp like everything else."""
        sl, sd = self.design.signed(outline, 6.0, smooth)
        co = [self._dc[0] - sl[0].start, self._dc[1] - sl[1].start]
        return ndi.map_coordinates(sd, co, order=1, mode="constant", cval=-1e3)

    def build(self, h, v):
        """Raise a volcano on the surface h."""
        s = h[v["sl"]]
        if v["additive"]:
            s += np.clip(v["rise"], 0, None)
        else:
            np.maximum(s, v["floor"] + v["rise"] + self.rough[v["sl"]] * np.clip(v["rise"] / 40.0, 0, 1), out=s)

    # ------------------------------------------------------------------ rock
    def _rock_fields(self):
        c = self.cfg
        units = c["rock"]["units"]
        self.unit_names = list(units)
        self.unit_id = {n: i for i, n in enumerate(self.unit_names)}
        self.k_unit = np.array([units[n]["k"] for n in self.unit_names]) * c["rock"]["reference_k"]
        self.sc_unit = np.array([units[n]["slope"] for n in self.unit_names])
        self.jointed = np.array([bool(units[n].get("jointed")) for n in self.unit_names])
        # joints in hard old rock: two families of long weak seams that curve and break off
        j = c["rock"]["joints"]
        seam = np.zeros((self.ny, self.nx), np.float32)
        bend = np.deg2rad(j["bend_deg"]) * self.noise("joint_bend", 16, 2)
        for i, az in enumerate(j["azimuths_deg"]):
            a = np.deg2rad(az) + bend
            along, acr = self.Xw * np.sin(a) - self.Yw * np.cos(a), self.Xw * np.cos(a) + self.Yw * np.sin(a)
            n = self._noise(f"joint_{i}", acr, along / j["stretch"], j["spacing_km"], 1)
            gate = self._noise(f"joint_gate_{i}", self.X, self.Y, j["length_km"], 2) > j["gate"]
            width = 0.5 * max(j["width_km"], 1.5 * self.dx / 1000.0) / j["spacing_km"] * 2.2
            seam = np.maximum(seam, np.where(gate, np.exp(-(n / width) ** 2), 0))
        self.seam = seam
        self.kfac = (np.exp(0.22 * self.noise("k_small", 3, 3)) * (1 + (c["fault_weakness"] - 1) * self.faultz)).astype(np.float32)
        self.scfac = np.exp(c["rock"]["slope_noise"] * self.noise("slope", 2.2, 3)).astype(np.float32)
        self.rough = 9 * self.noise("lava", 1.4, 4)
        self.fold_wander = self.noise("fold", 9, 2)
        self.dip_wander = self.noise("dip", 14, 2)
        self._pidx = {}
        flat = self.prov.ravel()
        order = np.argsort(flat, kind="stable")
        bounds = np.searchsorted(flat[order], np.arange(len(self.design.provinces) + 1))
        for i in range(len(self.design.provinces)):
            self._pidx[i] = order[bounds[i]:bounds[i + 1]]
        self._bodies = {}

    def _layers(self, r, z, idx):
        """The unit at height z for one recipe, on the cells idx."""
        X, Y = self.Xw.ravel()[idx], self.Yw.ravel()[idx]
        s = z + r.get("wander_m", 50) * self.dip_wander.ravel()[idx]
        if "dip" in r:                                                   # beds tilted down toward a compass bearing
            az, grad = np.deg2rad(r["dip"][0]), r["dip"][1]
            s = s + grad * (X * np.sin(az) - Y * np.cos(az))
        if "dome" in r:                                                  # beds draped over a dome, dipping away from its centre
            cx, cy, grad = r["dome"]
            s = s + grad * np.hypot(X - cx, Y - cy)
        if "folds" in r:
            wl, amp = r["folds"][:2]
            if "along" in r:
                u = self.across(r["along"]).ravel()[idx]
            else:
                az = np.deg2rad(r["folds"][2])
                u = X * np.cos(az) + Y * np.sin(az)
            s = s - amp * np.sin(2 * np.pi * u / wl + 1.3 * self.fold_wander.ravel()[idx])
        thick = np.cumsum(r["thick"])
        out = np.array([self.unit_id[n] for n in r["units"]], np.uint8)[np.minimum(np.searchsorted(thick, np.mod(s, thick[-1]), side="right"), len(thick) - 1)]
        if "bodies" in r:                                                # blobs of another rock, such as granite in gneiss
            b = r["bodies"]
            key = (b["unit"], b["size_km"])
            if key not in self._bodies:
                self._bodies[key] = self.noise(f"bodies_{b['unit']}", b["size_km"], 2)
            out[self._bodies[key].ravel()[idx] > b["above"]] = self.unit_id[b["unit"]]
        if "cap" in r:                                                   # a sheet of rock on top, above a height
            cp = r["cap"]
            key = (cp["unit"], cp["size_km"])
            if key not in self._bodies:
                self._bodies[key] = self.noise(f"cap_{cp['unit']}", cp["size_km"], 2)
            out[(self._bodies[key].ravel()[idx] > cp["above"]) & (z > cp["over_m"])] = self.unit_id[cp["unit"]]
        return out

    def rock(self, z: np.ndarray) -> np.ndarray:
        """The rock unit at height z (m) in every cell, as an index into unit_names."""
        out = np.full(z.shape, self.unit_id["sea_floor"], np.uint8)
        of, zf = out.ravel(), z.ravel()
        for i, p in enumerate(self.design.provinces):
            idx = self._pidx[i]
            if len(idx):
                of[idx] = self._layers(p["rock"], zf[idx], idx)
        out[self.fault] = self.unit_id["fault_rock"]
        pile = self.cfg["rock"]["volcanic_pile"]
        ids = np.array([self.unit_id[n] for n in pile["units"]], np.uint8)
        thick = np.cumsum(pile["thick"])
        for v in self.vol:                                               # lava and ash in sheets parallel to the slope they were built on
            if v["additive"]:
                continue
            depth = v["floor"] + v["rise"] - z[v["sl"]]
            m = (v["rise"] > 1) & (depth > -0.5)
            s = depth + 25 * self.dip_wander[v["sl"]]
            if v.get("pile"):                                            # its own rock, such as reef limestone
                vi, vt = np.array([self.unit_id[n] for n in v["pile"]["units"]], np.uint8), np.cumsum(v["pile"]["thick"])
                out[v["sl"]][m] = vi[np.minimum(np.searchsorted(vt, np.mod(s, vt[-1]), side="right"), len(vt) - 1)][m]
                continue
            out[v["sl"]][m] = ids[np.minimum(np.searchsorted(thick, np.mod(s, thick[-1]), side="right"), len(thick) - 1)][m]
        return out

    def erodibility(self, units: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Erodibility and steepest stable slope for a raster of rock units."""
        j = self.cfg["rock"]["joints"]["weakness"]
        k = self.k_unit[units] * self.kfac * np.where(self.jointed[units], 1 + (j - 1) * self.seam, 1.0)
        return k.astype(np.float32), (self.sc_unit[units] * self.scfac).astype(np.float32)


def preview(path: Path = ROOT / "out" / "planet" / "design.png"):
    """A quick look at the drawn design, before any erosion: provinces, uplift, belts, faults and volcanoes."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    w = World(256)
    D = w.design
    ext = [w.xk[0], w.xk[-1], w.yk[-1], w.yk[0]]
    h = w.h0.copy()
    for v in w.vol:
        w.build(h, v)
    fig, ax = plt.subplots(1, 2, figsize=(22, 12))
    ax[0].imshow(np.where(h > -70, np.nan, h), extent=ext, cmap="Blues_r", vmin=-1600, vmax=200)
    ax[0].imshow(np.where(h > -70, w.U * 1e3, np.nan), extent=ext, cmap="terrain", vmin=-0.3, vmax=1.2)
    ax[0].contour(w.xk, w.yk, h, [-70, 0], colors=["k", "w"], linewidths=[0.6, 0.3])
    ax[0].contour(w.xk, w.yk, w.fault.astype(float), [0.5], colors="r", linewidths=0.4)
    ax[0].set_title("uplift (mm/yr) on the starting land; black = low-sea shore; red = faults")
    rng = np.random.default_rng(1)
    cols = rng.uniform(0.25, 1, (256, 3))
    cols[NONE] = (0.1, 0.15, 0.3)
    ax[1].imshow(cols[w.prov], extent=ext)
    for i, p in enumerate(D.provinces):
        if not p["name"][-1].isdigit():
            c = np.mean(p["outline"], 0)
            ax[1].text(c[0], c[1], p["name"], fontsize=6, ha="center", color="k")
    for v in D.vol:
        ax[1].plot(D.xk[(v["sl"][1].start + v["sl"][1].stop) // 2], D.yk[(v["sl"][0].start + v["sl"][0].stop) // 2], "r^", ms=3)
    ax[1].contour(w.xk, w.yk, h, [-70, 0], colors=["k", "w"], linewidths=[0.6, 0.3])
    ax[1].set_title("provinces; red triangles = volcanoes")
    for a in ax:
        a.set_xticks(np.arange(-100, 101, 20)); a.set_yticks(np.arange(-80, 121, 20)); a.grid(alpha=0.25, lw=0.3)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=70, bbox_inches="tight")
    start_land = h > -70
    for i, n in enumerate(w.lands):
        m = start_land & (w.land_id == i)
        print(f"{n:12s} starting land {m.sum() * w.dx ** 2 / 1e6:6.0f} km2")
    return path


if __name__ == "__main__":
    print(preview())
