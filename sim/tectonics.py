"""Plates and rock: turns the design in config/planet.yaml into fields on a raster of the world.

The design is drawn as geological provinces (blocks of crust with their own uplift and rock), mountain
belts, faults, volcanoes and island chains. It is painted once on a fixed 128 m raster, then read on to
any cell size through a wandering warp, so no drawn line stays straight and every resolution sees the
same world. The rock model answers "what rock is at this place and this height", so a river cutting
down meets the layers in order and both sides of a valley show the same beds.

    python3 -m sim.tectonics      ->  out/planet/design.png, a quick look at the drawn design
"""

from __future__ import annotations

import os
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
    """The planet config. For side-by-side trials, the environment variable VANDIR_SET overrides values without
    editing the file: VANDIR_SET="run.river_boost.power=0.6,ice.enabled=false"."""
    cfg = yaml.safe_load(Path(path).read_text())
    for item in filter(None, os.environ.get("VANDIR_SET", "").split(",")):
        key, value = item.split("=", 1)
        node, *rest = cfg, *key.strip().split(".")
        for k in rest[:-1]:
            node = node.setdefault(k, {})
        node[rest[-1]] = yaml.safe_load(value)
    return cfg


def smoothstep(t):
    t = np.clip(t, 0, 1)
    return t * t * (3 - 2 * t)


def fold_det(wx, wy, k):
    """Jacobian determinant of the map x -> x + (wx, wy) on a raster of k km cells: below 0 it folds."""
    a, b = np.gradient(wx, k, axis=1), np.gradient(wx, k, axis=0)
    c, e = np.gradient(wy, k, axis=1), np.gradient(wy, k, axis=0)
    return (1 + a) * (1 + e) - b * c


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
        self._unfold = {}
        self.lands = list(cfg["lands"])
        self.provinces = [dict(p) for p in cfg["provinces"]]
        self.volcanoes = [dict(v) for v in cfg["volcanoes"]]
        self.areas = [dict(a) for a in cfg["seafloor"]["areas"]]
        self.banks = []                                                  # carbonate banks: (area name, top level, has a reef rim)
        self.islands = []                                                # every island drawn by rule: where it should come out, and how big
        self.warp_min_wl = 2.5 * cfg["run"]["levels"][-1][0] / 1000.0   # the finest warp the run reads, at its finest cell size
        for ch in cfg.get("chains", []):
            if "stations" in ch:
                self._stations(ch)
            if "swarm" in ch:
                self._swarm(ch)
            if "count" in ch:
                self._chain(ch)
        self._paint()

    # ------------------------------------------------------------------ the warp
    def warp(self, X, Y, min_wl=0.0, parts=None):
        """How far the design is read away from each world place, km: the world at (X, Y) shows the design at (X + wx, Y + wy).

        `parts` is the list of [amplitude, wavelength] warps to add (default: the whole of warp_km). Where those
        warps together would fold, a small correction (`unfold`) is added so the map never turns inside out."""
        parts = [tuple(p) for p in (parts if parts is not None else self.cfg["warp_km"])]
        wx, wy = np.zeros_like(X), np.zeros_like(X)
        for amp, wl in parts:
            wx += amp * self.noise(f"warp_x_{wl}", X, Y, wl, 2, min_wl)
            wy += amp * self.noise(f"warp_y_{wl}", X, Y, wl, 2, min_wl)
        cx, cy = self.unfold(tuple(parts))
        if cx is not None:
            co = [(np.asarray(Y) - self.yk[0]) * 1000 / self.dx, (np.asarray(X) - self.xk[0]) * 1000 / self.dx]
            wx = wx + ndi.map_coordinates(cx, co, order=1, mode="nearest").astype(wx.dtype)
            wy = wy + ndi.map_coordinates(cy, co, order=1, mode="nearest").astype(wy.dtype)
        return wx, wy

    def unfold(self, parts):
        """A correction to the warp, km, zero except where the warp folds or nearly does.

        The sum of the warps is not one-to-one everywhere: where the displacement changes by more than the distance
        moved (its Jacobian determinant falls to zero or below) the map folds, and the same drawn ground shows twice
        a few km apart. With warp_km as set, about 7 % of the map folded. Here the displacement is smoothed only in
        and around those places, a step at a time, until the determinant is above `fold_floor` everywhere; it is left
        exactly as it was elsewhere. Worked out once on this raster at the finest warp the run reads, and kept on disk.
        """
        key = (parts, self.warp_min_wl)
        if key in self._unfold:
            return self._unfold[key]
        floor = float(self.cfg.get("fold_floor", 0.2))
        tag = hashlib.sha256(repr((parts, self.warp_min_wl, floor, self.dx, self.grid.seed_for("warp"), self.nx, self.ny)).encode()).hexdigest()[:16]
        path = ROOT / "out" / "cache" / f"unfold_{tag}.npz"
        if path.exists():
            z = np.load(path)
            out = (z["cx"], z["cy"]) if z["cx"].size > 1 else (None, None)
        else:
            out = self._untangle(parts, floor)
            path.parent.mkdir(parents=True, exist_ok=True)
            np.savez_compressed(path, cx=out[0] if out[0] is not None else np.zeros(1), cy=out[1] if out[1] is not None else np.zeros(1))
        self._unfold[key] = out
        return out

    def _untangle(self, parts, floor):
        """Masked smoothing of the displacement (Laplacian untangling, as for tangled meshes) until no cell is below half the floor."""
        k = self.dx / 1000.0
        ux, uy = np.zeros(self.X.shape, np.float32), np.zeros(self.X.shape, np.float32)
        for amp, wl in parts:
            ux += amp * self.noise(f"warp_x_{wl}", self.X, self.Y, wl, 2, self.warp_min_wl)
            uy += amp * self.noise(f"warp_y_{wl}", self.X, self.Y, wl, 2, self.warp_min_wl)
        vx, vy = ux.copy(), uy.copy()
        for _ in range(3000):
            d = fold_det(vx, vy, k)
            if d.min() >= 0.75 * floor:
                break
            # a soft mask, so the correction has no kink at its edge for a finer raster to find
            m = np.clip(3.0 * ndi.gaussian_filter((d < floor).astype(np.float32), 2.0), 0, 1)
            m[m < 0.02] = 0.0
            vx += m * (ndi.gaussian_filter(vx, 2.0, truncate=3.0) - vx)
            vy += m * (ndi.gaussian_filter(vy, 2.0, truncate=3.0) - vy)
        if (vx == ux).all() and (vy == uy).all():
            return None, None
        return (vx - ux).astype(np.float32), (vy - uy).astype(np.float32)

    def place(self, c, r_km):
        """Where to draw a shape so that, read through the warp, it comes out centred on c at its own size.

        The warp is not area-preserving: over a few km it stretches or squeezes the design by up to about half,
        turns a round shape oval, and in places nearly folds. Over a disk of the given size it is close to an
        affine map p = c_d + J (x - c), fitted here by least squares. Drawing a shape through that map (centre c_d,
        offsets times J) undoes the stretch, so it comes out where and as big as it was written. Used for banks,
        which are wide enough for the fit to be smooth; islands are drawn straight in world km (see `_island`).
        Returns (c_d, J).
        """
        r = max(float(r_km), 1.0)
        g = np.linspace(-r, r, 17, dtype=np.float32)
        gx, gy = np.meshgrid(g, g)
        k = (gx * gx + gy * gy) <= r * r
        X, Y = (c[0] + gx[k]).astype(np.float32), (c[1] + gy[k]).astype(np.float32)
        wx, wy = self.warp(X, Y, self.warp_min_wl)
        A = np.stack([np.ones_like(gx[k]), gx[k], gy[k]], 1).astype(float)
        sx = np.linalg.lstsq(A, X + wx, rcond=None)[0]
        sy = np.linalg.lstsq(A, Y + wy, rcond=None)[0]
        J = np.array([[sx[1], sx[2]], [sy[1], sy[2]]])
        sv = np.linalg.svd(J, compute_uv=False)
        if sv.min() < 0.5 or sv.max() > 2.0:                             # where the warp nearly folds, only undo its mean stretch
            J = np.eye(2) * np.sqrt(max(abs(np.linalg.det(J)), 0.25))
        return np.array([sx[0], sy[0]]), J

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
        p = curve(ch["line"], step_km=0.25)
        if "span_km" in ch:                                               # only part of the curve
            s = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(p, axis=0).T))])
            p = p[(s >= ch["span_km"][0]) & (s <= ch["span_km"][1])]
        n = ch["count"]
        big = ch.get("biggest_at", 0.5)
        for i in range(n):
            rng = self._rng("chain", ch["name"], str(i + 1))                # each island its own stream: editing one re-rolls no other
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

    def _rng(self, *key):
        """A random stream of its own for one feature, from the world seed and the feature's names alone.

        Never share a stream between features: with one stream per chain, editing one island re-rolled every later one."""
        return np.random.default_rng(self.grid.seed_for(":".join(key)))

    def _stations(self, ch):
        """Islands set at named places along a curve, as on a real arc: each one drawn to a given size and shape.

        at_km is the distance along the curve; off_km moves the island sideways (positive = right-hand side
        looking along the curve). Every island is given its area (km2 of land once the sea has cut its shelf) and
        how long it is for its width (elong); the island comes out at that size and place whatever the warp does
        there (see `place`).
        """
        p = curve(ch["line"], step_km=0.25)
        s = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(p, axis=0).T))])
        for st in ch["stations"]:
            rng = self._rng("station", ch["name"], st["name"])            # each station its own stream: editing one re-rolls no other
            j = int(np.argmin(np.abs(s - st["at_km"])))
            tang = p[min(j + 2, len(p) - 1)] - p[max(j - 2, 0)]
            tang = tang / max(np.hypot(*tang), 1e-9)
            c = p[j] + st.get("off_km", 0.0) * np.array([-tang[1], tang[0]])
            ang = np.arctan2(tang[1], tang[0]) + np.deg2rad(st.get("turn_deg", 0.0))
            self._island(ch, st, c, ang, rng)

    def _swarm(self, ch):
        """Dozens of small islets and rocks scattered over a drowned platform: the Grenadines, the Virgin Islands.

        Sizes follow the island power law N(>A) ~ A^-b (studies/research/geography.md, B2); shapes are long for
        their width and turned roughly along the trend of the arc; none comes nearer to another than its own size.
        """
        sw = ch["swarm"]
        p = curve(ch["line"], step_km=0.25)
        s = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(p, axis=0).T))])
        sel = (s >= sw["span_km"][0]) & (s <= sw["span_km"][1])
        p, s = p[sel], s[sel]
        taken = [(i["x"], i["y"], np.sqrt(i["area_km2"] / np.pi) + sw.get("gap_km", 0.3)) for i in self.islands if i["kind"] != "bank"]
        for pr in self.provinces:                                        # and keep off the small drawn islets of other lands
            o = np.asarray(pr["outline"], float)
            r = float(np.hypot(*(o - o.mean(0)).T).max())
            if r < 2.0:
                taken.append((float(o[:, 0].mean()), float(o[:, 1].mean()), r + sw.get("gap_km", 0.3)))
        lo, hi = sw["area_km2"]
        b = sw.get("power", 0.6)
        n, tries = 0, 0
        while n < sw["count"] and tries < 40 * sw["count"]:
            tries += 1
            rng = self._rng("swarm", ch["name"], str(tries))              # each try its own stream: an islet moves only if a neighbour now blocks it
            j = rng.integers(0, len(p))
            tang = p[min(j + 2, len(p) - 1)] - p[max(j - 2, 0)]
            tang = tang / max(np.hypot(*tang), 1e-9)
            u = rng.uniform()
            area = lo * (1 - u * (1 - (hi / lo) ** -b)) ** (-1 / b)
            off = rng.normal(sw.get("off_km", 0.0), sw["scatter_km"])
            c = p[j] + off * np.array([-tang[1], tang[0]])
            r = np.sqrt(area / np.pi)
            if any(np.hypot(c[0] - x, c[1] - y) < r + rr for x, y, rr in taken):
                continue
            taken.append((c[0], c[1], r + sw.get("gap_km", 0.3)))
            el = float(np.exp(rng.uniform(*np.log(sw["elong"]))))
            st = dict(name=f"islet_{n + 1}", kind="volcano", area_km2=float(area), elong=el,
                      summit_m=float(sw["summit_m"][0] + sw["summit_m"][1] * np.sqrt(area)) * float(rng.uniform(0.7, 1.3)),
                      concave=float(rng.uniform(*sw["concave"])), age_myr=float(np.exp(rng.uniform(*np.log(sw["age_myr"])))),
                      floor_m=sw.get("floor_m"), lobes=sw.get("lobes", 0.25), shelf_km=sw.get("shelf_km", 0.15),
                      ribs=sw.get("ribs", 0.0), runoff_share=sw.get("runoff_share", 0.6), rock=sw.get("rock"))
            ang = np.arctan2(tang[1], tang[0]) + np.deg2rad(rng.normal(0, sw.get("turn_sd_deg", 30)))
            self._island(ch, st, c, ang, rng)
            n += 1

    def _island(self, ch, st, c, ang, rng):
        """One island, bank or table drawn at its intended place c (world km), long axis at angle ang."""
        name = f"{ch['name']}_{st['name']}"
        el = st.get("elong", 1.5)
        if "area_km2" in st:
            w = np.sqrt(4 * st["area_km2"] / (np.pi * el))
            L = w * el
        else:                                                             # older form: width and length given
            w, L = st["width_km"], st.get("length_km", st["width_km"])
        iwarp = ch.get("warp_km", self.cfg["warp_km"][-1:])               # islands keep only the warp's shortest wobble
        axis = np.array([np.cos(ang), np.sin(ang)])
        side = np.array([-axis[1], axis[0]])
        area = float(np.pi / 4 * w * L)
        if st["kind"] == "bank":                                          # a shallow platform of the sea floor, flat on top, steep at its edge
            th = np.linspace(0, 2 * np.pi, 49)[:-1]
            wob = rng.standard_normal(48)
            for _ in range(4):                                            # a rounded, wandering edge, not a polygon
                wob = 0.25 * np.roll(wob, 1) + 0.5 * wob + 0.25 * np.roll(wob, -1)
            rad = 1 + st.get("wobble", 0.3) * wob
            ex, ey = 0.5 * L * rad * np.cos(th), 0.5 * w * rad * np.sin(th)
            out = c + ex[:, None] * axis + ey[:, None] * side
            self.volcanoes.append(dict(name=name, land=ch["land"], vents=[[float(c[0]), float(c[1]), 1.0]], shape="bank", outline=out.tolist(),
                                       summit_m=float(st["depth_m"]), floor_m=-3000.0, radius_km=float(0.5 * max(w, L) * 1.4),
                                       edge_km=st.get("edge_km", 0.6), drop_m_km=st.get("drop_m_km", 450.0), lobes_km=st.get("lobes_km", 0.5),
                                       rough_m=st.get("rough_m", 4.0), age_myr=1e3, world=iwarp, runoff_share=1.0,
                                       pile=st.get("rock", {"units": ["limestone", "clay"], "thick": [120, 20]}),
                                       bank=dict(top_m=st.get("top_m"), reef=st.get("reef", True), depth_m=st["depth_m"])))
            self.islands.append(dict(name=name, kind="bank", x=float(c[0]), y=float(c[1]), area_km2=area, chain=ch["name"]))
            return
        shelf = st.get("shelf_km", ch.get("shelf_km", 0.4))               # the sea will cut a shelf about this wide all round
        if st["kind"] == "volcano":
            S, D = st["summit_m"], -(st.get("floor_m") or ch.get("floor_m", -400))
            cc = st.get("concave", ch.get("concave", 1.0))                # how hollow the flanks are: 2.2 is a steep-topped cone
            e = np.exp(-cc)
            ts = -np.log(D / (S + D) * (1 - e) + e) / cc                  # where the cone's profile crosses sea level
            wv = w + shelf
            n = max(1, int(round((L - w) / (0.5 * w))) + 1)
            peak = int(np.clip(round(st.get("peak", rng.uniform(0.2, 0.8)) * (n - 1)), 0, n - 1))
            vents = []
            for i in range(n):
                a = ((i / (n - 1)) - 0.5) * (L - w) if n > 1 else 0.0
                q = c + a * axis + rng.normal(0, 0.06 * w) * side
                wt = 1.0 if i == peak else float(rng.uniform(0.6, 0.88))
                vents.append([float(q[0]), float(q[1]), wt])
            self.volcanoes.append(dict(name=name, land=ch["land"], vents=vents, summit_m=float(S), radius_km=float(wv / 2 / ts),
                                       age_myr=st["age_myr"], shape="strato", concave=cc, floor_m=-D, lobes=st.get("lobes", ch.get("lobes", 0.12)),
                                       runoff_share=st.get("runoff_share", ch.get("runoff_share", 0.6)), uplift=st.get("uplift", 0.0),
                                       world=iwarp, area_km2=float(np.pi / 4 * (w + shelf) * (L + shelf)),
                                       ribs=st.get("ribs", ch.get("ribs", 0.0)), collapse=st.get("collapse"), crater=st.get("crater"),
                                       domes=st.get("domes", 0), fresh=st.get("fresh"), apron=st.get("apron"), pile=st.get("rock", ch.get("pile"))))
        else:                                                             # a table of raised reef limestone: it came out of the sea late
            S, D = st["top_m"], -(st.get("floor_m") or ch.get("floor_m", -400))
            w2, L2 = w + shelf, L + shelf
            rim = st.get("rim", 0.3)
            R = w2 / 2 / (1 - rim * D / (S + D))                          # so the shoreline comes out at the given size
            n = max(1, int(round((L2 - w2) / (0.45 * w2))) + 1)
            taper = st.get("taper", 0.0)                                  # one end narrower than the other: a pear, as Barbados
            vents = []
            for i in range(n):
                f = (i / (n - 1)) if n > 1 else 0.5
                along = (f - 0.5) * (L2 - w2)
                q = c + along * axis + rng.normal(0, 0.08 * w) * side
                wt = (1 - taper * f) if taper else float(rng.uniform(0.8, 1.0))
                vents.append([float(q[0]), float(q[1]), wt])
            self.volcanoes.append(dict(name=name, land=ch["land"], vents=vents, summit_m=float(S), radius_km=float(R), rim=rim,
                                       age_myr=st["age_myr"], shape="table", floor_m=-D, lobes=st.get("ragged", 0.2),
                                       terraces_m=st.get("terraces_m"), terrace_sharp=st.get("terrace_sharp", 0.75), pile=st.get("rock", ch.get("rock")),
                                       runoff_share=st.get("runoff_share", 0.15), uplift=st.get("uplift", 0.0),
                                       world=iwarp, area_km2=float(np.pi / 4 * w2 * L2)))
        self.islands.append(dict(name=name, kind=st["kind"], x=float(c[0]), y=float(c[1]), area_km2=area, chain=ch["name"],
                                 summit_m=float(st.get("summit_m", st.get("top_m", 0)))))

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
            sl, sd = self.signed(outline, 2 * e + 1 + s.get("lobes_km", 0), smooth="outline" in s)
            if s.get("lobes_km"):                                         # a bank edge wanders in lobes and re-entrants, as real reef fronts do
                sd = sd + s["lobes_km"] * self.noise("bank_" + s["name"], self.X[sl], self.Y[sl], 2.5, 3)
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
            sl = self.window(np.asarray(v["outline"]) if "outline" in v else vents[:, :2],
                             (v["edge_km"] * 3 + 4) if "outline" in v else (R * 2.3 + 1) * (1.3 if "area_km2" in v else 1.0))
            X, Y = self.X[sl], self.Y[sl]
            if v.get("world"):                                            # drawn in world km, bent only by the shortest wobble of the warp
                wx, wy = self.warp(X, Y, self.warp_min_wl, v["world"])
                X, Y = X + wx, Y + wy
            lobes = np.clip(np.exp(v.get("lobes", 0.22) * self.noise("lobes_" + v["name"], X, Y, max(R / 1.6, 1.0), 3)), 0.7, 1.5)
            r0, c0 = self.rc(vents[:1, :2])
            floor = v.get("floor_m")
            if floor is None:
                floor = float(np.clip(h0[int(np.clip(r0[0], 0, self.ny - 1)), int(np.clip(c0[0], 0, self.nx - 1))], -1200, -60))
            additive = bool(v.get("on_land"))
            height = v["summit_m"] - (0.0 if additive else floor)
            for _ in range(4 if "area_km2" in v else 1):                  # resize until the shore encloses the area asked for
                f = self._pile(v, X, Y, R, lobes, sl, height)
                if "area_km2" not in v:
                    break
                got = ((floor + height * f) > 0).sum() * (self.dx / 1000.0) ** 2
                if got <= 0 or abs(got / v["area_km2"] - 1) < 0.01:
                    break
                R *= float(np.clip(np.sqrt(v["area_km2"] / got), 0.6, 1.6))
            rise = height * f
            if "caldera" in v:
                cx, cy, cr, cd = v["caldera"]
                rise -= cd * smoothstep(1.6 - np.hypot(X - cx, Y - cy) * lobes / cr)
            if v.get("terraces_m"):                                       # old shorelines raised in steps, as on Barbados
                T, z = v["terraces_m"], floor + rise
                rise = np.where(z > 0, z + v.get("terrace_sharp", 0.75) * (T * np.round(z / T) - z), z) - floor
            rise = (np.clip(rise, 0, None) if additive else rise).astype(np.float32)
            wv = np.clip(rise / 60.0, 0, 1)
            if not v.get("world"):                                        # a pile drawn in world km sets these itself (World)
                U[sl] = U[sl] * (1 - wv) + v.get("uplift", 0.0) * wv
            if not additive and v.get("bank") is not None:                # a bank is sea floor: islands drawn on it keep their own land and rock
                on = ((floor + rise) > -60) & (prov[sl] == NONE)
                land[sl][on] = self.lands.index(v["land"])
            elif not additive:
                on = (floor + rise) > -60
                land[sl][on] = self.lands.index(v["land"])
                prov[sl][on & (rise > 1)] = NONE
            fresh = None
            if v.get("fresh"):                                            # a sheet of young ash and lava near the active vent
                fr = v["fresh"]
                t = self._polar(v, X, Y, R)[1]
                fresh = (fr[1] * smoothstep((fr[0] - t) / (0.25 * fr[0]))).astype(np.float32)
                if len(fr) > 2:                                           # with a tongue running down one side, as Montserrat's
                    az = np.deg2rad(fr[2])
                    th = self._polar(v, X, Y, R)[0]
                    dth = np.angle(np.exp(1j * (th - np.arctan2(-np.cos(az), np.sin(az)))))
                    fresh = np.maximum(fresh, fr[1] * smoothstep((np.deg2rad(fr[3]) - np.abs(dth)) / 0.3) * smoothstep((1.3 - t) / 0.2))
            self.vol.append(dict(name=v["name"], sl=sl, rise=rise, floor=floor, additive=additive, age=v["age_myr"] * 1e6,
                                 runoff=v.get("runoff_share", 1.0), land=v["land"], pile=v.get("pile"), fresh=fresh,
                                 world=bool(v.get("world")), uplift=v.get("uplift", 0.0), bank=v.get("bank")))
        self.U, self.h0, self.prov, self.land, self.landw, self.faultz, self.runoff = U, h0, prov, land, landw, faultz, runoff

    def _polar(self, v, X, Y, R):
        """Angle (radians, east = 0, south = +pi/2) and distance in radii from the highest vent."""
        vents = np.asarray(v["vents"], float)
        vx, vy = vents[int(np.argmax(vents[:, 2])), :2]
        dX, dY = X - vx, Y - vy
        return np.arctan2(dY, dX), np.hypot(dX, dY) / R

    def _pile(self, v, X, Y, R, lobes, sl, height):
        """The shape of a volcanic or limestone pile: 1 at the summit, 0 at the foot, negative past it."""
        vents = np.asarray(v["vents"], float)
        skirt = max(1.2, 900.0 / max(height, 1.0))                        # how fast the flank drops once past its foot
        f = np.full(X.shape, -1e3, np.float32)                            # past its foot the flank carries on down to the sea floor
        if v.get("shape") == "bank":                                      # flat top, then a steep fore-slope down to whatever floor is there
            sl2, sd = self.signed(v["outline"], 3 * v["edge_km"] + 2)
            co = [(Y - self.yk[sl2[0].start]) * 1000 / self.dx, (X - self.xk[sl2[1].start]) * 1000 / self.dx]
            sd = ndi.map_coordinates(sd, co, order=1, mode="nearest") + v["lobes_km"] * self.noise("bank_" + v["name"], X, Y, 2.5, 3)
            e = v["edge_km"]
            soft = -np.logaddexp(0, -sd / e * 3) * e / 3                  # 0 well inside, sd well outside, rounded at the brink
            z = v["summit_m"] + v["drop_m_km"] * soft + v["rough_m"] * self.noise("shelf", X, Y, 5, 3) * smoothstep(sd / e)
            return ((z - v["floor_m"]) / (v["summit_m"] - v["floor_m"])).astype(np.float32)
        for vx, vy, wt in vents:
            t = np.hypot(X - vx, Y - vy) * lobes / R
            if v.get("shape") == "table":                                 # flat-topped, gently domed, with a steep rim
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
        if v.get("shape") == "table" or not (v.get("ribs") or v.get("collapse") or v.get("crater") or v.get("domes") or v.get("apron")):
            return f
        th, t = self._polar(v, X, Y, R)
        up = np.clip(f, 0, 1)
        if v.get("apron"):                                                # a low platform of lava deltas and fan gravel on one side
            az, half, h_ap, reach = v["apron"]
            floor = v["summit_m"] - height
            lvl = -floor / height                                         # f at sea level
            a = v.get("concave", 2.2)
            e_ = np.exp(-a)
            ts = -np.log(lvl * (1 - e_) + e_) / a                         # where the cone meets the sea
            t_end = ts + reach / R
            ap = np.where(t < t_end, lvl + h_ap / height * (1 - t / t_end), lvl - 250.0 * R / height * (t - t_end))   # then a steep front
            b = np.deg2rad(az)
            dth = np.angle(np.exp(1j * (th - np.arctan2(-np.cos(b), np.sin(b)))))
            sw = smoothstep((np.deg2rad(half) - np.abs(dth)) / np.deg2rad(25))
            f = np.maximum(f, lvl - 1 + sw * (ap - lvl + 1))
        if v.get("ribs"):                                                 # radial ravines (ghauts) between smooth lava fans
            # noise read round circles that widen down the flank: ravines split and join on the way down, as real ones do
            rho = 1.2 + 4.5 * np.clip(t, 0, 1.4)
            nx_, ny_ = rho * np.cos(th), rho * np.sin(th)
            n = self.noise("ribs_" + v["name"], nx_, ny_, 1.0, 2)
            depth = 0.6 + 0.4 * self.noise("ribdepth_" + v["name"], nx_ * 0.5, ny_ * 0.5, 1.0, 1)
            trough = np.clip(1 - np.abs(n) / 0.45, 0, 1) ** 2 * np.clip(depth, 0.2, 1.4)
            env = smoothstep(t / 0.18) * np.clip(1.25 - t, 0, 1)
            f = f + v["ribs"] * env * (0.35 * n - trough)
        if v.get("collapse"):                                             # a horseshoe scar where a flank slid into the sea
            az, half, depth = v["collapse"]
            a = np.deg2rad(az)
            dth = np.angle(np.exp(1j * (th - np.arctan2(-np.cos(a), np.sin(a)))))
            s = smoothstep((np.deg2rad(half) - np.abs(dth)) / np.deg2rad(7)) * smoothstep((t - 0.12) / 0.12)
            f = f - depth * s * up
        if v.get("crater"):                                               # a summit crater, its rim slightly raised
            cr = v["crater"][0] / R
            f = f - v["crater"][1] / max(height, 1) * smoothstep(1.4 - t / cr) + 0.02 * np.exp(-((t - cr) / (0.5 * cr)) ** 2)
        if v.get("domes"):                                                # lava domes and plugs pushed up on the flanks: the Pitons
            rng = np.random.default_rng(self.grid.seed_for("domes:" + v["name"]))
            for _ in range(int(v["domes"])):
                at, ar = rng.uniform(-np.pi, np.pi), rng.uniform(0.25, 0.75)
                rd, hd = rng.uniform(0.06, 0.13), rng.uniform(0.08, 0.22)
                d = np.hypot(t * np.cos(th) - ar * np.cos(at), t * np.sin(th) - ar * np.sin(at)) / rd
                f = f + hd * np.clip(1 - d, 0, 1) ** 1.3
        return f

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
        wx, wy = D.warp(self.X, self.Y, min_wl=2.5 * dx / 1000.0)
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
        self.banks = []                                                  # the flat tops of shallow banks, on this raster
        k = D.dx / dx
        pad = int(8000 / dx)
        for v in D.vol:                                                   # each volcano on its own window of this raster
            ro, co_ = (self.z0 - g.z0) // dx, (self.x0 - g.x0) // dx
            r0, r1 = max(0, int(v["sl"][0].start * k) - ro - pad), min(self.ny, int(v["sl"][0].stop * k) - ro + pad)
            c0, c1 = max(0, int(v["sl"][1].start * k) - co_ - pad), min(self.nx, int(v["sl"][1].stop * k) - co_ + pad)
            if r1 <= r0 or c1 <= c0:                                      # outside the box being read
                continue
            sl = (slice(r0, r1), slice(c0, c1))
            if v.get("world"):                                            # an island drawn in world km: read in place, not through the warp
                co = [(self.Y[sl] - D.yk[0]) * 1000 / D.dx - v["sl"][0].start, (self.X[sl] - D.xk[0]) * 1000 / D.dx - v["sl"][1].start]
            else:
                co = [self._dc[0][sl] - v["sl"][0].start, self._dc[1][sl] - v["sl"][1].start]
            rise = ndi.map_coordinates(v["rise"], co, order=1, mode="constant", cval=0.0 if v["additive"] else -1e4)
            if rise.max() < 1:
                continue
            if v.get("bank"):                                             # where the bank's flat top is: coral may build it up
                b = v["bank"]
                self.banks.append(dict(sl=sl, inside=(v["floor"] + rise) > b["depth_m"] - 30, top_m=b["top_m"], reef=b["reef"]))
                rise = np.where((v["floor"] + rise) < -1500, -1e4, rise).astype(np.float32)
                self.vol.append(dict(v, sl=sl, rise=rise, fresh=None))
                continue
            if v.get("world"):
                wv = np.clip(rise / 60.0, 0, 1)
                self.U[sl] = self.U[sl] * (1 - wv) + v["uplift"] * 1e-3 * wv
                self.land_id[sl][(v["floor"] + rise) > -60] = self.lands.index(v["land"])
                self.prov[sl][rise > 1] = NONE
            self.runoff_share[sl][rise > 1] = v["runoff"]
            fresh = None if v.get("fresh") is None else ndi.map_coordinates(v["fresh"], co, order=1, mode="constant", cval=0.0)
            self.vol.append(dict(v, sl=sl, rise=rise, fresh=fresh))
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
            # build() lays the rough lava surface up to some metres above the smooth pile; young fields still have it,
            # and without this allowance their tops were left as sea floor (136 km2 of South-west, measured)
            m = (v["rise"] > 1) & (depth > -0.5 - np.clip(self.rough[v["sl"]] * np.clip(v["rise"] / 40.0, 0, 1), 0, None))
            s = depth + 25 * self.dip_wander[v["sl"]]
            if v.get("pile"):                                            # its own rock, such as reef limestone
                vi, vt = np.array([self.unit_id[n] for n in v["pile"]["units"]], np.uint8), np.cumsum(v["pile"]["thick"])
                out[v["sl"]][m] = vi[np.minimum(np.searchsorted(vt, np.mod(s, vt[-1]), side="right"), len(vt) - 1)][m]
                continue
            out[v["sl"]][m] = ids[np.minimum(np.searchsorted(thick, np.mod(s, thick[-1]), side="right"), len(thick) - 1)][m]
            if v.get("fresh") is not None and "ash" in self.unit_id:      # young ash and lava still lying on top, not yet cut through
                out[v["sl"]][m & (depth < v["fresh"]) & (depth > -0.5)] = self.unit_id["ash"]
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
