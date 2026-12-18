"""Shared drawing helpers for hand-placed layout pieces (PROPOSALS) written into config/planet.yaml.

The builder (sim/tectonics.py) shows the design at x + warp(x). W() and P() write a world position at x + the widest
part of that warp, so a piece lands within about 1 km of where it is drawn and keeps the fine wobble every native coast has.
Never draw an island or a bay as an oval, capsule or straight-sided block: use blob, eel and wobble.
Import from the repository root:  sys.path.insert(0, "."); from studies.layout.shapes import W, P, blob, eel, wobble
"""
import zlib
import numpy as np
from scipy import ndimage as ndi
from sim.tectonics import Noise, load_config, Grid

cfg = load_config(); noise = Noise(Grid.load()); MIN = 2.5 * cfg["run"]["levels"][-1][0] / 1000.0


def warp(q):
    """Only the builder's widest warp is undone, so a piece lands within about 1 km of where it is drawn and keeps the
    same small-scale wobble as every native coast. Undoing all three made ruler-drawn shapes (Nick, 17 December)."""
    q = np.array(q, np.float32); X, Y = q[:, 0].copy(), q[:, 1].copy()
    amp, wl = cfg["warp_km"][0]
    q[:, 0] += amp * noise(f"warp_x_{wl}", X, Y, wl, 2, MIN); q[:, 1] += amp * noise(f"warp_y_{wl}", X, Y, wl, 2, MIN)
    return q


def W(pts, step=0.5):
    q = np.array(pts, np.float32); src = np.vstack([q, q[:1]]); out = []
    for a, b in zip(src[:-1], src[1:]):
        k = max(1, int(np.hypot(*(b - a)) / step)); out += [a + (b - a) * i / k for i in range(k)]
    keep = []                                            # the builder's spline refuses points that coincide
    for r in np.round(warp(out), 2):
        if not keep or np.hypot(*(r - keep[-1])) > 0.12: keep.append(r)
    while len(keep) > 3 and np.hypot(*(keep[0] - keep[-1])) <= 0.12: keep.pop()
    return "[" + ", ".join("[%.2f, %.2f]" % tuple(r) for r in keep) + "]"


def P(x, y): return [round(float(v), 2) for v in warp([(x, y)])[0]]


def rng(name): return np.random.default_rng(zlib.crc32(name.encode()))


def smooth_noise(r, n, sigma, wrap=False):
    v = ndi.gaussian_filter1d(r.standard_normal(n), max(sigma, 0.5), mode="wrap" if wrap else "nearest")
    return v / (np.abs(v).max() + 1e-9)


def blob(name, x, y, a, b, turn_deg=0.0, lump=0.3, k=44):
    """An irregular island or bay: half-axes a and b km, long axis turned clockwise from east, lobes and bights from the name."""
    r = rng(name); th = np.linspace(0, 2 * np.pi, k, endpoint=False); m = np.ones(k)
    for h, amp in ((2, 0.5), (3, 1.0), (4, 0.7), (5, 0.5), (7, 0.4), (9, 0.3), (13, 0.2)):
        m += lump * amp * r.uniform(0.4, 1.0) * np.cos(h * th + r.uniform(0, 2 * np.pi)) / 1.5
    m = np.clip(m, 0.45, 1.7); c, s = np.cos(np.deg2rad(turn_deg)), np.sin(np.deg2rad(turn_deg)); px, py = a * m * np.cos(th), b * m * np.sin(th)
    return np.stack([x + px * c - py * s, y + px * s + py * c], 1).tolist()


def eel(name, line, widths, lump=0.3, taper=(True, True), step=0.4):
    """A long island, finger or inlet along a bent line: its width varies, each side wanders on its own, the ends come to a point."""
    r = rng(name); q = np.array(line, float); d = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(q, axis=0).T))]); s = np.arange(0, d[-1] + step / 2, step); n = len(s)
    c = np.stack([ndi.gaussian_filter1d(np.interp(s, d, q[:, i]), 2.5, mode="nearest") for i in (0, 1)], 1)
    w = np.interp(s, d, np.broadcast_to(np.asarray(widths, float), (len(q),))) / 2
    f = np.ones(n)
    if taper[0]: f *= np.sqrt(np.clip((s + 0.15) / (1.4 * w), 0, 1))
    if taper[1]: f *= np.sqrt(np.clip((d[-1] - s + 0.15) / (1.4 * w), 0, 1))
    tg = np.gradient(c, axis=0); nr = np.stack([-tg[:, 1], tg[:, 0]], 1) / np.hypot(tg[:, 0], tg[:, 1])[:, None]
    c = c + nr * (0.35 * lump * w * smooth_noise(r, n, 3.0 / step))[:, None]
    def side():                                          # a wandering shore with a few coves and points of its own
        m = 1 + lump * (0.7 * smooth_noise(r, n, 1.4 / step) + 0.5 * smooth_noise(r, n, 0.45 / step))
        for _ in range(max(1, int(d[-1] / 3.0))):
            m -= r.uniform(0.3, 0.6) * (lump / 0.35) * np.exp(-((s - r.uniform(0.15, 0.85) * d[-1]) / r.uniform(0.35, 0.8)) ** 2) * r.choice([1, 1, -0.6])
        return np.clip(m, 0.3, 1.8)
    L = c + nr * (w * f * side())[:, None]; R = c - nr * (w * f * side())[:, None]
    return np.vstack([L, R[::-1]]).tolist()


def wobble(name, pts, amp=0.35, wl=3.0, step=0.4):
    """A hand-drawn outline with its straight sides made to wander by about amp km."""
    q = np.array(pts, float); src = np.vstack([q, q[:1]]); out = []
    for a, b in zip(src[:-1], src[1:]):
        k = max(1, int(np.hypot(*(b - a)) / step)); out += [a + (b - a) * i / k for i in range(k)]
    out = np.array(out); out = np.stack([ndi.gaussian_filter1d(out[:, i], 2.0, mode="wrap") for i in (0, 1)], 1)
    tg = np.roll(out, -1, 0) - np.roll(out, 1, 0); nr = np.stack([-tg[:, 1], tg[:, 0]], 1) / (np.hypot(tg[:, 0], tg[:, 1])[:, None] + 1e-9)
    return (out + nr * (amp * smooth_noise(rng(name), len(out), wl / step / 2.5, wrap=True))[:, None]).tolist()
