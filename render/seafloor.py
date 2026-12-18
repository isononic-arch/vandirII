"""The squeeze of the deep sea floor: true depth in metres to game depth in blocks. PROPOSAL, not wired into any stage.

The world floor is y -64 and sea level is y 63 (config/world.yaml, `vertical`; settled by Nick on 18 December 2026),
so the sea can be at most 127 blocks deep while the simulated floor reaches about 1,600 m. Every curve here keeps the
first `knee_m` metres of depth true (one block per metre: harbours, shelves, reefs, atoll lagoons stay life-size) and
squeezes everything deeper into the blocks left above the floor margin. Below the knee each curve:

- starts with slope 1 (no kink at the knee),
- rises strictly (no flat spot: two different depths never share a game depth before rounding),
- approaches `limit_blocks` and never reaches it.

Game depth D is the number of water blocks over the floor: the floor's top block is y = water_top_y - D, where
water_top_y = 62 is the top water block (vanilla, sea_level 63; Nick, 18 December 2026). Land h metres high has its
top block at y 62 + round(h): `top_block_y` is the one place this convention lives. (Until 18 December the squeeze
used y = 63 - D; every floor y in studies/seafloor/README.md is therefore one block higher than this code gives.)
Depths at or above the knee, and land (negative depth), pass through unchanged.

Three curves (study and numbers in studies/seafloor/README.md):

- "tanh":    D = k + R tanh(x / R)                       x = depth - k, R = limit - k
- "softlog": D = k + R (1 - exp(-a ln(1 + x / a) / R))    logarithmic at first, then bounded
- "relief":  slope given at knots (depth m, blocks per m), linear between them, integrated; after the last knot the
             slope decays exponentially so the curve closes on the limit. The knots follow the map's own relief.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[1]


def load(path=ROOT / "config" / "world.yaml") -> dict:
    """The `vertical.squeeze` block of config/world.yaml, with sea level and floor added."""
    v = yaml.safe_load(open(path))["vertical"]
    cfg = dict(v["squeeze"])
    cfg["sea_level"], cfg["floor_y"] = int(v["sea_level"]), int(v["floor_y"])
    cfg["water_top_y"] = int(v.get("water_top_y", cfg["sea_level"] - 1))
    return cfg


def limit_blocks(cfg: dict) -> float:
    """Deepest game depth the curves approach: the top water block down to the floor plus the bedrock and rock margin."""
    return float(cfg["water_top_y"] - (cfg["floor_y"] + cfg["margin_blocks"]))


def _tanh(x, r):
    return r * np.tanh(x / r)


def _softlog(x, r, a):
    return r * -np.expm1(-a * np.log1p(x / a) / r)


def _relief(x, r, knots_m, slopes):
    """Integral of a piecewise-linear slope over x >= 0, then an exponential tail that closes on r."""
    kx = np.asarray(knots_m, float)
    ks = np.asarray(slopes, float)
    seg = np.diff(kx) * (ks[:-1] + ks[1:]) / 2.0
    cum = np.concatenate([[0.0], np.cumsum(seg)])
    if kx[0] != 0.0 or ks[0] != 1.0:
        raise ValueError("the relief curve must start at the knee with slope 1")
    if np.any(ks <= 0) or np.any(np.diff(kx) <= 0):
        raise ValueError("knot depths must rise and slopes must be positive")
    if cum[-1] >= r:
        raise ValueError(f"the knots use {cum[-1]:.1f} blocks but only {r:.1f} are left below the knee")
    out = np.empty_like(x)
    inside = x <= kx[-1]
    xi = x[inside]
    i = np.clip(np.searchsorted(kx, xi, side="right") - 1, 0, len(kx) - 2)
    t = xi - kx[i]
    grad = (ks[i + 1] - ks[i]) / (kx[i + 1] - kx[i])
    out[inside] = cum[i] + ks[i] * t + 0.5 * grad * t * t
    room = r - cum[-1]
    tau = room / ks[-1]
    out[~inside] = cum[-1] + room * -np.expm1(-(x[~inside] - kx[-1]) / tau)
    return out


def game_depth(depth_m, cfg: dict, curve: str | None = None):
    """Game depth in blocks (float, not rounded) for a true depth in metres (positive down)."""
    d = np.asarray(depth_m, dtype=np.float64)
    scalar = d.ndim == 0
    d = np.atleast_1d(d)
    curve = curve or cfg["curve"]
    k = float(cfg["knee_m"])
    r = limit_blocks(cfg) - k
    if r <= 0:
        raise ValueError("the knee must lie above the floor limit")
    out = d.copy()
    deep = d > k
    x = d[deep] - k
    if curve == "tanh":
        s = _tanh(x, r)
    elif curve == "softlog":
        s = _softlog(x, r, float(cfg["softlog_a"]))
    elif curve == "relief":
        kn = np.asarray(cfg["relief_knots"], float)
        s = _relief(x, r, kn[:, 0] - k, kn[:, 1])
    else:
        raise ValueError(f"unknown curve {curve!r}")
    out[deep] = k + s
    return float(out[0]) if scalar else out.reshape(np.shape(depth_m))


def floor_y(depth_m, cfg: dict, curve: str | None = None):
    """Minecraft y of the sea floor's top block for a true depth in metres (rounded to whole blocks)."""
    return np.rint(cfg["water_top_y"] - game_depth(depth_m, cfg, curve)).astype(int)


def game_elevation(elev_m, cfg: dict, curve: str | None = None):
    """Height in blocks relative to the top water block: true above the knee depth, squeezed below it."""
    e = np.asarray(elev_m, dtype=np.float64)
    return np.where(e >= -cfg["knee_m"], e, -game_depth(np.maximum(-e, 0.0), cfg, curve))


def top_block_y(elev_m, cfg: dict, curve: str | None = None, squeeze: bool = True):
    """THE vertical convention: y of the top solid block for ground at elev_m metres (negative under the sea).
    Land: 62 + round(h), so feet stand at 63 + h. Sea: 62 - round(game depth). squeeze=False keeps true depth."""
    g = game_elevation(elev_m, cfg, curve) if squeeze else np.asarray(elev_m, dtype=np.float64)
    return np.rint(cfg["water_top_y"] + g).astype(np.int64)
