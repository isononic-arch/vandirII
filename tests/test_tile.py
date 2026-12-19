"""The West test tile writer (render/tile.py): palette, choices, and agreement between neighbouring regions."""
import os
from pathlib import Path

import numpy as np
import pytest

from render import tile as T

OUT = Path(os.environ.get("VANDIR_OUT") or Path(__file__).resolve().parents[1] / "out")


def test_palette_fits_and_has_flowing_water():
    B = T.Blocks(T.load_cfg())
    assert len(B.states) <= 255
    assert B.name(B.flow0) == "minecraft:water[level=1]" and B.name(B.flow0 + 6) == "minecraft:water[level=7]"
    names = [B.name(i) for i in range(len(B.states))]
    assert all(n.startswith("minecraft:") for n in names)
    for lo, hi in B.double.items():                    # two-block plants have both halves
        assert names[lo].endswith("[half=lower]") and names[hi].endswith("[half=upper]")
    assert "minecraft:grass_block" in names and "minecraft:air" == names[0]


def test_pick_keeps_proportions():
    n = 200_000
    w = [np.full(n, 0.2), np.full(n, 0.5), np.full(n, 0.3)]
    rng = np.random.default_rng(0)
    k = T.pick(w, [rng.random(n) for _ in w])
    share = np.bincount(k, minlength=3) / n
    assert np.allclose(share, [0.2, 0.5, 0.3], atol=0.01)


def test_noise_is_keyed_on_world_position():
    a = T.uniform(1000, 2000, 64, "t", [16, 4])
    b = T.uniform(1032, 2016, 64, "t", [16, 4])
    assert np.allclose(a[16:, 32:], b[:48, :32])
    w1 = T.white(5, 7, 16, "w")
    w2 = T.white(9, 7, 16, "w")
    assert np.array_equal(w1[:, 4:], w2[:, :12])


def test_bedding_is_deterministic():
    cfg = T.load_cfg()
    B = T.Blocks(cfg)
    a = T._bed_lut(cfg["rock"]["greywacke"]["beds"], 5, blocks=B)
    b = T._bed_lut(cfg["rock"]["greywacke"]["beds"], 5, blocks=B)
    assert np.array_equal(a, b) and len(set(a.tolist())) >= 3


@pytest.mark.skipif(not ((OUT / "region" / "L1_harbour_v3.npz").exists() and (OUT / "fine" / "harbour_v3_fine.npz").exists()),
                    reason="needs the third-cut harbour tile and its 8 m maps in out/")
def test_neighbouring_regions_agree():
    """Region B computed alone matches what region A computed for the same blocks in its halo."""
    cfg = T.load_cfg()
    paths = dict(T.INPUTS)
    paths.update(tile=OUT / "region" / "L1_harbour_v3.npz", fine=OUT / "fine" / "harbour_v3_fine.npz")
    ctx = T.build_context(cfg, paths, log=lambda *a: None)
    rx, rz = cfg["box"]["rx0"] + 1, cfg["box"]["rz0"] + 3
    a = T.ground(ctx, cfg, rx, rz)
    b = T.ground(ctx, cfg, rx + 1, rz)
    H = a["H"]
    # columns 512..512+H-1 of A's window are B's first H core columns
    ta = a["top"][H:H + 512, H + 512:H + 512 + H // 2]
    tb = b["top"][H:H + 512, H:H + H // 2]
    assert (ta == tb).mean() > 0.995
    sa = a["style"][H:H + 512, H + 512:H + 512 + H // 2]
    sb = b["style"][H:H + 512, H:H + H // 2]
    assert (sa == sb).mean() > 0.98
    wa = a["wtop"][H:H + 512, H + 512:H + 512 + H // 2]
    wb = b["wtop"][H:H + 512, H:H + H // 2]
    assert (wa == wb).mean() > 0.995
