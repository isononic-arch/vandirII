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


def test_detached_water_counts_bodies_off_the_network():
    top = np.full((40, 40), 70)
    wtop = top.copy()
    top[:, :5] = 60
    wtop[:, :5] = 62                       # the sea along one edge
    top[10:13, 20:30] = 68
    wtop[10:13, 20:30] = 69                # a pool off the network
    top[30:33, 20:30] = 68
    wtop[30:33, 20:30] = 69                # an old loop, allowed
    allowed = np.zeros(top.shape, bool)
    allowed[30:33, 20:30] = True
    d = T.detached_water(wtop, top, allowed=allowed)
    assert len(d) == 1 and d[0][0] == 30 and d[0][2] == 69
    assert len(T.detached_water(wtop, top)) == 2


def test_breach_joins_a_creek_stopped_short_of_its_river():
    top = np.full((60, 60), 75)
    wtop = top.copy()
    top[:, 0:10] = 70
    wtop[:, 0:10] = 72                     # river along the edge, water y 72
    top[29:31, 14:50] = 72
    wtop[29:31, 14:50] = 73                # creek ending 4 blocks short, water y 73
    none = np.zeros(top.shape, bool)
    notch = T._breach(top, wtop, none, none, 8)
    assert notch.any() and not T.detached_water(wtop, top)
    assert (wtop[notch] == 72).all() and (top[notch] < 72).all()
    # a pool beyond the reach is left alone
    top2 = np.full((60, 60), 75); wtop2 = top2.copy()
    top2[:, 0:10] = 70; wtop2[:, 0:10] = 72
    top2[29:31, 30:50] = 72; wtop2[29:31, 30:50] = 73
    assert not T._breach(top2, wtop2, none, none, 8).any()


def test_creek_lines_wander_but_keep_their_ends():
    cfg = T.load_cfg()
    x = np.arange(0, 400, 8.0)
    P = np.c_[x, 4 * (np.arange(len(x)) % 2), np.full(len(x), 2.0), np.full(len(x), 1.0), np.full(len(x), 1.0)]
    D = T._wander(P, len(P), cfg["water"], 1.0, None, None)
    assert np.allclose(D[0, :2], P[0, :2]) and np.hypot(*(D[-1, :2] - P[-1, :2])) < 1.5
    z = D[:, 1]
    assert np.ptp(z) > 2.0                                     # it bends
    k = np.fft.rfft(z - z.mean())                              # but not as a regular wave of the 8 m zigzag (16 m)
    f16 = int(round(len(z) / 16))
    assert np.abs(k[f16 - 1:f16 + 2]).max() < 0.5 * np.abs(k[1:]).max()


def test_river_runs_on_to_the_sea_widening_with_its_bed_under_sea_level():
    cfg = T.load_cfg()
    wc = cfg["water"]
    # 8 m grid: land for x < 400, sea getting deeper beyond
    nx, ny = 100, 10
    h = np.where(np.arange(nx) * 8 < 400, 1.0, -(np.arange(nx) * 8 - 400) / 50.0)[None].repeat(ny, 0)
    ctx = {"h": h, "ocean": h < 0, "x0": 0, "z0": 0}
    x = np.arange(0, 700, 1.0)
    P = np.c_[x, np.full(len(x), 40.0), np.full(len(x), 10.0), np.full(len(x), 1.0), np.maximum(2.0 - x / 200, 0.0)]
    Q, mouth = T._river_mouth(P, ctx, wc)
    assert mouth is not None and mouth[-1] == 1.0 and mouth[0] == 0.0
    assert Q[-1, 0] < 700 and h[4, int(Q[-1, 0] // 8)] <= -wc["mouth_depth_m"] + 0.2      # stops once the sea is deep
    assert np.isclose(Q[-1, 2], 10.0 * wc["mouth_flare"]) and np.all(np.diff(Q[:, 2]) >= -1e-9)
    assert Q[-1, 4] == 0.0 and Q[-1, 4] - Q[-1, 3] <= -wc["mouth_depth_m"]


def test_fetch_is_high_on_an_open_shore_and_low_in_a_bay_head():
    oc = np.zeros((200, 200), bool)
    oc[:100, :] = True                       # open water to the north
    oc[100:160, 90:110] = True               # a narrow inlet running south
    f = T.fetch_exposure(oc, 8.0, 2000.0, 16, 200.0)
    open_shore, bay_head = f[101, 30], f[161, 100]
    assert open_shore > 0.3 and bay_head < 0.25 and open_shore > 2 * bay_head


def test_beach_strip_widens_with_exposure_and_respects_a_mask():
    cfg = T.load_cfg()
    sc = cfg["shore"]
    n = 64
    seadist = np.tile(np.arange(n, dtype=float), (n, 1))
    ok = np.ones((n, n), bool)
    flat, n1 = np.zeros((n, n)), np.zeros((n, n))
    lo, _, wlo = T.beach_strip(ok, seadist, np.full((n, n), sc["fetch_beach"][0] + 0.02), flat, n1, flat, sc)
    hi, ghi, whi = T.beach_strip(ok, seadist, np.full((n, n), sc["fetch_beach"][1]), flat, n1, flat, sc)
    none, _, _ = T.beach_strip(ok, seadist, np.full((n, n), sc["fetch_beach"][0] - 0.05), flat, n1, flat, sc)
    assert sc["beach_m"][0] <= wlo.max() < whi.min() <= sc["beach_m"][1]
    assert lo.sum() < hi.sum() and not none.any() and not ghi.any()       # exposed: sand, not gravel
    steep, _, ws = T.beach_strip(ok, seadist, np.full((n, n), sc["fetch_beach"][1]), flat + 20, n1, flat, sc)
    assert ws.max() < whi.min()
    allow = np.zeros((n, n), bool)
    allow[:, :5] = True
    m, _, _ = T.beach_strip(ok, seadist, np.full((n, n), sc["fetch_beach"][1]), flat, n1, flat, sc, allow=allow)
    assert m.any() and not (m & ~allow).any()


def test_missing_default_fine_falls_back_but_a_given_one_is_an_error(tmp_path):
    defaults = {"tile": tmp_path / "t.npz", "fine": tmp_path / "absent_fine.npz"}
    said = []
    p = T.input_paths({"tile": None, "fine": None}, defaults, log=said.append)
    assert p["fine"] is None and len(said) == 1 and "absent_fine" in said[0]
    with pytest.raises(SystemExit):
        T.input_paths({"fine": str(tmp_path / "also_absent.npz")}, defaults, log=said.append)
    real = tmp_path / "fine.npz"
    real.write_bytes(b"x")
    assert T.input_paths({"fine": str(real)}, defaults, log=said.append)["fine"] == real
