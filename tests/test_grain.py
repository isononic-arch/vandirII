"""Grid-grain options (PROPOSAL, studies/grain/): off by default, and with them off the kernel is bit for bit the kernel of
03cc7e4 (the commit before the options), on the settings the 8 m pass uses (nonlinear creep, channel heads) and on the
64 m settings (linear creep)."""

import ctypes
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pytest

from sim import lem
from sim.lem import Params, step

ROOT = Path(__file__).resolve().parents[1]
BASE = "03cc7e4"


def _base_lib(tmp):
    src = subprocess.run(["git", "show", f"{BASE}:sim/lem.c"], cwd=ROOT, capture_output=True, text=True)
    if src.returncode != 0:
        pytest.skip("base commit not in this clone")
    c, so = Path(tmp) / "lem0.c", Path(tmp) / "lem0.so"
    c.write_text(src.stdout)
    subprocess.run(["gcc", "-O3", "-march=native", "-shared", "-fPIC", "-o", str(so), str(c), "-lm"], check=True)
    lib = ctypes.CDLL(str(so))
    p = np.ctypeslib.ndpointer
    f32, f64 = p(np.float32, flags="C"), p(np.float64, flags="C")
    lib.lem.argtypes = [f64, f32, f32, f32, f32, f32, f32, f32, f32, f64, f64, p(np.uint8, flags="C"), p(np.int32, flags="C"),
                        ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int] + [ctypes.c_double] * 31 + [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int]
    return lib


def _ground(n=96, seed=3):
    rng = np.random.default_rng(seed)
    c = (np.arange(n) + 0.5) - n / 2
    r = np.hypot(c[None, :], c[:, None]) * 8.0
    h = np.where(r < 300, 5 + 120 * (1 - r / 300), -10.0) + rng.normal(0, 1.0, (n, n)) * (r < 280)
    return h


def _run(fn_lib, h0, par, dx=8.0, iters=6):
    lib_save = lem._LIB
    try:
        lem._LIB = fn_lib
        h = h0.copy()
        sed = np.zeros(h.shape, np.float32)
        wave = np.zeros(h.shape, np.float32)
        z = np.zeros(h.shape, np.float32)
        q, surf, ocean, recv = step(h, sed, wave, z, np.full(h.shape, 1.4e-4, np.float32), np.full(h.shape, 1.5, np.float32),
                                    np.full(h.shape, 0.8, np.float32), z, dx, iters, 500.0, 0.0, par, origin=(10, 20), salt=7)
        return h, sed, q
    finally:
        lem._LIB = lib_save


def test_grain_off_by_default():
    assert Params().grain == 0


@pytest.mark.parametrize("kw", [dict(kd=0.005, nl_creep=1.0, a_ch=2000.0, a_lat=0.3), dict(kd=0.002), dict(kd=0.02, kw=4e-3)])
def test_grain_off_is_base_kernel(kw):
    new = lem._lib()
    with tempfile.TemporaryDirectory() as tmp:
        base = _base_lib(tmp)

        class Shim:                       # the base kernel has no salt replay (salt_fix, salt_used) nor `grain`: drop them
            def __init__(self, lib):
                self.lib = lib

            def lem(self, *a):
                return self.lib.lem(*a[:-3])

        h0 = _ground()
        par = Params(**kw)
        a = _run(new, h0, par)
        b = _run(Shim(base), h0, par)
        for x, y in zip(a, b):
            assert np.array_equal(x, y)


def test_iso_creep_changes_ground():
    h0 = _ground()
    a = _run(lem._lib(), h0, Params(kd=0.005, nl_creep=1.0))
    b = _run(lem._lib(), h0, Params(kd=0.005, nl_creep=1.0, grain=1))
    assert not np.array_equal(a[0], b[0])
    assert np.abs(a[0] - b[0]).mean() < 0.5          # a small change in how creep acts, not a different landscape


# ------------------------------------------------------------------------------------------------ the warp (sim/grain8.py)
class _FakeWhole:
    """A small whole map: an island with a lake, 64 m cells, cut as sim.region.Whole cuts."""

    def __init__(self):
        from sim.region import Whole
        n = 200
        self.dx, self.x0, self.z0 = 64, -6400, -6400
        y, x = np.mgrid[0:n, 0:n]
        r = np.hypot(x - n / 2, y - n / 2) * 64
        h = 400 * np.cos(r / 4000) + 20 * np.sin(x / 7.0) * np.cos(y / 5.0) - 50
        lake = np.hypot(x - 120, y - 100) * 64 < 400
        self.l0 = dict(ocean=h < 0, riv_lake=lake, h=h.astype(np.float32), runoff=np.ones((n, n), np.float32),
                       q=np.full((n, n), 1e5, np.float32))
        self.ck = dict(h=h.astype(np.float32))
        self.cut = lambda a, box, pad: Whole.cut(self, a, box, pad)

    def natural_q(self):
        return self.l0["q"]


def test_warp_off_returns_whole():
    from sim import grain8
    w = object()
    assert grain8.wrap(w, {"region": {}}) is w
    assert grain8.wrap(w, {"region": {"grain": {"warp": {"enabled": False}, "corridor": {"enabled": False}}}}) is w
    assert grain8.creep_bits({"region": {}}) == 0


def test_warp_still_at_coast_and_agrees_across_boxes():
    from sim.grain8 import WarpedWhole
    from sim.tectonics import load_config
    W = _FakeWhole()
    c = dict(load_config()["region"]["grain"]["warp"], enabled=True, summit_min_m=1e9, lands=None)
    a, b = (-4096, 2048, -4096, 2048), (-3072, 4096, -3072, 3072)
    u1, v1 = WarpedWhole(W, c).shift(a, 0)
    u2, v2 = WarpedWhole(W, c).shift(b, 0)
    sea = W.cut(W.l0["ocean"], a, 0)
    assert np.all(u1[sea] == 0) and np.all(v1[sea] == 0)
    assert np.abs(u1).max() > 5                                  # it does move inland ground
    # the overlap, away from both boxes' edge bands (2 km), is the same field
    o1 = (slice(48, 64), slice(48, 64))                          # box a cells over x -1024..0, y -1024..0
    o2 = (slice(32, 48), slice(32, 48))                          # the same cells in box b
    assert np.allclose(u1[o1], u2[o2]) and np.allclose(v1[o1], v2[o2])
    # heights read through the warp keep the sea where it is
    hw = WarpedWhole(W, c).cut(W.l0["h"], a, 0)
    h = W.cut(W.l0["h"], a, 0)
    assert np.array_equal(hw < 0, h < 0) or (np.sum((hw < 0) != (h < 0)) <= 2)


def test_jiggle_off_is_identity():
    from sim import grain8
    h, sed = np.zeros((8, 8)), np.zeros((8, 8), np.float32)
    a, b = grain8.jiggle(h, sed, None, (0, 512, 0, 512), 32, {"region": {"grain": {"jiggle": {"enabled": False}}}})
    assert a is h and b is sed
    a, b = grain8.jiggle(h, sed, None, (0, 512, 0, 512), 32, {"region": {}})
    assert a is h and b is sed


def test_warp_only_on_listed_lands():
    from sim.grain8 import WarpedWhole
    from sim.tectonics import load_config
    W = _FakeWhole()
    n = W.l0["h"].shape[0]
    W.l0["land_id"] = np.where(W.l0["ocean"], 255, 1).astype(np.uint8)
    W.l0["lands"] = np.array(["north", "west"])
    c = dict(load_config()["region"]["grain"]["warp"], enabled=True, summit_min_m=1e9)
    box = (-4096, 2048, -4096, 2048)
    u, v = WarpedWhole(W, dict(c, lands=["east"])).shift(box, 0)
    assert np.all(u == 0) and np.all(v == 0)
    u, v = WarpedWhole(W, dict(c, lands=["west"])).shift(box, 0)
    assert np.abs(u).max() > 5
