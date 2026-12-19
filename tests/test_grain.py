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

        class Shim:                       # the base kernel has no `grain` argument: drop it
            def __init__(self, lib):
                self.lib = lib

            def lem(self, *a):
                return self.lib.lem(*a[:-1])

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
