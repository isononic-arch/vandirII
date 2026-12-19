"""The scoured-ground step (PROPOSAL, sim/scoured.py): off by default, keyed to the world, keeps the long wave."""

import numpy as np
import yaml

from sim import scoured as S


def _ground(x0, y0, n, dx=8.0):
    X, Y = np.meshgrid(x0 + (np.arange(n) + 0.5) * dx, y0 + (np.arange(n) + 0.5) * dx)
    h = 900.0 + 0.01 * X + 20 * np.sin(X / 1500.0) * np.cos(Y / 1700.0)
    return X, Y, h


def _run(x0, y0, n, method):
    X, Y, h = _ground(x0, y0, n)
    c = S.load_cfg()
    c["method"] = method
    c["process"]["erosion"]["steps"] = 40
    z = np.zeros(h.shape, bool)
    fx, fy = np.full(h.shape, -0.8), np.full(h.shape, 0.6)
    h2, _, f, _ = S.apply(h, np.zeros(h.shape), z, z, np.full(h.shape, 400.0), fx, fy, X, Y, 8.0, c, log=lambda *a: None)
    return X, Y, h, h2


def test_off_by_default():
    cfg = yaml.safe_load(open(S.ROOT / "config" / "iceforms.yaml"))
    assert cfg["scoured"]["enabled"] is False


def test_process_agrees_between_overlapping_windows():
    # two windows offset by 1.6 km; inside both, more than 1.6 km from either edge (the long-wave filter reaches
    # 1.2 km), the results are identical
    n, off, m = 700, 200, 200
    _, _, _, a = _run(-64000.0, -62000.0, n, "process")
    _, _, _, b = _run(-62400.0, -62000.0, n, "process")
    da = a[m:-m, off + m:n - m]
    db = b[m:-m, m:n - off - m]
    assert da.size > 10000
    assert np.abs(da - db).max() < 1e-6


def test_long_wave_kept_and_relief_added():
    X, Y, h, h2 = _run(-64000.0, -62000.0, 400, "process")
    from scipy import ndimage as ndi
    dz = (h2 - h)[60:-60, 60:-60]
    assert 0.5 < dz.std() < 10
    assert np.abs(ndi.gaussian_filter(h2 - h, 50)[100:-100, 100:-100]).max() < 1.5
