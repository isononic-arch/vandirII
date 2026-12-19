"""South-west 8 m steps (PROPOSAL): the salt-lake water balance and the lava-age helpers on small synthetic ground."""
import numpy as np

from sim import lava_age, saltlake


def bowl(n=101, dx=8.0, depth=30.0):
    yy, xx = np.mgrid[:n, :n]
    r = np.hypot(yy - n // 2, xx - n // 2) * dx
    return 300.0 + depth * np.clip(r / (n * dx / 2), 0, 1.2) ** 2 - depth


def test_level_balances_inflow():
    h = bowl()
    dx = 8.0
    basin = h < 300.0 + 0.3
    deep = np.unravel_index(np.argmin(h), h.shape)
    net = 1.0
    for V in (2e4, 8e4, 1.5e5):
        z = saltlake.level_for(h, basin, deep, V, net, dx, 300.0)
        a = saltlake.pool(h, basin, deep, z).sum() * dx * dx
        assert abs(a * net - V) / V < 0.05
    # more water than the full hollow can lose: it stands at its spill level
    full = basin.sum() * dx * dx
    assert saltlake.level_for(h, basin, deep, 2 * full, net, dx, 300.0) == 300.0


def test_bench_is_monotone():
    h = np.linspace(290, 320, 400)[None, :].repeat(3, 0)
    c = dict(bench_below_m=2.0, bench_above_m=1.0, bench_squash=0.25, riser_m=2.5)
    out = saltlake.bench(h, np.ones_like(h, bool), 305.0, c)
    assert np.all(np.diff(out[1]) >= -1e-9)                       # never makes a new hollow
    assert np.allclose(out[:, :50], h[:, :50]) and np.allclose(out[:, -50:], h[:, -50:])


def test_trace_runs_downhill():
    h = bowl()
    p = lava_age.trace(h, 20, 20, 500, 8.0)
    z = h[p[:, 0], p[:, 1]]
    assert len(p) > 10 and np.all(np.diff(z) <= 0)
