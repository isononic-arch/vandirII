"""Fast checks of the ice-age step (sim/ice.py) on small synthetic ground."""
import numpy as np

from sim.ice import Params, carve

DX = 64.0


def valley(n=96, depth=600.0, top=1800.0):
    """A V-shaped valley running south to a sea at the south edge, with a sea margin all round."""
    y, x = np.mgrid[:n, :n].astype(float)
    h = top - 12.0 * y + depth * (np.abs(x - n / 2) / (n / 2)) - depth
    h = np.minimum(h, top)
    edge = np.minimum.reduce([y, x, n - 1 - x, n - 1 - y])
    return np.where(edge < 4, -50.0, h)


def fast():
    return Params(years=10e3, update_yr=2500.0, spinup=2, stages=((1.0, 1.0, -120.0),))


def test_no_ice_on_warm_ground():
    h = valley()
    out = carve(h, np.full(h.shape, 1.0), np.full(h.shape, 25.0), DX, fast())
    assert out["ice_max"].max() == 0
    assert np.array_equal(out["bed"], h.astype(np.float32))


def test_v_valley_widens_and_flattens():
    h = valley()
    out = carve(h, np.full(h.shape, 3.0), np.full(h.shape, -4.0) - 0.006 * h, DX, Params(years=40e3, spinup=2, stages=((1.0, 1.0, -120.0),)))
    assert out["ice_max"].max() > 50
    row = 48
    def floor_width(prof, rise=60.0):          # cells within `rise` m of the valley bottom
        return int((prof < prof.min() + rise).sum())
    before, after = h[row, 8:-8], out["bed"][row, 8:-8].astype(float)
    assert after.min() < before.min() - 20          # cut down
    assert floor_width(after) > floor_width(before)  # flatter, wider floor


def test_carving_never_raises_bedrock_and_is_deterministic():
    h = valley()
    rain, temp = np.full(h.shape, 2.5), np.full(h.shape, 2.0) - 0.006 * h
    a = carve(h, rain, temp, DX, fast(), origin=(-64000.0, -32000.0))
    b = carve(h, rain, temp, DX, fast(), origin=(-64000.0, -32000.0))
    assert (a["bed"] <= h + 1e-3).all()
    assert (a["till"] >= 0).all()
    for k in ("h", "bed", "till", "ice_max"):
        assert np.array_equal(a[k], b[k])
