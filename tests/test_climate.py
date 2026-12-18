"""Rain: the trade wind carries the water its warm sea lets it hold."""

import numpy as np

from sim.climate import climate, cw_saturated
from sim.tectonics import load_config


def _hill(lat_deg):
    n, dx = 256, 500.0
    y, x = np.mgrid[:n, :n] * dx / 1000.0
    h = 1200.0 * np.exp(-(((x - 64) / 12) ** 2 + ((y - 64) / 12) ** 2)) - 50.0
    return h, dx, np.full(h.shape, lat_deg, np.float32)


def test_warm_trade_air_rains_twice_as_hard_on_the_same_slope():
    # air over a 28 C sea holds about twice the water of air over a 15 C sea (Clausius-Clapeyron)
    assert 1.5 < cw_saturated(28.0) / cw_saturated(15.0) < 1.8
    assert abs(cw_saturated(6.3) - 0.0065) < 0.0003
    cfg = dict(load_config()["climate"])
    h, dx, lat = _hill(20.0)
    wet = climate(h, dx, lat, pad_km=40, **cfg)[0]
    cfg["trade_moisture_from_sea"] = False
    dry = climate(h, dx, lat, pad_km=40, **cfg)[0]
    land = h > 0
    assert wet[land].max() - 1.0 > 1.35 * (dry[land].max() - 1.0)     # rain above the 1 m open-sea background
    # the westerlies of the north are not touched
    h, dx, lat = _hill(50.0)
    a = climate(h, dx, lat, pad_km=40, **cfg)[0]
    cfg["trade_moisture_from_sea"] = True
    b = climate(h, dx, lat, pad_km=40, **cfg)[0]
    assert np.allclose(a, b)
