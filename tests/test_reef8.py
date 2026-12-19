"""The 8 m reef step (sim/reef8.py) on a small made-up island: a cone in a ring of 64 m-rule reef flat."""

import numpy as np
import yaml

from sim import reef8


def island(n=720, dx=8.0):
    y, x = np.mgrid[:n, :n]
    r = np.hypot(x - n / 2, y - n / 2) * dx
    h = 300 - r * 0.25                                   # a cone 300 m high, 1.2 km across at the shore
    h = np.where(r > 1200, -1.6, h)                      # the 64 m rule's flat reef platform out to 2.2 km
    h = np.where(r > 2200, -1.6 - (r - 2200) * 0.6, h)   # then the flank drops away
    names = list(yaml.safe_load(open(reef8.ROOT / "config" / "planet.yaml"))["rock"]["units"].keys())
    units = np.full(h.shape, names.index("basalt"), np.uint8)
    units[(h < 0) & (h > -2)] = names.index("reef")
    q = np.zeros(h.shape, np.float32)
    q[int(n / 2), int(n / 2 + 1200 / dx) - 1] = 1.0 * 3.15e7   # one stream of 1 m3/s reaching the east shore
    return dict(h=h.astype(np.float32), ocean=h < 0, q=q, units=units, dx=dx, x0=60000.0, z0=110000.0,
                surf=np.maximum(h, 0).astype(np.float32)), r


def test_reef_flat_lagoon_and_pass():
    d, r = island()
    c = reef8.load_cfg()
    c["class_points"] = [[61.6, 111.6, "barrier"]]
    h, code, units, stats, P, sea = reef8.build(d, c, log=lambda *a: None)
    S = reef8.SHORE
    flat = code == S["reef_flat"]
    assert flat.any() and np.allclose(np.median(h[flat]), c["flat_m"], atol=0.6)          # the flat at low tide
    lagoon = code == S["lagoon_sand"]
    assert lagoon.any()
    assert 5 < -np.median(h[lagoon]) < 45                                                 # a real lagoon's depth
    assert (code == S["pass"]).any() and stats["passes_river"] == 1                       # the stream's pass
    front = code == S["reef_front"]
    assert front.any() and (r[front] > 1950).all()                                        # the front is at the platform edge (ragged by up to about 200 m)
    assert (h[(r < 1150)] == d["h"][(r < 1150)]).all()                                    # the island itself untouched
    land_new = (h > 0) & d["ocean"]
    rubble = (code == S["reef_flat"]) & (h <= 0.3)                                        # rubble just awash on the windward flat
    assert (np.isin(code[land_new], [S["motu_sand"], S["boulder_shore"], S["strand_forest"]]) | rubble[land_new]).all()  # otherwise new land only as motu (rubble edges)
    assert h[np.isin(code, [S["motu_sand"], S["strand_forest"]])].max() < 6.0
