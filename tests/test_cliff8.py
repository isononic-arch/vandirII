"""The sea-cliff step on a synthetic volcanic cone (PROPOSAL, iteration 8): cliffs grow, land is kept, guts stay low."""
import numpy as np
import yaml

from sim import cliff8
from studies.islands import measure


def cone(n=600, dx=8.0):
    y, x = np.mgrid[:n, :n]
    r = np.hypot(x - n / 2, y - n / 2) * dx
    h = 400.0 - 0.4 * r                                        # a 22 degree cone meeting the sea 1 km out (New Vincentia)
    names = list(yaml.safe_load(open(cliff8.ROOT / "config" / "planet.yaml"))["rock"]["units"].keys())
    units = np.full(h.shape, names.index("basalt"), np.uint8)
    return dict(h=h.astype(np.float32), ocean=h < 0, surf=np.maximum(h, 0).astype(np.float32), units=units,
                dx=dx, x0=-110000.0, z0=-40000.0)


def test_cliffs_grow_and_land_is_kept():
    d = cone()
    c = yaml.safe_load(open(cliff8.ROOT / "config" / "islands.yaml"))["cliff8"]
    from scipy import ndimage as ndi
    shore0 = ~d["ocean"] & ndi.binary_dilation(d["ocean"])
    h, ocean, stats = cliff8.build(d, c, log=lambda *a: None)
    shore1 = ~ocean & ndi.binary_dilation(ocean)
    # a face at the sea: the first land cells stand tens of metres up instead of a metre or two
    assert np.median(h[shore1]) > np.median(d["h"][shore0]) + 20
    assert measure.coast_cliffs(h.astype(float), ocean, 8.0)["cliff_height_med_m"] > 40
    land0, land1 = (~d["ocean"]).sum(), (~ocean).sum()
    if c["retreat_m"] == 0:
        assert land1 >= land0 * 0.99                          # no cut-back: the island keeps its land
    assert h.max() <= d["h"].max() + 1e-3                     # nothing rises above the summit
