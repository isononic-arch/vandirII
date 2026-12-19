"""New Vanton's harbour at 64 m against 8 m: the narrows' width and the basin's area (Nick approved the 64 m shape).

    python3 -m studies.region.harbour L0.npz L1.npz
"""
import sys

import numpy as np
from scipy import ndimage as ndi

from studies.region.measure import cut

NARROWS = (-84.0, -80.0, -31.0, -27.0)      # world km: the gap between the north shore and the city's peninsula
BASIN = (-81.0, -74.0, -32.0, -25.0)        # the basin behind it


def narrows_m(sea):
    land = ~sea
    lab, n = ndi.label(land)
    if n < 2:
        return None
    size = np.bincount(lab.ravel())[1:]
    a, b = np.argsort(size)[-2:] + 1
    d = ndi.distance_transform_edt(lab != a) * 8.0
    return float(d[lab == b].min())


def main(argv):
    for f in argv:
        d = np.load(f)
        sn = cut(d, tuple(v * 1000 for v in NARROWS), "ocean", 1) > 0.5
        sb = cut(d, tuple(v * 1000 for v in BASIN), "ocean", 1) > 0.5
        print(f"{f}: narrows {narrows_m(sn):.0f} m, water in the basin box {sb.sum() * 64e-6:.2f} km2")


if __name__ == "__main__":
    main(sys.argv[1:])
