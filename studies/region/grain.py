"""Grid grain: the share of channel length that runs straight along one grid bearing (the same D8 flow direction) for
more than 400 m (iteration 1 measure, PROPOSAL). Diagonal steps count sqrt(2) x the cell.

    python3 -m studies.region.grain FILE x0,x1,y0,y1 [qmin_m3s ...]

FILE is a run file with q (m3/yr), recv (flat receiver index into the file's grid), ocean, dx, x0, z0: an 8 m tile or
the 64 m whole map. West's west_1 (inner box): 3.0 % of channels from 0.02 m3/s and 4.3 % from 0.2 m3/s at 8 m, against
25 % and 13 % at 64 m on the same box.
"""
from __future__ import annotations

import json
import sys

import numpy as np


def grain(path, box, qmin=0.02, run_m=400.0):
    d = np.load(path)
    dx, x0, z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
    nx = d["h"].shape[1]
    r0, r1 = int((box[2] - z0) // dx), int((box[3] - z0) // dx)
    c0, c1 = int((box[0] - x0) // dx), int((box[1] - x0) // dx)
    q = d["q"][r0:r1, c0:c1] / 3.156e7
    recv = d["recv"][r0:r1, c0:c1].astype(np.int64)
    oc = d["ocean"][r0:r1, c0:c1]
    shp = recv.shape
    rr, cc = np.divmod(recv, nx)
    rr, cc = rr - r0, cc - c0
    ii, jj = np.mgrid[:shp[0], :shp[1]]
    ok = (recv >= 0) & (rr >= 0) & (rr < shp[0]) & (cc >= 0) & (cc < shp[1])
    di, dj = np.where(ok, rr - ii, 0), np.where(ok, cc - jj, 0)
    ok &= (np.abs(di) <= 1) & (np.abs(dj) <= 1) & ((di != 0) | (dj != 0))
    ch = (ok & (q >= qmin) & ~oc).ravel()
    code = np.where(ch, ((di + 1) * 3 + (dj + 1)).ravel(), -1)
    R = np.clip((rr * shp[1] + cc).ravel(), 0, code.size - 1)
    nxt = np.where(ch & (code[R] == code), R, -1)                      # the next cell in the same direction
    donor = np.full(code.size, -1, np.int64)
    src = np.flatnonzero(nxt >= 0)
    donor[nxt[src]] = src                                               # at most one cell flows in in the same direction
    run = []
    for link in (nxt, donor):                                           # cells to the end of the run, each way
        n = ch.astype(np.int64)
        for _ in range(2000):
            new = np.where(link >= 0, 1 + n[np.clip(link, 0, None)], n)
            if np.array_equal(new, n):
                break
            n = new
        run.append(n)
    cells = run[0] + run[1] - 1
    step = np.where(np.isin(code, [0, 2, 6, 8]), np.sqrt(2.0), 1.0) * dx
    total = step[ch].sum()
    straight = step[ch & (cells * step >= run_m)].sum()
    return dict(file=str(path), qmin_m3s=qmin, channel_km=round(float(total) / 1000, 1),
                share_in_straight_runs_over_400m=round(float(straight / total), 4) if total else None)


if __name__ == "__main__":
    a = sys.argv[1:]
    b = [float(v) * 1000 for v in a[1].split(",")]
    for qm in [float(v) for v in a[2:]] or [0.02, 0.2]:
        print(json.dumps(grain(a[0], b, qm)))
