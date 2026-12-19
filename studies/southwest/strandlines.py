"""Old lake shorelines measured on real ground: Lake Abert's west shore (Oregon), USGS 3DEP 1/3 arc-second DEM
(about 10 m), read through the 3DEP ImageServer at 9.9 m in UTM zone 10.

    python3 -m studies.southwest.strandlines

Benches are found on shore-normal profiles (rows across the west shore, which runs north-south): a bench is a run of
at least 30 m sloping under bench_deg between steeper ground above and below; its riser is the rise to the next bench.
"""
import json
import subprocess
import urllib.parse
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[2]
CACHE = ROOT / "out" / "southwest" / "real" / "3dep"
URL = "https://elevation.nationalmap.gov/arcgis/rest/services/3DEPElevation/ImageServer/exportImage?"
BOX = (-120.32, 42.60, -120.18, 42.72)               # Lake Abert's north-west and west shore
LAKE_M = 1296.5                                      # today's shore on the DEM (the lake surface reads 1295 to 1296)
TOP_M = 1380.0                                       # pluvial Lake Chewaucan's highest shoreline is near 1,378 m


def fetch(j, i, nx=2, ny=2):
    import tifffile
    fn = CACHE / f"abert_{j}{i}.tif"
    if not fn.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        x0 = BOX[0] + (BOX[2] - BOX[0]) * i / nx
        x1 = BOX[0] + (BOX[2] - BOX[0]) * (i + 1) / nx
        y1 = BOX[3] - (BOX[3] - BOX[1]) * j / ny
        y0 = BOX[3] - (BOX[3] - BOX[1]) * (j + 1) / ny
        q = dict(bbox=f"{x0},{y0},{x1},{y1}", bboxSR=4326, imageSR=32610, size="600,700", format="tiff",
                 pixelType="F32", interpolation="RSP_BilinearInterpolation", f="json")
        r = json.loads(subprocess.run(["curl", "-s", "--max-time", "90", URL + urllib.parse.urlencode(q)],
                                      capture_output=True, text=True).stdout)
        subprocess.run(["curl", "-s", "--max-time", "120", "-o", str(fn), r["href"]], check=True)
    return tifffile.imread(fn).astype(np.float64)


def benches(prof, dx, flat_share=0.4, steep_share=1.5, min_run_m=30.0, mean_m=150.0):
    """Benches and risers on one profile running uphill from the shore, judged against the profile's own mean slope over
    mean_m (so a strandline on a 3 degree fan counts as on a 12 degree slope). Returns benches as (height, width m) and
    risers as (height, rise m)."""
    p = ndi.gaussian_filter1d(prof, 1.0)
    s = np.degrees(np.arctan(np.gradient(p, dx)))
    sm = ndi.uniform_filter1d(s, max(3, int(mean_m / dx)))
    ok = (sm > 1.0) & (sm < 15.0)
    out, ris = [], []
    lab, n = ndi.label((s < flat_share * sm) & ok)
    for k in range(1, n + 1):
        idx = np.flatnonzero(lab == k)
        if len(idx) * dx >= min_run_m and 3 <= idx[0] and idx[-1] <= len(p) - 4:
            out.append((float(p[idx].mean()), len(idx) * dx))
    lab, n = ndi.label((s > steep_share * sm) & ok)
    for k in range(1, n + 1):
        idx = np.flatnonzero(lab == k)
        if 2 <= len(idx) and 3 <= idx[0] and idx[-1] <= len(p) - 4:
            ris.append((float(p[idx].mean()), float(p[idx[-1] + 1] - p[idx[0] - 1])))
    return out, ris


def main():
    rows, risers, length = [], [], 0.0
    for j, i, cols in [(0, 0, (180, 360)), (1, 0, (230, 400))]:
        a = fetch(j, i)
        dx = 9.9
        for r in range(40, a.shape[0] - 40, 6):
            pr = a[r, cols[0]:cols[1]][::-1]                         # from the lake westward, uphill
            if pr.min() > LAKE_M + 3 or pr.max() < LAKE_M + 20:
                continue
            k0 = np.argmax(pr > LAKE_M)
            pr = pr[k0:]
            pr = pr[:max(np.argmax(pr > TOP_M), 10)] if (pr > TOP_M).any() else pr
            length += len(pr) * dx
            bb, rr = benches(pr, dx)
            rows += [dict(z=round(b[0] - LAKE_M, 1), width_m=round(b[1])) for b in bb]
            risers += [x[1] for x in rr]
    w = np.array([r["width_m"] for r in rows])
    ri = np.array(risers)
    pc = lambda v: dict(p10=round(float(np.percentile(v, 10)), 1), median=round(float(np.median(v)), 1), p90=round(float(np.percentile(v, 90)), 1))
    rep = dict(source="USGS 3DEP 1/3 arc-second via the 3DEP ImageServer, 9.9 m UTM 10N; Lake Abert west shore, rows across the shore",
               profile_km=round(length / 1000, 1), benches=len(rows), benches_per_km=round(len(rows) / (length / 1000), 2),
               bench_width_m=pc(w), riser_m=pc(ri))
    hist, edges = np.histogram([r["z"] for r in rows], bins=np.arange(0, 90, 2))
    rep["bench_heights_above_lake"] = {f"{int(e)}-{int(e) + 2}": int(h) for e, h in zip(edges, hist) if h}
    (ROOT / "studies" / "southwest" / "strandlines.json").write_text(json.dumps(rep, indent=1))
    print(json.dumps(rep, indent=1))
    return rep


if __name__ == "__main__":
    main()
