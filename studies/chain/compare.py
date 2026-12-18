"""Before and after the wiring: areas of every plant community, surface material, coast type and land-capability class,
per land, and the rows that changed by more than 10%.

    python3 -m studies.chain.compare BEFORE_DIR AFTER_DIR [OUT.md]

Each directory holds veg/veg_64.npz, soil/soil_64.npz and coast/coast_64.npz (a missing file skips its table). Sea
cells count to the nearest land, so kelp and seagrass have a home. PROPOSAL figures, 64 m whole map.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[2]
L0 = ROOT / "out" / "planet" / "L0_64.npz"
LAND_LABEL = {"north": "North", "west": "West", "vincentia": "New Vincentia", "east": "East", "southwest": "South-west",
              "arc": "Kostati chain", "kostati": "Kostati (big island)", "south": "South", "outer_ring": "Outer ring",
              "middle_isles": "Middle island"}


def nearest_land(d):
    lid = d["land_id"]
    miss = lid == 255
    _, ind = ndi.distance_transform_edt(miss, return_indices=True)
    return lid[ind[0], ind[1]], [str(x) for x in d["lands"]]


def table(shares_kn, names, lid_n, lands, cell_km2):
    """{name: {land: km2}} plus an 'all' column. shares_kn: (K, n) 0..1 on the cells whose land ids are lid_n."""
    out = {}
    for k, nm in enumerate(names):
        s = shares_kn[k].astype(np.float64)
        row = {LAND_LABEL.get(ln, ln): float(s[lid_n == i].sum() * cell_km2) for i, ln in enumerate(lands)}
        row["all"] = float(s.sum() * cell_km2)
        out[nm] = row
    return out


def veg_table(path, lid, lands):
    v = np.load(path)
    flat = v["flat"]
    return table(v["mix"].astype(np.float32) / 250.0, [str(x) for x in v["names"]], lid.ravel()[flat], lands, float(v["dx"]) ** 2 / 1e6)


def soil_table(path, lid, lands, part="land"):
    s = np.load(path)
    worked = s["dominant"] != 255
    fore = (s["foreshore"] > 0) if "foreshore" in s.files else np.zeros(worked.shape, bool)
    d = np.load(L0)
    land = ~d["ocean"]
    m = (worked & land) if part == "land" else (worked & ~land)
    idx = np.flatnonzero(m)
    names = [str(x) for x in s["class_names"]]
    sh = s["shares"].reshape(len(names), -1)[:, idx].astype(np.float32) / 250.0
    if part != "land":
        sh = sh * (s["foreshore"].ravel()[idx].astype(np.float32) / 100.0)
    t = table(sh, names, lid.ravel()[idx], lands, float(s["dx"]) ** 2 / 1e6)
    cap = None
    if part == "land":
        cn = [str(x) for x in s["capability_names"]]
        c = s["capability"].ravel()[idx]
        cap = table(np.stack([(c == i).astype(np.float32) for i in range(len(cn))]), cn, lid.ravel()[idx], lands, float(s["dx"]) ** 2 / 1e6)
    return t, cap


def coast_table(path, lid, lands):
    c = np.load(path)
    idx = np.flatnonzero(c["shore"])
    names = [str(x) for x in c["class_names"]]
    sh = c["shares"].reshape(len(names), -1)[:, idx].astype(np.float32) / 250.0
    return table(sh, names, lid.ravel()[idx], lands, float(c["dx"]) ** 2 / 1e6)


def changes(before, after, min_km2=0.5, frac=0.10):
    """Rows (name, land, before, after, change) where the area moved by more than `frac` and `min_km2`."""
    rows = []
    for nm in sorted(set(before) | set(after)):
        b, a = before.get(nm, {}), after.get(nm, {})
        for ln in list(dict.fromkeys(list(b) + list(a))):
            x, y = b.get(ln, 0.0), a.get(ln, 0.0)
            if abs(y - x) > max(min_km2, frac * x):
                rows.append((nm, ln, x, y, (y - x) / x if x > 0 else np.inf))
    return rows


def md(rows, title):
    out = [f"### {title}", "", "| what | land | before km2 | after km2 | change |", "|---|---|---|---|---|"]
    for nm, ln, x, y, ch in rows:
        out.append(f"| {nm.replace('_', ' ')} | {ln} | {x:.1f} | {y:.1f} | {'new' if not np.isfinite(ch) else f'{ch:+.0%}'} |")
    return "\n".join(out) + "\n"


def main(argv):
    bdir, adir = Path(argv[0]), Path(argv[1])
    dst = Path(argv[2]) if len(argv) > 2 else adir / "before_after.md"
    d = np.load(L0)
    lid, lands = nearest_land(d)
    parts = []
    for title, fn, sub in (("Vegetation communities", veg_table, "veg/veg_64.npz"), ("Coast types (shore band)", coast_table, "coast/coast_64.npz")):
        if (bdir / sub).exists() and (adir / sub).exists():
            parts.append(md(changes(fn(bdir / sub, lid, lands), fn(adir / sub, lid, lands)), title))
    if (bdir / "soil/soil_64.npz").exists() and (adir / "soil/soil_64.npz").exists():
        sb, cb = soil_table(bdir / "soil/soil_64.npz", lid, lands)
        sa, ca = soil_table(adir / "soil/soil_64.npz", lid, lands)
        parts.append(md(changes(sb, sa), "Surface materials (land)"))
        parts.append(md(changes(cb, ca), "Land capability"))
        fa, _ = soil_table(adir / "soil/soil_64.npz", lid, lands, part="foreshore")
        rows = [(nm, ln, 0.0, v, np.inf) for nm, r in fa.items() for ln, v in r.items() if v > 0.5]
        parts.append(md(rows, "Foreshore (sea cells that dry at low spring tide), new"))
    dst.write_text("# Before and after the wiring (PROPOSAL, 64 m whole map)\n\n" + "\n".join(parts))
    print(dst.read_text())


if __name__ == "__main__":
    main(sys.argv[1:])
