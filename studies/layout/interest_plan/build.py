"""Tables and pin maps for the interest plan (PROPOSAL). Reads only; changes no config or simulation.

    python3 -m studies.layout.interest_plan.build [RUN]

RUN defaults to out/planet/L0_64.npz. Writes:
  - the tables between the marker lines in studies/layout/interest_plan.md
  - out/plan/*.jpg: the whole map with a numbered pin for every home, and one picture per main land
  - out/plan/density.csv: the 10 km interest-density grid
"""
from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yaml
from matplotlib.colors import LightSource, to_rgb
from scipy import ndimage as ndi

from studies.layout.interest_plan.items import ITEMS, STAGES

ROOT = Path(__file__).resolve().parents[3]
DOC = ROOT / "studies/layout/interest_plan.md"
OUT = ROOT / "out/plan"

LANDS = {  # name: (x0, x1, y0, y1) world km
    "north": (-95, -30, -88, -35), "west": (-96, -37, -47, -2), "east": (-16, 70, -55, 37),
    "southwest": (-97, -40, -7, 47), "south_and_rings": (-100, 92, 28, 133),
}


class Run:
    def __init__(self, path):
        d = np.load(path, allow_pickle=True)
        self.h, self.ocean, self.units = d["h"], d["ocean"], d["units"]
        self.rain, self.temp, self.lat, self.lid = d["rain"], d["temp"], d["lat"], d["land_id"]
        self.lake, self.water = d["riv_lake"], d["riv_water"]
        self.lands = [str(s) for s in d["lands"]]          # land_id value v names lands[v] (255 = no land)
        self.dx, self.x0, self.z0 = int(d["dx"]), int(d["x0"]), int(d["z0"])
        gy, gx = np.gradient(self.h, self.dx)
        self.slope = np.degrees(np.arctan(np.hypot(gx, gy)))
        self.land = (~self.ocean) & (self.h > 0)
        cfg = yaml.safe_load(open(ROOT / "config/planet.yaml"))
        self.unit_names = list(cfg["rock"]["units"])
        self.unit_rgb = np.array([to_rgb(cfg["rock"]["units"][u]["colour"]) for u in self.unit_names])

    def ij(self, x, y):
        return int((y * 1000 - self.z0) // self.dx), int((x * 1000 - self.x0) // self.dx)

    def fact(self, x, y, r_km=0.5):
        """What the run holds within r_km of a point: land, height, rock, rain, warmth, slope."""
        i, j = self.ij(x, y)
        k = max(1, int(r_km * 1000 / self.dx))
        s = np.s_[max(i - k, 0):i + k + 1, max(j - k, 0):j + k + 1]
        L = self.land[s]
        if not L.any():
            return dict(text=f"sea, {max(-self.h[i, j], 0):.0f} m deep", land="sea")
        uu = np.bincount(self.units[s][L], minlength=len(self.unit_names))
        rock = "/".join(self.unit_names[t].replace("_", " ") for t in np.argsort(-uu)[:2] if uu[t] > 0)
        v = int(np.bincount(self.lid[s][L]).argmax())
        land = self.lands[v] if v < len(self.lands) else "unlabelled"
        H, R, T, S = self.h[s][L].mean(), self.rain[s][L].mean(), self.temp[s][L].mean(), self.slope[s][L].mean()
        return dict(text=f"{H:.0f} m, {rock}, {R:.2f} m rain, {T:.1f} C, {S:.0f} deg", land=land)


def pins():
    """Every home with its pin number: one number per item, in order."""
    out, n = [], 0
    for it in ITEMS:
        if not it["homes"]:
            continue
        n += 1
        it["pin"] = n
        for x, y, label in it["homes"]:
            out.append((n, x, y, it, label))
    return out


def tables(run):
    by_sec = {}
    for it in ITEMS:
        by_sec.setdefault(it["ref"].split(".")[0], []).append(it)
    names = {"1": "Biomes", "2": "Landforms", "3": "Island kinds still open", "4": "Outer shapes still open",
             "5": "Seen from orbit", "6": "Places to settle", "7": "What makes it feel real"}
    md = []
    for sec, items in by_sec.items():
        md.append(f"\n### {sec}. {names[sec]}\n")
        md.append("| pin | ref | item | tick | stage | home: what the 64 m run holds there | why there | size here; real analogues | needs; done when |")
        md.append("|---|---|---|---|---|---|---|---|---|")
        for it in items:
            tick = f"[{it['was']}] to [{it['now']}]" if it["was"] != it["now"] else f"[{it['now']}]"
            homes = []
            for x, y, label in it["homes"]:
                f = run.fact(x, y)
                homes.append(f"**{label}** ({x:g}, {y:g}): {f['text']}")
            why = it["why"] or ""
            if it["check"]:
                why = (why + " " if why else "") + f"*Verified:* {it['check']}."
            if it["flag"]:
                why += f" **FLAG:** {it['flag']}."
            size = "; ".join(t for t in (it["size"], it["real"]) if t)
            needs = "; ".join(t for t in (it["needs"], it["test"]) if t)
            md.append(f"| {it.get('pin', '')} | {it['ref']} | {it['name']} | {tick} | {it['stage']} | {'<br>'.join(homes)} | "
                      f"{why} | {size} | {needs} |")
    return "\n".join(md)


def counts():
    c = dict(done=0, r8=0, t1=0, lay=0, sim=0, nohome=0, total=len(ITEMS))
    for it in ITEMS:
        st = it["stage"].split()
        if it["now"] == "x":
            c["done"] += 1
        elif st[0].startswith("R") or (st[0] == "SIM" and any(s.startswith("R") for s in st)):
            c["r8"] += 1
        elif st[0] == "T":
            c["t1"] += 1
        if "LAY" in st:
            c["lay"] += 1
        if "SIM" in st:
            c["sim"] += 1
        if "no honest" in it["flag"]:
            c["nohome"] += 1
    return c


# ---------------------------------------------------------------------------------------------------------------
# Interest density: 10 km cells
# ---------------------------------------------------------------------------------------------------------------
def ordinary(run, s, land):
    """Ordinary-country detail that the rock, climate and ice of a cell call for, by rule. PROPOSAL.

    Ice is inferred, not read: the run file keeps no ice extent. North counts as glaciated throughout (the brief),
    West north of 46.5 N (ice reached the sea at New Vanton), East only where the cell holds ground above 900 m."""
    L = run.land[s]
    uu = np.bincount(run.units[s][L], minlength=len(run.unit_names))
    rock = run.unit_names[int(uu.argmax())]
    H, R, T = float(run.h[s][L].mean()), float(run.rain[s][L].mean()), float(run.temp[s][L].mean())
    lat, S, top = float(run.lat[s][L].mean()), float(run.slope[s][L].mean()), float(run.h[s][L].max())
    coast = bool((~L).any())
    iced = land == "north" or (land == "west" and lat > 46.5) or (land == "east" and top > 900)
    out = []
    if rock in ("gneiss", "north_gneiss", "granite"):
        out.append("ice-scraped rock knobs, perched boulders and tarns" if iced else
                   ("tors and boulder fields on the ridges" if R < 1.2 else "a ravine with a boulder-choked stream"))
    elif rock in ("limestone", "chalk"):
        out.append("dolines and a dry valley ending in a spring" if R > 0.6 else "dry ravines, a cave mouth and bare pavement")
    elif rock == "sandstone":
        out.append("a sandstone edge with rock shelters and a waterfall step")
    elif rock in ("shale", "clay", "greywacke", "young_beds"):
        out.append("seeps, fens and alder carr along the valley floor" if R >= 0.8 else
                   "gullied slopes and a spring line where harder beds crop out")
    elif rock == "sea_floor":
        out.append("a raised wave-cut platform with old sea stacks inland")
    elif rock in ("basalt", "tuff", "ash"):
        out.append("a worn cinder cone or a lava-flow edge" if T > 13 else "a basalt crag with rough columns")
    if iced and H < 400:
        out.append("a moraine ridge with kettle ponds" if lat > 50 or land == "west" else "a hummocky till plain with a pond")
    if not iced and H < 250 and S < 6 and R > 0.5:
        out.append("river terraces with an old meander scar")
    if coast:
        if iced:
            out.append("a raised beach and storm ridge")
        else:
            out.append("a cove beach under a headland with a stack" if S > 8 else "a shingle bar with a lagoon behind")
    if S > 15:
        out.append("a small gorge with a fall")
    elif R > 1.5 and S < 6:
        out.append("a bog pool or a beaver pond")
    return rock, H, R, "; ".join(out[:3])


def density(run, pinlist, cell_km=10):
    rows = []
    homes = [(x, y) for _, x, y, _, _ in pinlist]
    xs = np.arange(-121, 109, cell_km)
    ys = np.arange(-96, 133, cell_km)
    for y in ys:
        for x in xs:
            i0, j0 = run.ij(x, y)
            i1, j1 = run.ij(x + cell_km, y + cell_km)
            s = np.s_[i0:i1, j0:j1]
            a = run.land[s].sum() * run.dx * run.dx / 1e6
            if a < 10:
                continue
            n = sum(1 for hx, hy in homes if x <= hx < x + cell_km and y <= hy < y + cell_km)
            v = np.bincount(run.lid[s][run.land[s]]).argmax()
            land = run.lands[v] if v < len(run.lands) else "unlabelled"
            rock, H, R, idea = ordinary(run, s, land)
            rows.append(dict(x=x, y=y, land=land, km2=round(a), homes=n, rock=rock, h=round(H), rain=round(R, 2), idea=idea))
    return rows


def density_md(rows):
    md = ["| land | cells with land | cells with no home planned | empty cells: corner (x, y), main rock, mean height, rain; proposed ordinary-country detail |",
          "|---|---|---|---|"]
    for land in ("north", "west", "east", "southwest", "south", "kostati", "arc", "outer_ring", "middle_isles", "vincentia", "unlabelled"):
        r = [q for q in rows if q["land"] == land]
        if not r:
            continue
        e = [q for q in r if q["homes"] == 0]
        txt = "<br>".join(f"({q['x']}, {q['y']}) {q['rock'].replace('_', ' ')}, {q['h']} m, {q['rain']:.2f} m: {q['idea']}" for q in e)
        md.append(f"| {land} | {len(r)} | {len(e)} | {txt or 'none'} |")
    return "\n".join(md)


# ---------------------------------------------------------------------------------------------------------------
# Pictures
# ---------------------------------------------------------------------------------------------------------------
def base(run, box, step):
    x0, x1, y0, y1 = box
    i0, j0 = run.ij(x0, y0)
    i1, j1 = run.ij(x1, y1)
    s = np.s_[i0:i1:step, j0:j1:step]
    h = run.h[s]
    sh = LightSource(315, 40).hillshade(np.maximum(h, 0), vert_exag=3, dx=run.dx * step, dy=run.dx * step)
    rgb = run.unit_rgb[run.units[s]] * (0.5 + 0.5 * sh[..., None])
    rgb = 0.75 * rgb + 0.25 * np.array([0.93, 0.92, 0.86])
    sea = ~run.land[s]
    depth = np.clip(-h / 300, 0, 1)[..., None]
    rgb[sea] = ((1 - depth) * np.array([0.72, 0.84, 0.92]) + depth * np.array([0.42, 0.58, 0.75]))[sea]
    rgb[run.lake[s]] = [0.30, 0.50, 0.85]
    return rgb


def draw(run, pinlist, box, title, path, step, dens=None, legend_cols=2, fs=6.5, ms=11, legend_in=6.5):
    x0, x1, y0, y1 = box
    inside = [p for p in pinlist if x0 <= p[1] <= x1 and y0 <= p[2] <= y1]
    mh = 10.0
    mw = mh * (x1 - x0) / (y1 - y0)
    W, Hf = mw + legend_in + 0.9, mh + 1.2
    fig = plt.figure(figsize=(W, Hf), dpi=110)
    ax = fig.add_axes([0.5 / W, 0.6 / Hf, mw / W, mh / Hf])
    ax.imshow(base(run, box, step), extent=[x0, x1, y1, y0], interpolation="lanczos")
    if dens:
        for q in dens:
            if q["homes"] == 0 and x0 <= q["x"] < x1 and y0 <= q["y"] < y1:
                ax.add_patch(plt.Rectangle((q["x"], q["y"]), 10, 10, fill=False, ec="#b03060", lw=1.0, ls="--"))
    used = {}
    km = (x1 - x0) / 75.0                                    # nudge pins that share a spot so every number shows
    for n, x, y, it, label in inside:
        key = (round(x / km), round(y / km))
        k = used.get(key, 0)
        used[key] = k + 1
        if k:
            a = k * 2.1
            x, y = x + km * 1.2 * np.cos(a) * (1 + k // 6), y + km * 1.2 * np.sin(a) * (1 + k // 6)
        flag = bool(it["flag"])
        col = "#2a6f2a" if it["now"] == "x" else ("#b5651d" if flag else "#1f3f8f")
        ax.plot(x, y, "o", ms=ms, mfc="white", mec=col, mew=1.4)
        ax.text(x, y, str(n), ha="center", va="center", fontsize=ms * 0.52, color=col, weight="bold")
    ax.set_xlim(x0, x1)
    ax.set_ylim(y1, y0)
    ax.set_xticks(np.arange(np.ceil(x0 / 10) * 10, x1, 10))
    ax.set_yticks(np.arange(np.ceil(y0 / 10) * 10, y1, 10))
    ax.tick_params(labelsize=7)
    ax.grid(alpha=0.25, lw=0.5, color="k")
    ax.set_title(title, fontsize=11, loc="left")
    ax.text(0, -0.045, "PROPOSAL. Pins: green = already on the 64 m run; blue = planned; orange = flagged for Nick. "
            "Dashed squares: 10 km cells with no home planned (see the density table). World km, x east, y south. "
            "Colours: rock units; lakes blue.", transform=ax.transAxes, fontsize=7)
    seen, lines = set(), []
    for n, _, _, it, _ in inside:
        if n in seen:
            continue
        seen.add(n)
        lines.append(f"{n:>3} {it['ref']:<6} {it['name'][:34]}")
    lg = fig.add_axes([(mw + 0.7) / W, 0.6 / Hf, legend_in / W, mh / Hf])
    lg.axis("off")
    per = int(np.ceil(len(lines) / legend_cols)) if lines else 1
    for c in range(legend_cols):
        lg.text(c / legend_cols, 1.0, "\n".join(lines[c * per:(c + 1) * per]), va="top", ha="left", family="monospace",
                fontsize=fs)
    fig.savefig(path, pil_kwargs=dict(quality=88))
    plt.close(fig)


def main(argv):
    run = Run(argv[0] if argv else ROOT / "out/planet/L0_64.npz")
    OUT.mkdir(parents=True, exist_ok=True)
    pl = pins()
    dens = density(run, pl)
    with open(OUT / "density.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(dens[0]))
        wr.writeheader()
        wr.writerows(dens)
    c = counts()
    doc = DOC.read_text()
    for key, text in (("items", tables(run)), ("density", density_md(dens)),
                      ("counts", f"Items in the checklist rows reviewed here: {c['total']}. Ticked (verified on today's run): "
                       f"{c['done']}. Built first in the 8 m regional pass: {c['r8']}. Built first at 1 m: {c['t1']}. "
                       f"Needing a layout change in a builder: {c['lay']}. Needing an addition to the 64 m simulation: {c['sim']}. "
                       f"With no honest home as written: {c['nohome']} (a substitute is named for most; see the flags)."),
                      ("stages", "\n".join(f"| {k} | {v} |" for k, v in STAGES.items()))):
        doc = re.sub(f"(<!-- >>> {key} -->\n).*?(<!-- <<< {key} -->)", lambda m: m.group(1) + text + "\n" + m.group(2), doc, flags=re.S)
    DOC.write_text(doc)
    draw(run, pl, (-121, 109, -96, 133), "Vandir II: homes for every checklist item (interest plan, PROPOSAL)",
         OUT / "plan_whole_map.jpg", 2, dens, legend_cols=3, fs=5.6, ms=8.5, legend_in=8.5)
    for name, box in LANDS.items():
        draw(run, pl, box, f"Interest plan: {name.replace('_', ' ')} (PROPOSAL)", OUT / f"plan_{name}.jpg", 1, dens)
    empty = sum(1 for q in dens if q["homes"] == 0)
    print(f"{len(pl)} homes, {len(dens)} land cells, {empty} with nothing planned; counts {c}")


if __name__ == "__main__":
    main(sys.argv[1:])
