"""Tool comparison: regional erosion and water routing (BRIEF.md, "Tools, environments and repository").

Three tools refine the same 16 x 16 km piece of West, cut from the whole-map run at 64 m and upsampled to 8 m:
the project's own kernel (sim/lem.c), Landlab and fastscapelib. Every candidate gets the same starting surface, the same
uplift, rock erodibility and runoff, the same stream-power law (m = 0.45, n = 1, E = K x A_eff^m x S with A_eff the
runoff-weighted drainage area in units of the 1.5 m/yr that K is quoted for), the same soil creep (0.02 m2/yr), the same
time and step, and the same fixed sea and fixed tile edge.

    python3 -m studies.tools.compare prepare [--dx 8]          # cut and upsample the tile -> out/tools/tile_<dx>.npz
    python3 -m studies.tools.compare run CANDIDATE [--dx 8]    # one candidate in its own process -> out/tools/res_<cand>_<dx>.npz
    python3 -m studies.tools.compare all [--dx 8]              # prepare if needed, then every candidate one after another
    python3 -m studies.tools.compare report [--dx 8]           # pictures, realism numbers and the table -> out/tools/

Candidates: lem_matched (our kernel with its extras switched off), lem_project (our kernel as the project runs it: slope
failure, sediment, lateral erosion, life-size river boost), landlab_fastscape (FastscapeEroder + LinearDiffuser on a
PriorityFloodFlowRouter), landlab_space (SpaceLargeScaleEroder: rivers that carry and drop sediment), fastscapelib
(SPLEroder + DiffusionADIEroder on a single-flow graph with MST sink resolving).
"""

from __future__ import annotations

import argparse
import json
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "out" / "tools"
RUN = Path(os.environ.get("VANDIR_L0", ROOT / "out" / "planet" / "L0_64.npz"))   # in a scratch clone, point VANDIR_L0 at the main checkout's run

TILE_KM = (-85.0, -69.0, -25.0, -9.0)      # x0, x1, y0, y1 in world km: West's range at 1,250 m down to its south-west coast
T_YR = float(os.environ.get("VANDIR_TOOLS_T", 30000.0))   # simulated time, years
DT_YR = float(os.environ.get("VANDIR_TOOLS_DT", 500.0))     # step, years
TAG = os.environ.get("VANDIR_TOOLS_TAG", "")               # names a run with another time or step, e.g. _long
M, N = 0.45, 1.0                           # stream-power exponents
P0 = 1.5                                   # m/yr of runoff that K is quoted for (sim/lem.py Params.p0)
KD = 0.02                                  # soil creep, m2/yr
SEA = 0.0
CANDIDATES = ["lem_matched", "lem_project", "landlab_fastscape", "landlab_space", "fastscapelib"]
LABEL = {"start": "Start: 64 m run, upsampled", "lem_matched": "Our kernel, extras off", "lem_project": "Our kernel, as the project runs it",
         "landlab_fastscape": "Landlab: Fastscape eroder", "landlab_space": "Landlab: SPACE (sediment)", "fastscapelib": "fastscapelib"}


# ---------------------------------------------------------------- the tile

def prepare(dx: int = 8) -> Path:
    """Cut the tile out of the 64 m run with the rock, uplift and runoff fields the run used, and upsample to dx."""
    from sim.tectonics import World

    d = np.load(RUN)
    D = int(d["dx"])
    gx0, gz0 = int(d["x0"]), int(d["z0"])
    c0, c1 = int(round((TILE_KM[0] * 1e3 - gx0) / D)), int(round((TILE_KM[1] * 1e3 - gx0) / D))
    r0, r1 = int(round((TILE_KM[2] * 1e3 - gz0) / D)), int(round((TILE_KM[3] * 1e3 - gz0) / D))
    pad = 4                                                     # context for the spline at the tile edge
    win = (slice(r0 - pad, r1 + pad), slice(c0 - pad, c1 + pad))
    # Uplift, erodibility and slope limit are not stored in the run file: rebuild them as sim/planet.py does, on a box
    # 12 km wider than the tile on every side (a box run sinks its outer 3 km).
    w = World(D, box=(TILE_KM[0] - 12, TILE_KM[1] + 12, TILE_KM[2] - 12, TILE_KM[3] + 12))
    wr, wc = (w.z0 - gz0) // D, (w.x0 - gx0) // D
    wwin = (slice(win[0].start - wr, win[0].stop - wr), slice(win[1].start - wc, win[1].stop - wc))
    h64, sed64, units = d["h"][win].astype(np.float64), d["sed"][win], d["units"][win]
    # erodibility() reads per-cell rock fields of the World's own raster, so evaluate it on the World's raster, then cut
    u_w = np.zeros((w.ny, w.nx), units.dtype)
    u_w[wwin] = units
    Kw, Scw = w.erodibility(u_w)
    K64, Sc64 = Kw[wwin], Scw[wwin]
    U64 = w.U[wwin]
    P64 = (d["runoff"][win] * w.runoff_share[wwin]).astype(np.float32)
    ocean64 = d["ocean"][win]
    f = D // dx
    up = lambda a, o: ndi.zoom(a, f, order=o, mode="nearest")[pad * f:-pad * f, pad * f:-pad * f]
    h = up(h64, 3)
    sea_nn = up(ocean64.astype(np.uint8), 0).astype(bool)
    lab, _ = ndi.label(h < SEA, np.ones((3, 3)))
    ids = np.unique(lab[sea_nn & (h < SEA)])
    ocean = np.isin(lab, ids[ids > 0])
    fixed = ocean.copy()
    fixed[0], fixed[-1], fixed[:, 0], fixed[:, -1] = True, True, True, True
    U = np.where(fixed, 0.0, up(U64, 1)).astype(np.float32)
    out = dict(h=h, sed=np.clip(up(sed64.astype(np.float32), 1), 0, None).astype(np.float32), U=U,
               K=up(K64, 1).astype(np.float32), Sc=up(Sc64, 1).astype(np.float32), P=np.clip(up(P64, 1), 0, None).astype(np.float32),
               ocean=ocean, fixed=fixed, dx=dx, x0=TILE_KM[0] * 1e3, z0=TILE_KM[2] * 1e3, h64=d["h"][r0:r1, c0:c1],
               ocean64=ocean64[pad:-pad, pad:-pad])
    OUT.mkdir(parents=True, exist_ok=True)
    p = OUT / f"tile_{dx}.npz"
    np.savez(p, **out)
    land = ~ocean
    print(f"tile {h.shape} at {dx} m: land {land.mean():.0%}, highest {h.max():.0f} m, "
          f"U {U[land].min() * 1e3:.3f}-{U[land].max() * 1e3:.3f} mm/yr, K {out['K'][land].min():.2e}-{out['K'][land].max():.2e}, "
          f"runoff {out['P'][land].min():.2f}-{out['P'][land].max():.2f} m/yr -> {p}")
    return p


def load_tile(dx):
    p = OUT / f"tile_{dx}.npz"
    if not p.exists():
        prepare(dx)
    return dict(np.load(p))


# ---------------------------------------------------------------- the candidates

def run_lem(t, project: bool):
    from sim.lem import Params, step
    from sim.tectonics import load_config

    h = t["h"].astype(np.float64).copy()
    sed = t["sed"].copy() if project else np.zeros(h.shape, np.float32)
    wave, expo = np.zeros(h.shape, np.float32), np.zeros(h.shape, np.float32)
    if project:
        rb = load_config()["run"]["river_boost"]
        par = Params(m=M, p0=P0, kd=KD, kw=0.0, keep=0.06, boost_from=rb["from_m3s"], boost_power=rb["power"], boost_max=rb["max"],
                     boost_cut=rb["cut_share"], boost_load=0.0)
        Sc = t["Sc"]
    else:   # stream power and creep only: no deposition on gentle reaches, no bank erosion, no slope limit, nothing kept at the sea
        par = Params(m=M, p0=P0, kd=KD, kw=0.0, keep=0.0, g=0.0, k_lat=0.0, k_coast=0.0, sed_ratio=1.0, boost_power=0.0)
        Sc = np.full(h.shape, 50.0, np.float32)
    nsteps = int(T_YR / DT_YR)
    q = None
    for _ in range(nsteps):
        q, surf, ocean, recv = step(h, sed, wave, t["U"], t["K"], t["P"], Sc, expo, float(t["dx"]), 1, DT_YR, SEA, par)
        h[t["fixed"]] = t["h"][t["fixed"]]          # the sea floor and the tile edge stay as they were, as in the libraries
    return h, q / P0, dict(sed=sed, surf=surf)


def run_landlab(t, space: bool):
    from landlab import RasterModelGrid
    from landlab.components import FastscapeEroder, LinearDiffuser, PriorityFloodFlowRouter, SpaceLargeScaleEroder

    ny, nx = t["h"].shape
    g = RasterModelGrid((ny, nx), xy_spacing=float(t["dx"]))
    # Landlab's rows run north to south as y increases; keep the raster as it is and flip on the way out.
    fl = lambda a: np.flipud(a).ravel()
    z = g.add_field("topographic__elevation", fl(t["h"]).astype(np.float64), at="node")
    g.status_at_node[fl(t["fixed"])] = g.BC_NODE_IS_FIXED_VALUE
    U = fl(t["U"]).astype(np.float64)
    K = fl(t["K"]).astype(np.float64)
    fr = PriorityFloodFlowRouter(g, flow_metric="D8", runoff_rate=fl(t["P"] / P0).astype(np.float64), depression_handler="fill",
                                 update_flow_depressions=True)
    dif = LinearDiffuser(g, linear_diffusivity=KD)
    if space:
        soil = g.add_field("soil__depth", fl(t["sed"]).astype(np.float64), at="node")
        g.add_field("bedrock__elevation", z - soil, at="node")
        er = SpaceLargeScaleEroder(g, K_sed=K, K_br=K, F_f=0.0, phi=0.0, H_star=1.0, v_s=1.0, m_sp=M, n_sp=N,
                                   discharge_field="surface_water__discharge")
    else:
        er = FastscapeEroder(g, K_sp=K, m_sp=M, n_sp=N, discharge_field="surface_water__discharge")
    core = g.core_nodes
    for _ in range(int(T_YR / DT_YR)):
        z[core] += U[core] * DT_YR
        if space:
            g.at_node["bedrock__elevation"][core] += U[core] * DT_YR
        fr.run_one_step()
        er.run_one_step(DT_YR)
        before = z.copy()
        dif.run_one_step(DT_YR)
        if space:                                   # creep moves soil: what a cell gains is soil, what it loses comes off its soil first
            dz = z - before
            s = g.at_node["soil__depth"]
            s += np.where(dz > 0, dz, np.maximum(dz, -s))
            g.at_node["bedrock__elevation"][:] = z - s
    h = np.flipud(z.reshape(ny, nx)).copy()
    q = np.flipud(g.at_node["surface_water__discharge"].reshape(ny, nx)).copy()
    extra = {"sed": np.flipud(g.at_node["soil__depth"].reshape(ny, nx)).astype(np.float32)} if space else {}
    return h, q, extra


def run_fastscapelib(t):
    import fastscapelib as fs

    ny, nx = t["h"].shape
    dx = float(t["dx"])
    fixed = t["fixed"]
    status = {(int(r), int(c)): fs.NodeStatus.FIXED_VALUE for r, c in np.argwhere(fixed)}
    grid = fs.RasterGrid([ny, nx], [dx, dx], fs.NodeStatus.FIXED_VALUE, status)
    graph = fs.FlowGraph(grid, [fs.SingleFlowRouter(), fs.MSTSinkResolver()])
    spl = fs.SPLEroder(graph, t["K"].astype(np.float64), M, N, 1e-5)
    dif = fs.DiffusionADIEroder(grid, KD)
    h = t["h"].astype(np.float64).copy()
    U = t["U"].astype(np.float64)
    src = (t["P"] / P0).astype(np.float64)
    area = None
    for _ in range(int(T_YR / DT_YR)):
        h += U * DT_YR
        hf = graph.update_routes(h)
        area = graph.accumulate(src)
        h -= spl.erode(hf, area, DT_YR)
        h -= dif.erode(h, DT_YR)
        h[fixed] = t["h"][fixed]
    return h, area, {}


def run(cand: str, dx: int = 8):
    t = load_tile(dx)
    rss0 = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    t0 = time.time()
    if cand.startswith("lem"):
        h, q, extra = run_lem(t, cand == "lem_project")
    elif cand.startswith("landlab"):
        h, q, extra = run_landlab(t, cand == "landlab_space")
    elif cand == "fastscapelib":
        h, q, extra = run_fastscapelib(t)
    else:
        raise SystemExit(f"unknown candidate {cand}")
    wall = time.time() - t0
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    cells = h.size
    steps = int(T_YR / DT_YR)
    info = dict(cand=cand, dx=dx, years=T_YR, dt=DT_YR, wall_s=wall, steps=steps, cells=cells, cell_steps_per_s=cells * steps / wall,
                peak_rss_mb=rss, rss_after_load_mb=rss0, threads=os.environ.get("OMP_NUM_THREADS", "default"))
    np.savez_compressed(OUT / f"res_{cand}_{dx}{TAG}.npz", h=h.astype(np.float32), q=np.asarray(q, np.float32), **extra)
    (OUT / f"res_{cand}_{dx}{TAG}.json").write_text(json.dumps(info, indent=1))
    print(json.dumps(info))
    return info


def run_all(dx: int, cands=None):
    load_tile(dx)
    for c in cands or CANDIDATES:
        subprocess.run([sys.executable, "-m", "studies.tools.compare", "run", c, "--dx", str(dx)], check=True, cwd=ROOT)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=["prepare", "run", "all", "report"])
    ap.add_argument("cand", nargs="*")
    ap.add_argument("--dx", type=int, default=8)
    a = ap.parse_args()
    if a.what == "prepare":
        prepare(a.dx)
    elif a.what == "run":
        for c in a.cand:
            run(c, a.dx)
    elif a.what == "all":
        run_all(a.dx, a.cand or None)
    else:
        from studies.tools.report import report
        report(a.dx)
