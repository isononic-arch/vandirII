"""Charts for West's water (iteration 2): valley cross-sections by rock, long profiles, estuary width. PROPOSAL.

    python3 -m studies.water.plots sections L1.npz WATER.npz x0,x1,y0,y1 OUT.jpg
    python3 -m studies.water.plots funnel L1.npz WATER.npz x,y(mouth km) OUT.jpg [km up the river to seed the axis]
    python3 -m studies.water.plots profiles L1.npz WATER.npz x0,x1,y0,y1 OUT.jpg

Ours and the real places are measured by the same code (studies/water/measure.py) at 8 m.
"""
from __future__ import annotations

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yaml

from sim.tectonics import ROOT, load_config
from studies.water import measure as M
from studies.water.check import crop
from studies.water.pictures import stamp
from studies.water.yardsticks import ESTUARIES, RIVERS, REAL

COL = dict(weak="#b5651d", mid="#5a8f3c", hard="#3b5ba5")


def _ours_sections(h, sea, units, cfgw, names):
    q, surf, ocean, recv = M.route(h, sea, 8.0)
    ts = M.trunks(q, surf, ocean, recv, 8.0, n=6, min_area_km2=3.0, sep_m=1500.0)
    weak = [names.index(u) for u in cfgw["floors"]["weak"] if u in names]
    hard = [names.index(u) for u in cfgw["floors"]["hard"] if u in names]
    out = []
    for t in ts:
        for s in M.sections(h, t, 8.0, a_min_km2=2.0, rock=units, keep=True):
            s["kind"] = "weak" if s["rock"] in weak else "hard" if s["rock"] in hard else "mid"
            out.append(s)
    return out


def _real_sections(name):
    d = np.load(REAL / f"{name}.npz")
    h = d["h"].astype(np.float64)
    sea = d["sea"] | (h <= 0)
    q, surf, ocean, recv = M.route(h, sea, 8.0)
    t = M.trunks(q, surf, ocean, recv, 8.0, n=1, min_area_km2=5.0)[0]
    return M.sections(h, t, 8.0, a_min_km2=5.0, keep=True)


def _draw(ax, secs, col, n=12, lw=0.8):
    secs = [s for s in secs if np.isfinite(s["floor"])]
    if not secs:
        return
    pick = np.linspace(0, len(secs) - 1, min(n, len(secs))).astype(int)
    for k in pick:
        ax.plot(secs[k]["s"], secs[k]["dz"], color=col, lw=lw, alpha=0.6)
    med = np.nanmedian(np.stack([s["dz"] for s in secs]), 0)
    ax.plot(secs[0]["s"], med, color="k", lw=2)


def cmd_sections(l1, wfile, box, out):
    box = tuple(float(v) for v in box.split(","))
    T, Wt = np.load(l1), np.load(wfile)
    names = list(load_config()["rock"]["units"])
    cfgw = yaml.safe_load(open(ROOT / "config" / "water8.yaml"))
    units, sea = crop(T["units"], T, box), crop(T["ocean"], T, box)
    before = _ours_sections(crop(T["h"], T, box).astype(np.float64), sea, units, cfgw, names)
    after = _ours_sections(crop(Wt["h"], T, box).astype(np.float64), sea, units, cfgw, names)
    reals = [("arun", "weak: Arun, Weald Clay"), ("siuslaw", "mid: Siuslaw, Tyee sandstone"), ("cowichan", "mid: Cowichan"),
             ("campbell", "hard: Campbell, basalt")]
    fig, ax = plt.subplots(3, 4, figsize=(20, 12), dpi=80, sharex=True, sharey=True)
    for j, k in enumerate(("weak", "mid", "hard")):
        _draw(ax[0, j], [s for s in before if s["kind"] == k], COL[k])
        ax[0, j].set_title(f"ours before the water stage: {k} rock (n {sum(s['kind'] == k for s in before)})", fontsize=9)
        _draw(ax[1, j], [s for s in after if s["kind"] == k], COL[k])
        ax[1, j].set_title(f"ours after: {k} rock (n {sum(s['kind'] == k for s in after)})", fontsize=9)
    ax[0, 3].axis("off")
    ax[1, 3].axis("off")
    for j, (n, lab) in enumerate(reals):
        _draw(ax[2, j], _real_sections(n), COL[lab.split(":")[0]])
        ax[2, j].set_title(f"real {lab}", fontsize=9)
    for a in ax.ravel():
        a.set_xlim(-1000, 1000)
        a.set_ylim(-2, 150)
        a.grid(alpha=0.3)
    for a in ax[:, 0]:
        a.set_ylabel("m above the river")
    for a in ax[-1]:
        a.set_xlabel("m across the valley")
    fig.suptitle("Valley cross-sections square to the river every 250 m (thin) and their median (black), at 8 m", fontsize=12)
    stamp(fig)
    fig.tight_layout()
    fig.savefig(out, pil_kwargs=dict(quality=80))


def cmd_funnel(l1, wfile, mouth, out, up_km="6"):
    """Width below high water against distance from the mouth: ours (the dry-side estuary) and the real funnels."""
    T, Wt = np.load(l1), np.load(wfile)
    from sim.water8 import main_stem
    mx, my = (float(v) for v in mouth.split(","))
    dx = float(Wt["dx"])
    ny, nx = Wt["h"].shape
    r0, c0 = int((my * 1000 - Wt["z0"]) // dx), int((mx * 1000 - Wt["x0"]) // dx)
    k = 75
    win = np.s_[max(r0 - k, 0):r0 + k, max(c0 - k, 0):c0 + k]
    sea = Wt["kind"] == 3
    cand = np.where(~sea[win], Wt["Q"][win], 0)
    rr, cc = np.unravel_index(int(np.argmax(cand)), cand.shape)
    st = (rr + win[0].start) * nx + (cc + win[1].start)
    path = main_stem(Wt["Q"], T["recv"], st, nx, q_min=0.2 * float(Wt["Q"].ravel()[st]))
    pr, pc = np.divmod(path, nx)
    sd = np.r_[0, np.cumsum(np.hypot(np.diff(pr), np.diff(pc)) * dx)]
    j = int(np.searchsorted(sd, float(up_km) * 1000))
    j = min(j, len(path) - 1)
    hw = float(np.median(Wt["hw"][pr[:j + 1], pc[:j + 1]]))
    ours = M.funnel_path(Wt["h"].astype(np.float64), dx, hw, (int(pr[j]), int(pc[j])))
    before = M.funnel_path(T["h"].astype(np.float64), dx, hw, (int(pr[j]), int(pc[j])))
    fig, ax = plt.subplots(figsize=(10, 6), dpi=90)
    for n, i in ESTUARIES.items():
        hr = np.load(REAL / f"{n}.npz")["h"].astype(np.float64)
        r = M.funnel_path(hr, 8.0, i["hw"], i["seed"])
        ax.plot(np.array(r["x"]) / 1000, r["W"], lw=1.0, alpha=0.8, label=f"real {n} (spring tide {i['tide']} m, river about {i['q']:g} m3/s)")
    ax.plot(np.array(before["x"]) / 1000, before["W"], color="0.5", lw=1.5, ls="--", label="ours before the water stage")
    ax.plot(np.array(ours["x"]) / 1000, ours["W"], color="k", lw=2.2, label=f"ours, dry-side river (spring tide {2 * hw:.1f} m)")
    ax.set_yscale("log")
    ax.set_ylim(5, 8000)
    ax.set_xlim(0, 20)
    ax.set_xlabel("km from the mouth along the estuary's axis")
    ax.set_ylabel("width of ground below high water (m)")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=8)
    ax.set_title("Estuary width against distance from the mouth, measured the same way at 8 m")
    stamp(fig)
    fig.tight_layout()
    fig.savefig(out, pil_kwargs=dict(quality=85))
    return dict(ours={k: v for k, v in ours.items() if k not in ("x", "W", "path")},
                before={k: v for k, v in before.items() if k not in ("x", "W", "path")})


def cmd_profiles(l1, wfile, box, out):
    """Long profiles of the box's largest rivers, before and after, with concavity; real profiles beside them."""
    box = tuple(float(v) for v in box.split(","))
    T, Wt = np.load(l1), np.load(wfile)
    sea = crop(T["ocean"], T, box)
    fig, ax = plt.subplots(1, 2, figsize=(16, 6), dpi=85)
    for tag, h, ls in (("before", crop(T["h"], T, box), "--"), ("after", crop(Wt["h"], T, box), "-")):
        q, surf, ocean, recv = M.route(h.astype(np.float64), sea, 8.0)
        for i, t in enumerate(M.trunks(q, surf, ocean, recv, 8.0, n=4, min_area_km2=3.0, sep_m=1500.0)):
            st = M.profile_stats(t)
            ax[0].plot(t["d"] / 1000, t["z"], ls=ls, lw=1.3, color=f"C{i}",
                       label=f"{tag}: river {i + 1}, theta {st.get('theta')}, ksn {st.get('ksn_median')}")
    ax[0].set_title("Ours: long profiles of the four largest rivers (dashed before, solid after)")
    for n in ("cowichan", "siuslaw", "nanaimo", "ystwyth", "arun"):
        d = np.load(REAL / f"{n}.npz")
        h = d["h"].astype(np.float64)
        q, surf, ocean, recv = M.route(h, d["sea"] | (h <= 0), 8.0)
        t = M.trunks(q, surf, ocean, recv, 8.0, n=1, min_area_km2=5.0)[0]
        st = M.profile_stats(t)
        ax[1].plot(t["d"] / 1000, t["z"] - t["z"][0], lw=1.3, label=f"{n}: theta {st.get('theta')}, ksn {st.get('ksn_median')}")
    ax[1].set_title("Real rivers inside their 8 m windows (height above the window's lowest point)")
    for a in ax:
        a.set_xlabel("km upstream")
        a.set_ylabel("m")
        a.grid(alpha=0.3)
        a.legend(fontsize=7)
    stamp(fig)
    fig.tight_layout()
    fig.savefig(out, pil_kwargs=dict(quality=85))


def cmd_estuary(l1, wfile, box, out):
    """Width below high water and channel cross-section under mean sea level along the reach: ours against the real
    hill-country and East Anglian estuaries (box: r0,r1,c0,c1 cells of the water file round our estuary)."""
    Wt = np.load(wfile)
    b = tuple(int(v) for v in box.split(","))
    hw = float(np.median(Wt["hw"][b[0]:b[1], b[2]:b[3]]))
    ours = M.funnel_path(Wt["h"].astype(np.float64), 8.0, hw, b, every_m=50.0)
    fig, ax = plt.subplots(1, 2, figsize=(16, 6), dpi=85)
    for n, i in ESTUARIES.items():
        hr = np.load(REAL / f"{n}.npz")["h"].astype(np.float64)
        r = M.funnel_path(hr, 8.0, i["hw"], i["seed"])
        ax[0].plot(np.array(r["x"]) / 1000, ndi_s(r["W"]), lw=1.0, alpha=0.8, label=f"{n} (tide {i['tide']} m, river {i['q']:g} m3/s)")
    ax[0].plot(np.array(ours["x"]) / 1000, ndi_s(ours["W"]), color="k", lw=2.4, label=f"ours, dry-side river (tide {2 * hw:.1f} m, 2.6 m3/s)")
    ax[0].set_yscale("log")
    ax[0].set_ylim(5, 8000)
    ax[0].set_xlim(0, 16)
    ax[0].set_xlabel("km from the mouth along the axis")
    ax[0].set_ylabel("width of ground below spring high water (m), smoothed over 300 m")
    ax[0].legend(fontsize=7)
    ax[0].grid(alpha=0.3, which="both")
    xo, Wo, Ao = np.array(ours["x"]), np.array(ours["W"]), np.array(ours["A"])
    inside = np.flatnonzero(Wo < 1500)                               # the estuary proper, not the coastal bay outside it
    i0 = int(inside[0]) if len(inside) else 0
    ax[1].plot(xo[i0:] / 1000, np.maximum(ndi_s(Ao[i0:], 3), 0.5), color="k", lw=2.2, label="ours: low-water channel under mean sea level")
    ax[1].set_yscale("log")
    ax[1].set_xlabel("km from the mouth along the axis")
    ax[1].set_ylabel("cross-section under mean sea level (m2)")
    ax[1].set_title("Channel cross-section along the reach (sized by the tidal prism landward, Jarrett 1976)", fontsize=9)
    ax[1].grid(alpha=0.3)
    ax[1].legend(fontsize=8)
    fig.suptitle("The dry-side estuary against real estuaries, measured the same way at 8 m", fontsize=11)
    stamp(fig)
    fig.tight_layout()
    fig.savefig(out, pil_kwargs=dict(quality=85))
    return dict(ours_width_m=[round(v) for v in ours["W"][::6]], ours_area_m2=[round(v) for v in ours["A"][::6]],
                ours_x_km=[round(v / 1000, 2) for v in ours["x"][::6]])


def ndi_s(v, n=6):
    from scipy.ndimage import uniform_filter1d
    v = np.asarray(v, float)
    return uniform_filter1d(v, n, mode="nearest") if len(v) > n else v


if __name__ == "__main__":
    a = sys.argv[1:]
    r = {"sections": cmd_sections, "funnel": cmd_funnel, "profiles": cmd_profiles, "estuary": cmd_estuary}[a[0]](*a[1:])
    if r:
        print(r)
