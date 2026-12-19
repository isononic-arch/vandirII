"""Pictures of the tide, wave and coast maps (PROPOSAL).

    python3 -m studies.coast.maps [OUT_DIR]      # needs out/coast/tides_64.npz, coast_64.npz, features.json

Whole map: tide range with co-tidal lines, peak tidal current, wave power with drift arrows, coast types.
Close-ups (four panels each): West with New Vanton's harbour and the fault strait; North's fjord coast; East's south
delta coast; South and the Kostati chain.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from matplotlib.colors import LinearSegmentedColormap, LogNorm, Normalize, to_rgb
from scipy import ndimage as ndi

from sim import coast as C
from sim import maps

OUT = C.OUT
VIEWS = {
    "west": ((-100, -62, -55, -12), "West: New Vanton's harbour and the fault strait"),
    "north": ((-106, -52, -96, -50), "North: the fjord and skerry coast"),
    "east_south": ((-18, 40, -2, 34), "East: the south delta coast and the gulf"),
    "south_kostati": ((-100, 25, 40, 110), "South and the Kostati chain"),
}
LANDMARKS = {"New Vanton": (-79.5, -28.8), "fault strait": (-72.0, -48.0)}
CM_RANGE = LinearSegmentedColormap.from_list("r", ["#1b2a6b", "#2f6db3", "#55b0c9", "#9fdcb0", "#f2e38a", "#f0a04b", "#c8402a", "#6e1423"])
CM_CUR = LinearSegmentedColormap.from_list("c", ["#0f1f3d", "#1f4e79", "#2a9d8f", "#e9c46a", "#f4a261", "#e76f51", "#9b2226"])
CM_POW = LinearSegmentedColormap.from_list("p", ["#2b5d34", "#7fb069", "#e6d36a", "#e98a3a", "#b6312a", "#5c0f1a"])


def load():
    d = np.load(C.L0, allow_pickle=True)
    L = dict(h=d["h"], ocean=d["ocean"].astype(bool), dx=float(d["dx"]), x0=float(d["x0"]), z0=float(d["z0"]), lat=d["lat"])
    T = np.load(OUT / "tides_64.npz")
    K = np.load(OUT / "coast_64.npz", allow_pickle=True)
    Fp = OUT / "features.json"
    F = json.load(open(Fp)) if Fp.exists() else {}
    return L, T, K, F


def window(L, box):
    if box is None:
        return slice(None), slice(None), (L["x0"] / 1000, (L["x0"] + L["h"].shape[1] * L["dx"]) / 1000,
                                           (L["z0"] + L["h"].shape[0] * L["dx"]) / 1000, L["z0"] / 1000)
    a, b, c, e = box
    r0, r1 = int((c * 1000 - L["z0"]) / L["dx"]), int((e * 1000 - L["z0"]) / L["dx"])
    c0, c1 = int((a * 1000 - L["x0"]) / L["dx"]), int((b * 1000 - L["x0"]) / L["dx"])
    return slice(r0, r1), slice(c0, c1), (a, b, e, c)


def land_base(h, ocean, dx):
    s = maps.shade(np.where(ocean, 0, h), dx, maps._exag(dx))
    g = np.clip(0.55 + 0.4 * s, 0, 1)
    return np.stack([g * 0.93, g * 0.92, g * 0.86], -1)


def sea_field(L, sl, v, cmap, norm, step, land_too=0, near_km=None):
    h, ocean = L["h"][sl][::step, ::step], L["ocean"][sl][::step, ::step]
    vv = v[sl][::step, ::step].astype(np.float32)
    rgb = cmap(norm(np.nan_to_num(vv)))[..., :3]
    base = land_base(h, ocean, L["dx"] * step)
    if land_too:
        near = ndi.binary_dilation(ocean, iterations=land_too) & ~ocean
        m = ocean | near
    else:
        m = ocean
    if near_km is not None:
        far = ndi.distance_transform_edt(ocean) * L["dx"] * step > near_km * 1000
        rgb = np.where(far[..., None], np.array([0.80, 0.86, 0.92]), rgb)
    img = np.where(m[..., None], rgb, base)
    return maps._coast(img, ocean)


def shore_rgb(K, sl, step, dilate=0, L=None):
    names = [str(s) for s in K["class_names"]]
    col = np.array([to_rgb(C.COLOURS[n]) for n in names], np.float32)
    sh = K["shares"][:, sl[0], sl[1]][:, ::step, ::step].astype(np.float32) / 250.0
    rgb = np.tensordot(sh, col, axes=(0, 0))
    m = sh.sum(0) > 0.5
    if dilate:
        idx = ndi.distance_transform_edt(~m, return_distances=False, return_indices=True)
        far = ndi.distance_transform_edt(~m) > dilate
        rgb = rgb[idx[0], idx[1]]
        m = ~far
    return rgb, m


def figure(panels, path, title, note, extent, scale_km=None, ncols=1):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    n = len(panels)
    nr = (n + ncols - 1) // ncols
    a, b, e, c = extent
    aspect = (e - c) / (b - a)
    pw = 13.0 / ncols
    fig, axes = plt.subplots(nr, ncols, figsize=(13.0 + 0.4, nr * pw * aspect + 1.2 + 0.55 * nr), dpi=150, facecolor="#f6f2e8", squeeze=False)
    fig.subplots_adjust(left=0.05, right=0.98, top=1 - 1.0 / (nr * pw * aspect + 1.2 + 0.55 * nr), bottom=0.085, hspace=0.42, wspace=0.12)
    for ax, p in zip(axes.ravel(), panels):
        ax.imshow(p["img"], extent=extent, interpolation="lanczos")
        ax.set_title(p.get("title", ""), fontsize=10, loc="left")
        ax.tick_params(labelsize=7)
        ax.set_xlabel("x, km east", fontsize=7)
        ax.set_ylabel("y, km south", fontsize=7)
        if p.get("cbar"):
            cmap, norm, lab = p["cbar"]
            from matplotlib.cm import ScalarMappable
            cb = fig.colorbar(ScalarMappable(norm, cmap), ax=ax, fraction=0.035, pad=0.01)
            cb.set_label(lab, fontsize=8)
            cb.ax.tick_params(labelsize=7)
        if p.get("over"):
            p["over"](ax)
        if p.get("legend"):
            from matplotlib.patches import Patch
            if p.get("legend_out"):
                ax.legend(handles=[Patch(color=c_, label=l_) for l_, c_ in p["legend"]], fontsize=6.5, loc="upper left",
                          bbox_to_anchor=(0.0, -0.06), framealpha=0.9, ncol=4)
            else:
                ax.legend(handles=[Patch(color=c_, label=l_) for l_, c_ in p["legend"]], fontsize=6.5, loc=p.get("legend_loc", "lower left"),
                          framealpha=0.85, ncol=p.get("legend_cols", 1))
        ax.set_xlim(a, b)
        ax.set_ylim(e, c)
    for ax in axes.ravel()[n:]:
        ax.set_visible(False)
    fig.suptitle(title, x=0.05, ha="left", fontsize=14, weight="bold")
    fig.text(0.05, 1 - 0.62 / (nr * pw * aspect + 1.2 + 0.55 * nr), note, fontsize=8.5, color="#333", va="top")
    fig.savefig(path, facecolor=fig.get_facecolor())
    plt.close(fig)


def cotidal(L, T, sl, step, extent):
    """Co-tidal lines (high water at the same time, every hour of the 12.4 h M2 cycle) and co-range lines."""
    ph = T["phase_M2"][sl][::step, ::step].astype(np.float32)
    rg = T["range_spring"][sl][::step, ::step]
    oc = L["ocean"][sl][::step, ::step]
    a, b, e, c = extent
    ny, nx = ph.shape
    X = np.linspace(a, b, nx)
    Y = np.linspace(c, e, ny)

    def over(ax):
        z = np.exp(1j * np.radians(ph))
        zs = ndi.gaussian_filter(z.real, 2) + 1j * ndi.gaussian_filter(z.imag, 2)
        p2 = np.degrees(np.angle(zs)) % 360
        for lev in np.arange(0, 360, 360 / 12.42 * 1):
            m = np.where(oc, np.sin(np.radians(p2 - lev)), np.nan)
            near = np.cos(np.radians(p2 - lev)) > 0
            ax.contour(X, Y, np.where(near, m, np.nan), levels=[0], colors="white", linewidths=0.5, alpha=0.8)
        cs = ax.contour(X, Y, np.where(oc, ndi.gaussian_filter(rg, 1.5), np.nan), levels=[1, 2, 3, 4, 5], colors="black", linewidths=0.6, alpha=0.7)
        ax.clabel(cs, fontsize=6, fmt="%d m")
    return over


def arrows(L, K, sl, step_km, extent, scale=4e5, colour="black"):
    dx = L["dx"]
    k = max(1, int(step_km * 1000 / dx))
    sh = K["shore"][sl]
    de, ds = K["wave_drift_e"][sl], K["wave_drift_s"][sl]
    rr, cc = np.nonzero(sh & ~L["ocean"][sl])
    keep = np.unique((rr // k) * 100000 + cc // k, return_index=True)[1]
    rr, cc = rr[keep], cc[keep]
    a, b, e, c = extent
    x = a + (cc + 0.5) * dx / 1000
    y = c + (rr + 0.5) * dx / 1000
    u, v = de[rr, cc], ds[rr, cc]
    mag = np.hypot(u, v)
    ok = mag > 2e4

    def over(ax):
        ax.quiver(x[ok], y[ok], u[ok] / mag[ok] * np.sqrt(mag[ok] / scale), -v[ok] / mag[ok] * np.sqrt(mag[ok] / scale),
                  color=colour, scale=1 / (step_km * 0.9), scale_units="xy", angles="uv", width=0.0018, headwidth=4, alpha=0.85)
    return over


def mark(F, kinds, extent, size=7):
    a, b, e, c = extent
    sym = {"races": ("v", "#ff3b3b"), "spits": ("^", "#ffd400"), "islands": ("o", "#ff7f0e"), "mouths": ("s", "#ffffff"),
           "dunes": ("D", "#f6e27a"), "flats": ("P", "#a0522d"), "barriers": ("*", "#ffe680"), "surf": ("X", "#00e5ff"),
           "mangrove": ("h", "#2f5f35"), "marsh": ("h", "#7fa06a"), "stacks": ("d", "#ffffff"), "skerries": ("p", "#c9a3b9")}

    def over(ax):
        for k in kinds:
            for d in F.get(k, []):
                if a <= d["x"] <= b and c <= d["y"] <= e:
                    m, col = sym.get(k, ("o", "white"))
                    ax.plot(d["x"], d["y"], m, ms=size, mfc=col, mec="black", mew=0.6)
                    lab = d.get("kind", k)
                    if k == "races":
                        lab = f"{d['speed_ms']} m/s"
                    elif k == "mouths":
                        lab = d["kind"]
                    elif k == "spits":
                        lab = f"{d['kind'].split(' (')[0]} {d['length_km']} km"
                    ax.annotate(lab, (d["x"], d["y"]), xytext=(4, 3), textcoords="offset points", fontsize=5.5, color="black",
                                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.7))
        for n_, (x, y) in LANDMARKS.items():
            if a <= x <= b and c <= y <= e:
                ax.plot(x, y, "*", ms=9, mfc="white", mec="black")
                ax.annotate(n_, (x, y), xytext=(5, -8), textcoords="offset points", fontsize=7, weight="bold")
    return over


def chain(*fs):
    def over(ax):
        for f in fs:
            if f:
                f(ax)
    return over


def legend_entries(K, sl):
    names = [str(s) for s in K["class_names"]]
    sh = K["shares"][:, sl[0], sl[1]]
    tot = sh.reshape(len(names), -1).sum(1)
    return [(C.LABELS[n], C.COLOURS[n]) for i, n in enumerate(names) if tot[i] > 0]


def main(argv):
    out_dir = Path(argv[0]) if argv else OUT
    out_dir.mkdir(parents=True, exist_ok=True)
    L, T, K, F = load()
    note_all = "PROPOSAL. Background maps for the 8 m coast pass; nothing moves in the game. 64 m whole-map pass."
    # ---- whole map
    sl0 = window(L, None)
    sl, ext = (sl0[0], sl0[1]), sl0[2]
    st = 2
    nr = Normalize(0, 6)
    img = sea_field(L, sl, T["range_spring"], CM_RANGE, nr, st, land_too=2)
    figure([dict(img=img, title="Spring tidal range (m); white: co-tidal lines, high water one hour apart; black: co-range lines",
                 cbar=(CM_RANGE, nr, "spring range, m"), over=cotidal(L, T, sl, st, ext))],
           out_dir / "tide_range_world.jpg", "Tides: spring range", note_all + " Linear shallow-water solve (M2 + S2), 512 m whole map, 128 m along the coasts.", ext)
    nc = LogNorm(0.05, 6)
    img = sea_field(L, sl, np.maximum(T["current_spring"], 0.05), CM_CUR, nc, st)
    figure([dict(img=img, title="Peak spring tidal current (m/s, log scale); red markers: tidal races",
                 cbar=(CM_CUR, nc, "m/s"), over=mark(F, ["races"], ext, 6))],
           out_dir / "tide_current_world.jpg", "Tides: peak current", note_all, ext)
    npow = LogNorm(0.3, 60)
    pw = np.where(K["shore"], K["wave_power_kw"], np.nan)
    img = sea_field(L, sl, np.maximum(np.nan_to_num(K["wave_power_kw"]), 0.3), CM_POW, npow, st, land_too=3, near_km=2.5)
    figure([dict(img=img, title="Mean wave power at the shore (kW per metre of crest); arrows: net longshore drift of sand (length ~ sqrt of rate)",
                 cbar=(CM_POW, npow, "kW/m"), over=arrows(L, K, sl, 3.0, ext))],
           out_dir / "waves_world.jpg", "Waves: exposure and longshore drift", note_all + " Fetch-limited wind sea plus ocean swell; CERC drift.", ext)
    rgb, m = shore_rgb(K, sl, st, dilate=3)
    base = land_base(L["h"][sl][::st, ::st], L["ocean"][sl][::st, ::st], L["dx"] * st)
    sea = np.array([0.80, 0.86, 0.92])
    img = np.where(L["ocean"][sl][::st, ::st][..., None], sea, base)
    img = np.where(m[..., None], rgb, img)
    figure([dict(img=img, title="Coast types (shares blended; shore band widened for the whole-map view)", legend=legend_entries(K, sl),
                 legend_cols=2, over=mark(F, ["spits", "islands", "dunes", "barriers"], ext, 5))],
           out_dir / "coast_types_world.jpg", "Coast types", note_all, ext)
    # ---- close-ups
    for key, (box, title) in VIEWS.items():
        r_, c_, ext = window(L, box)
        sl = (r_, c_)
        st = 1
        img1 = sea_field(L, sl, T["range_spring"], CM_RANGE, Normalize(0, 6), st, land_too=1)
        img2 = sea_field(L, sl, np.maximum(T["current_spring"], 0.05), CM_CUR, LogNorm(0.05, 6), st)
        img3 = sea_field(L, sl, np.maximum(np.nan_to_num(K["wave_power_kw"]), 0.3), CM_POW, LogNorm(0.3, 60), st, land_too=2, near_km=1.5)
        rgb, m = shore_rgb(K, sl, st, dilate=1)
        base = land_base(L["h"][sl], L["ocean"][sl], L["dx"])
        img4 = np.where(L["ocean"][sl][..., None], np.array([0.80, 0.86, 0.92]), base)
        dn = K["dune"][sl].astype(np.float32) / 250
        img4 = np.where((dn > 0.15)[..., None], (1 - 0.6 * dn[..., None]) * img4 + 0.6 * dn[..., None] * np.array(to_rgb("#e8c860")), img4)
        img4 = np.where(m[..., None], rgb, img4)
        span = box[1] - box[0]
        panels = [
            dict(img=img1, title="Spring tidal range, m (co-tidal lines one hour apart)", cbar=(CM_RANGE, Normalize(0, 6), "m"), over=cotidal(L, T, sl, st, ext)),
            dict(img=img2, title="Peak spring current, m/s", cbar=(CM_CUR, LogNorm(0.05, 6), "m/s"), over=mark(F, ["races"], ext)),
            dict(img=img3, title="Wave power at the shore, kW/m; arrows: longshore drift", cbar=(CM_POW, LogNorm(0.3, 60), "kW/m"),
                 over=arrows(L, K, sl, max(0.8, span / 35), ext)),
            dict(img=img4, title="Coast types (dunes inland in gold) and predicted features", legend=legend_entries(K, sl), legend_out=True, over=mark(F, ["spits", "islands", "mouths", "dunes", "flats", "barriers", "surf", "stacks"], ext)),
        ]
        figure(panels, out_dir / f"closeup_{key}.jpg", title, note_all, ext, ncols=2)
        print("wrote", key, flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
