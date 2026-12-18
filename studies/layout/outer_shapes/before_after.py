"""Before/after views of a region run. Usage: before_after.py after.npz out.png title x0 x1 y0 y1 [folder of "before" runs]
The "before" runs are the same region runs made with the design unchanged; they are large and kept out of git."""
import sys; sys.path.insert(0, "/home/user/vandirII")
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import ndimage as ndi
from sim import maps
from sim.tectonics import load_config
f, out, title = sys.argv[1:4]; bx = [float(v) for v in sys.argv[4:8]]; BASE = sys.argv[8] if len(sys.argv) > 8 else "out/planet_before"
cfg = load_config(); names = list(cfg["rock"]["units"])
def view(path):
    d = np.load(path, allow_pickle=True); dx, x0, z0 = float(d["dx"]), float(d["x0"]), float(d["z0"])
    c0, c1 = [int((v*1000-x0)/dx) for v in bx[:2]]; r0, r1 = [int((v*1000-z0)/dx) for v in bx[2:]]
    sl = (slice(max(r0,0), r1), slice(max(c0,0), c1)); g = {k: d[k][sl] for k in ("h","sed","q","surf","ocean","rain","temp","units","lat")}
    land = g["h"] > 0; lab, n = ndi.label(land); sz = np.sort(ndi.sum(land, lab, range(1, n+1))*(dx/1000)**2)[::-1]
    lake = (~g["ocean"]) & (g["surf"]-g["h"] > 1)
    print("%s: land %.1f km2 in %d pieces %s; lakes %.1f km2" % (path.split("/")[-1], land.sum()*(dx/1000)**2, n, np.round(sz[:10],1), lake.sum()*(dx/1000)**2))
    return maps.natural(g["h"], g["ocean"], g["rain"], g["temp"], g["q"], g["surf"], dx, sed=g["sed"], units=g["units"], unit_names=names, lat=g["lat"])
A, B = view(f.replace("out/planet", BASE)), view(f)
ext = [bx[0], bx[1], bx[3], bx[2]]; asp = (bx[3]-bx[2])/(bx[1]-bx[0])
fig, axs = plt.subplots(1, 2, figsize=(18, 9*asp+0.9), dpi=72)
for ax, im, t in zip(axs, (A, B), ("before (same run, design unchanged)", "after (PROPOSAL)")):
    ax.imshow(np.clip(im, 0, 1), extent=ext, interpolation="bilinear"); ax.set_title(t, fontsize=13); ax.set_xlabel("km east"); ax.set_ylabel("km south"); ax.grid(color="w", alpha=0.15, lw=0.5)
fig.suptitle(title, fontsize=14); fig.tight_layout(); fig.savefig(out); print("saved", out)
