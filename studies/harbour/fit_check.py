"""Lay the harbour study over the layout study's world shape, with the old town at New Vanton's site.
Reads stages.npz and ../masks1024.npz; writes harbour_fit_check.png and fit_check.json."""
import json
import numpy as np
from scipy import ndimage as ndi
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

K = 0.125 * 2.556 / 2.56                                  # km per pixel of the 1024 world-shape image (see ../layout.py)
NV = (194.6, 430.1)                                       # New Vanton on that image
DX = 0.02
m = np.load("../layout/masks1024.npz"); world = np.zeros((1024, 1024), bool)
for k in m.files:
    world |= m[k]
d = np.load("stages.npz"); sim = d["today"] > 0; town = d["town"]; NY, NX = sim.shape
ty, tx = np.where(town); yy, xx = np.mgrid[0:NY, 0:NX]
wx = NV[0] + (xx - tx.mean()) * DX / K; wy = NV[1] + (yy - ty.mean()) * DX / K     # where each harbour cell falls on the world shape
exist = ndi.map_coordinates(ndi.zoom(world.astype(np.float32), 8, order=1), [wy * 8, wx * 8], order=1) > 0.5
row = np.where(exist[int(ty.mean())])[0]
out = {"harbour_study_land_km2": round(float(sim.sum() * DX * DX)), "world_shape_land_in_same_window_km2": round(float(exist.sum() * DX * DX)),
       "land_only_in_study_km2": round(float((sim & ~exist).sum() * DX * DX)), "land_only_in_world_shape_km2": round(float((exist & ~sim).sum() * DX * DX)),
       "world_shape_land_width_at_old_town_km": round(float((row.max() - row.min()) * DX), 1), "western_landmass_km2": round(float(m["blue"].sum() * K * K))}
json.dump(out, open("fit_check.json", "w"), indent=1); print(out)
c = lambda s: np.array([int(s[i:i + 2], 16) for i in (1, 3, 5)]) / 255
img = np.zeros((NY, NX, 3)); img[:] = c("#2f6da3"); img[exist & sim] = c("#7fa35f"); img[sim & ~exist] = c("#e2a04a"); img[exist & ~sim] = c("#9a7fc4"); img[town] = c("#c8553d")
fig = plt.figure(figsize=(10, 11.6), dpi=100, facecolor="#f6f2e8"); ax = fig.add_axes([0.03, 0.12, 0.94, 0.80]); ax.imshow(img, interpolation="nearest"); ax.axis("off")
ax.contour(exist, [0.5], colors="white", linewidths=2.2)
sb = 5 / DX; ax.plot([NX - sb - 30, NX - 30], [NY - 30, NY - 30], color="white", lw=4, solid_capstyle="butt")
ax.text(NX - 30 - sb / 2, NY - 42, "5 km", color="white", ha="center", va="bottom", fontsize=13, weight="bold")
fig.text(0.03, 0.975, "Fit check: the harbour study against the world shape", fontsize=18, weight="bold", va="top")
fig.text(0.03, 0.945, "White line: the coast in the layout study, with the old town placed at New Vanton's site.", fontsize=11, va="top", color="#333")
fig.legend(handles=[Patch(color="#7fa35f", label="Land in both"), Patch(color="#e2a04a", label="Land only in the harbour study"), Patch(color="#9a7fc4", label="Land only in the world shape"),
                    Patch(color="#2f6da3", label="Sea in both"), Patch(color="#c8553d", label="Old town")], loc="lower left", bbox_to_anchor=(0.03, 0.02), ncol=3, frameon=False, fontsize=11.5)
fig.savefig("harbour_fit_check.png", facecolor=fig.get_facecolor())
