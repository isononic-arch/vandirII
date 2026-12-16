"""Split the world-shape image into one land mask per landmass. Writes masks1024.npz for layout.py."""
import numpy as np
from PIL import Image
from scipy import ndimage as ndi

a = np.asarray(Image.open("../../inputs/world_shape/world_shape_labeled.png").convert("RGB")).astype(int)
r, g, b = a[..., 0], a[..., 1], a[..., 2]
sat = a.max(-1) - a.min(-1)
m = {"red": (r > 180) & (g < 80) & (b < 90), "blue": (b > 150) & (r < 100), "orange": (r > 200) & (g > 100) & (b < 80), "purple": (r > 120) & (b > 140) & (g < 110)}
used = np.zeros_like(r, bool)
for k in m:                                   # keep the largest connected piece of each colour
    lab, n = ndi.label(m[k]); m[k] = lab == (np.argmax(ndi.sum(m[k], lab, range(1, n + 1))) + 1); used |= m[k]
m["south"] = (sat > 40) & ~ndi.binary_dilation(used, iterations=3)   # the small southern islands
np.savez_compressed("masks1024.npz", **m)
print({k: int(v.sum()) for k, v in m.items()})
