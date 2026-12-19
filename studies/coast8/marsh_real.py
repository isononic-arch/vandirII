"""Marsh creek density, channel-and-pond share and pans per km2 (PROPOSAL yardstick). Real: 2 m lidar pieces cached by
studies/coast8/real.py; run from the repo root: PYTHONPATH=. python3 studies/coast8/marsh_real.py"""
import numpy as np, tifffile, scipy.ndimage as ndi
from skimage.morphology import skeletonize
from pathlib import Path
C=Path('out/coast8/real/cache')
def full(name, n=3000, piece=1000):
    A=np.zeros((n,n),np.float32)
    for i in range(0,n,piece):
        for j in range(0,n,piece):
            A[i:i+piece,j:j+piece]=tifffile.imread(C/f'{name}_{i}_{j}_2.0.tif')[:piece,:piece]
    return A
# NAVD88 datums (NOAA, approx): Nisqually / Skokomish MHW about 2.6-2.7 m, MHHW 3.0 m, MLLW about -0.7 m; marsh platform ~2.6-3.4
for name in ('nisqually','skokomish'):
    h=full(name); dx=2.0
    sm=ndi.median_filter(h,size=15)
    platform=(sm>2.4)&(sm<3.6)
    platform=ndi.binary_opening(platform,iterations=3)
    platform=ndi.binary_fill_holes(platform)&ndi.binary_dilation(platform,iterations=6)
    # water/channel inside the marsh: cells 0.4 m or more below the local platform (median of 30 m window), or flattened water
    loc=ndi.median_filter(h,size=31)
    low=platform&(h<loc-0.4)
    lab,nl=ndi.label(low); sz=np.bincount(lab.ravel())*dx*dx; sz[0]=0
    # pans: compact low patches not joined to the network of long channels; channels: skeleton length
    sk=skeletonize(low)
    area=platform.sum()*dx*dx/1e6
    # pans: blobs whose extent is round (area/(bbox^2)) and < 2000 m2
    objs=ndi.find_objects(lab); pans=0; pan_a=0
    for k,o in enumerate(objs,1):
        if o is None: continue
        a=sz[k]; 
        if a<20: continue
        hgt=(o[0].stop-o[0].start)*dx; w=(o[1].stop-o[1].start)*dx
        if a<3000 and a/(max(hgt,w)**2+1)>0.25: pans+=1; pan_a+=a
    print(f"{name}: marsh platform {area:.2f} km2, low (channels+pans) share {low.sum()*dx*dx/1e6/area:.3f}, channel length {sk.sum()*dx/1000/area:.1f} km/km2, pans {pans/area:.0f}/km2 covering {pan_a/1e6/area:.3f}")
