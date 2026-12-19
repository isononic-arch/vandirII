"""The same measure on written blocks (1 m) of the harbour mouth box (rx -164..-162, rz -56..-54).
    python3 studies/coast8/marsh_ours.py BLOCKS_DIR"""
import numpy as np, glob, os, sys, scipy.ndimage as ndi
from skimage.morphology import skeletonize
S='/tmp/claude-0/s/814484526380'; d=sys.argv[1] if len(sys.argv)>1 else f'{S}/mouth_new'
N=1536; st=np.zeros((N,N),'<U12'); wet=np.zeros((N,N),bool); top=np.zeros((N,N),np.int16)
for f in glob.glob(f'{d}/cols/*.npz'):
    rx,rz=[int(v) for v in os.path.basename(f).split('.')[1:3]]
    if not (-164<=rx<=-162 and -56<=rz<=-54): continue
    z=np.load(f,allow_pickle=True); sl=(slice((rz+56)*512,(rz+57)*512),slice((rx+164)*512,(rx+165)*512))
    st[sl]=z['style']; wet[sl]=z['wtop']>z['top']; top[sl]=z['top']
marsh=np.isin(st,['marsh','marsh_pan'])&~wet
plat=ndi.binary_fill_holes(ndi.binary_closing(marsh,iterations=8))&ndi.binary_dilation(marsh,iterations=8)
low=plat&(wet|(st=='marsh_pan'))
sk=skeletonize(plat&wet)
area=plat.sum()/1e6
lab,n=ndi.label(low); sz=np.bincount(lab.ravel()); pans=0; pa=0
for k,o in enumerate(ndi.find_objects(lab),1):
    if o is None or sz[k]<20: continue
    h=o[0].stop-o[0].start; w=o[1].stop-o[1].start
    if sz[k]<3000 and sz[k]/(max(h,w)**2+1)>0.25: pans+=1; pa+=sz[k]
print(f"ours: marsh platform {area:.2f} km2, low share {low.sum()/1e6/area:.3f}, channel length {sk.sum()/1000/area:.1f} km/km2, pans {pans/area:.0f}/km2 covering {pa/1e6/area:.3f}, marsh_pan cells {(st=='marsh_pan').sum()}")
