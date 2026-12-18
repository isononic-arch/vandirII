"""A quick look at any planet-pass result, whole or cropped.

    python3 -m studies.planet.look FILE [natural|relief|geology|rain] [x0 x1 y0 y1 in world km] [OUT.png]
"""
import sys, numpy as np
from sim import maps
from sim.tectonics import load_config
f=sys.argv[1]; kind=sys.argv[2] if len(sys.argv)>2 else "natural"
d=np.load(f); h=d["h"]; dx=float(d["dx"]); oc=h<0  # today's sea
x0=float(d["x0"])/1000; z0=float(d["z0"])/1000
if len(sys.argv)>6:
    a,b,c,e=[float(v) for v in sys.argv[3:7]]; sl=(slice(int((c-z0)*1000/dx),int((e-z0)*1000/dx)),slice(int((a-x0)*1000/dx),int((b-x0)*1000/dx)))
else: sl=(slice(None),slice(None))
g=lambda k:d[k][sl]
h=g("h"); oc=h<0
# ocean = below sea and connected... lakes below sea level inland are rare; fine
if kind=="natural": img=maps.natural(h,oc,g("rain"),g("temp"),g("q"),g("surf"),dx,sed=g("sed"),units=g("units"),unit_names=list(load_config()["rock"]["units"]),lat=g("lat"))
elif kind=="relief": img=maps.relief(h,oc,dx,q=g("q"),surf=g("surf"))
elif kind=="geology":
    cfg=load_config(); img=maps.geology(g("units"),g("sed"),h,oc,dx,[u["colour"] for u in cfg["rock"]["units"].values()])
elif kind=="rain": img=maps.rainfall(g("rain"),h,oc,dx)
out=sys.argv[7] if len(sys.argv)>7 else "/tmp/show.png"
maps.save(img,out,title=None,km_per_px=dx/1000)
print(img.shape, "max h", h.max())
