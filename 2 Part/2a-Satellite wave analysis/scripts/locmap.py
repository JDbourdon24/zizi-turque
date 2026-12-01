import numpy as np; from pyproj import Transformer
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
tr=Transformer.from_crs(4326,32630,always_xy=True)
a=np.load("ov.npy"); x0,y0=tr.transform(-5.05,47.95); x1,y1=tr.transform(-4.25,48.40)
v=np.percentile(a[a>0],(2,98))
fig,ax=plt.subplots(figsize=(9,6)); ax.imshow(a,cmap='bone',vmin=v[0],vmax=v[1]*0.5,extent=[x0/1e3,x1/1e3,y0/1e3,y1/1e3])
for k,(lo,la),c in [("Tile A (h≈47 m)",(-4.748,48.164),'orange'),("Tile B (h≈13 m)",(-4.478,48.209),'red')]:
    x,y=tr.transform(lo,la); ax.add_patch(plt.Rectangle((x/1e3-1,y/1e3-1),2,2,fill=False,ec=c,lw=2)); ax.text(x/1e3+1.5,y/1e3+1.5,k,color=c,fontsize=10,fontweight='bold')
for k,(lo,la) in [("IBI cell A",(-4.75,48.167)),("IBI cell B",(-4.472,48.195))]:
    x,y=tr.transform(lo,la); ax.plot(x/1e3,y/1e3,'x',color='yellow',ms=8)
ax.set_xlabel("UTM 30N easting [km]"); ax.set_ylabel("UTM 30N northing [km]")
ax.set_title("Sentinel-2C, 2026-04-08 11:27:52 UTC (tile 30UUU, B08) – Iroise Sea / Douarnenez Bay\n(× = nearest CMEMS IBI wave-model grid cells)",fontsize=10)
plt.savefig("fig_location_map.png",dpi=170,bbox_inches='tight')
