import rasterio, numpy as np
from rasterio.windows import from_bounds
from pyproj import Transformer
from PIL import Image
B="/vsicurl/https://sentinel-cogs.s3.us-west-2.amazonaws.com/sentinel-s2-l2a-cogs/30/U/UU/2026/4/S2C_30UUU_20260408_0_L2A"
tr=Transformer.from_crs(4326,32630,always_xy=True)
P={"A":(-4.748,48.164),"B":(-4.478,48.209)}
for k,(lo,la) in P.items():
    x,y=tr.transform(lo,la); x=round(x/10)*10; y=round(y/10)*10
    for band in ["TCI","B08"]:
        with rasterio.open(f"{B}/{band}.tif") as ds:
            w=from_bounds(x-1000,y-1000,x+1000,y+1000,ds.transform)
            a=ds.read(window=w)
        if band=="TCI": Image.fromarray(np.moveaxis(a,0,-1)).save(f"tile{k}_TCI.png")
        else:
            np.save(f"tile{k}_B08.npy",a[0])
            v=np.percentile(a[0],(1,99)); g=np.clip((a[0]-v[0])/(v[1]-v[0])*255,0,255).astype(np.uint8); Image.fromarray(g).save(f"tile{k}_B08.png")
    print(k,x,y,a.shape)
