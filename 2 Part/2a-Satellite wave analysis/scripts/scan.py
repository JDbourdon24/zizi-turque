import requests, re, json, concurrent.futures as cf
B="https://sentinel-cogs.s3.us-west-2.amazonaws.com"
def ls(prefix):
    r=requests.get(B,params={"list-type":"2","prefix":prefix,"delimiter":"/"},timeout=60).text
    return re.findall(r"<Prefix>([^<]*)</Prefix>",r)[1:]
scenes=[]
for y,ms in [(2025,range(4,11)),(2026,range(3,12))]:
    for m in ms:
        scenes+=ls(f"sentinel-s2-l2a-cogs/30/U/UU/{y}/{m}/")
def meta(p):
    n=p.rstrip('/').split('/')[-1]
    try:
        j=requests.get(f"{B}/{p}{n}.json",timeout=60).json()
        pr=j["properties"]
        return n,pr.get("datetime"),pr.get("eo:cloud_cover"),pr.get("s2:nodata_pixel_percentage"),pr.get("s2:water_percentage"),j["bbox"]
    except Exception as e: return n,None,None,None,None,str(e)
with cf.ThreadPoolExecutor(16) as ex:
    res=list(ex.map(meta,scenes))
json.dump(res,open("scenes.json","w"))
for r in sorted(res,key=lambda r:(r[2] if r[2] is not None else 999)):
    if r[2] is not None and r[2]<25: print(r[:5])
print(res[0][5])
