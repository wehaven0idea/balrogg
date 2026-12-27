import json,re,sys,glob,os,urllib.request as U,numpy as np,rasterio,concurrent.futures as F
from rasterio.windows import from_bounds
S=sys.argv[1];H="https://e84-earth-search-sentinel-data.s3.us-west-2.amazonaws.com/"
sc=json.load(open(glob.glob(S+"/zen/x/*/data_ids/confirmatory2025_scenes.json")[0]))
def one(m):
    n=f"{m['region']}_{m['date']}"
    if not os.path.exists(f"{S}/big/{n}.npz"): return n,"-"
    t=m['tile'];y,mo,d=m['date'].split('-');p=f"sentinel-2-c1-l2a/{int(t[:2])}/{t[2]}/{t[3:]}/{y}/{int(mo)}/{m['item'][:3]}_T{t}_{y}{mo}{d}"
    ks=re.findall(r"<Key>([^<]*)",U.urlopen(f"{H}?list-type=2&prefix={p}",timeout=60).read().decode())
    ds=sorted({k.rsplit('/',1)[0] for k in ks}); o={}
    for b in ("AOT","WVP","SCL"):
        with rasterio.open(f"/vsicurl/{H}{ds[0]}/{b}.tif") as s: o[b]=s.read(1,window=from_bounds(*m['bounds'],transform=s.transform),out_shape=(512,512)); r=s.res
    np.savez(f"{S}/big/aux_{n}.npz",**o); return n,{b:(int(v.min()),int(v.max()),len(np.unique(v))) for b,v in o.items()},r,[k.rsplit('/',1)[1] for k in ks if k.startswith(ds[0])][:30]
with F.ThreadPoolExecutor(9) as ex:
    for r in ex.map(one,sc): print(*r)
