import json,re,sys,urllib.request as U,numpy as np,rasterio,concurrent.futures as F
from rasterio.windows import from_bounds
S=sys.argv[1];import glob
sc=json.load(open(glob.glob(S+"/zen/x/*/data_ids/confirmatory2025_scenes.json")[0]))
H="https://e84-earth-search-sentinel-data.s3.us-west-2.amazonaws.com/"
def one(m):
    t=m['tile'];y,mo,d=m['date'].split('-');p=f"sentinel-2-c1-l2a/{int(t[:2])}/{t[2]}/{t[3:]}/{y}/{int(mo)}/"
    ls=lambda q:U.urlopen(f"{H}?list-type=2&prefix={q}",timeout=60).read().decode()
    ks=re.findall(r"<Key>([^<]*)",ls(p)); sat=m['item'][:3]
    ds=sorted({k.rsplit('/',1)[0] for k in ks if f"{sat}_T{t}_{y}{mo}{d}" in k})
    if not ds: return m['region'],m['date'],"MISSING"
    pick=ds[0] if m['region']=='KH_TONLESAP' else ds[-1]  # two products on 2025-12-03; the first matches the published rates
    out=[]
    for bs,n in ((["B02","B03","B04","B08"],1024),(["B05","B06","B07","B8A","B11","B12"],512)):
        r=[]
        for b in bs:
            with rasterio.open("/vsicurl/"+H+pick+f"/{b}.tif") as s: r.append(s.read(1,window=from_bounds(*m['bounds'],transform=s.transform),boundless=True,fill_value=0,out_shape=(n,n)))
        out.append(np.stack(r))
    np.savez(f"{S}/bench/{m['region']}_{m['date']}_{t}.npz",x10=out[0],x20=out[1]); return m['region'],m['date'],len(ds),out[0].dtype,int(out[0].min())
with F.ThreadPoolExecutor(8) as ex:
    for r in ex.map(one,sc): print(*r,flush=True)
