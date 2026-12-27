import json,re,sys,glob,os,datetime as D,urllib.request as U,numpy as np,rasterio,concurrent.futures as F
from rasterio.windows import from_bounds
S=sys.argv[1]
sc=json.load(open(glob.glob(S+"/zen/x/*/data_ids/confirmatory2025_scenes.json")[0]))
H="https://e84-earth-search-sentinel-data.s3.us-west-2.amazonaws.com/";G="https://storage.googleapis.com/gcp-public-data-sentinel-2"
get=lambda u:U.urlopen(u,timeout=90).read().decode()
B10=["B02","B03","B04","B08"];B20=["B05","B06","B07","B8A","B11","B12"]
def rd(u,b,n):
    with rasterio.open("/vsicurl/"+u) as s: return s.read(1,window=from_bounds(*b,transform=s.transform),boundless=True,fill_value=0,out_shape=(n,n))
def st(d,b): return np.stack([rd(f"{H}{d}/{x}.tif",b,1024) for x in B10]),np.stack([rd(f"{H}{d}/{x}.tif",b,512) for x in B20])
def one(m):
  try:
    t=m['tile'];name=f"{m['region']}_{m['date']}";out=f"{S}/big/{name}.npz"
    t0=D.date.fromisoformat(m['date']);z=np.load(f"{S}/bench/{name}_{t}.npz");bn=m['bounds'];c=[]
    if (z['x10'][0]==0).mean()>.001: return name,"skip: nodata"
    for k in range(6):
        y,mo=divmod(t0.year*12+t0.month-1-k,12);p=f"sentinel-2-c1-l2a/{int(t[:2])}/{t[2]}/{t[3:]}/{y}/{mo+1}/"
        for d in re.findall(r"<Prefix>([^<]*_L2A)/",get(f"{H}?list-type=2&prefix={p}&delimiter=/")):
            q=re.search(r"_(\d{8})T",d)[1];dt=D.date(int(q[:4]),int(q[4:6]),int(q[6:]))
            if dt<t0: c.append((dt,d))
    c.sort(reverse=True);prev=[]
    for dt,d in c:
        try: s=rd(f"{H}{d}/SCL.tif",bn,512)
        except Exception: continue
        if np.isin(s,(0,1,3,8,9,10)).mean()<.02 and (not prev or prev[-1][0]!=dt): prev.append((dt,d))
        if len(prev)==4: break
    P=[st(d,bn) for _,d in prev]
    kw=dict(x10=z['x10'],x20=z['x20'],p10=np.array([p[0] for p in P]),p20=np.array([p[1] for p in P]))
    # matching L1C
    sat,q=m['item'][:3],m['item'].split('_')[2]; r=f"tiles/{int(t[:2])}/{t[2]}/{t[3:]}/{sat}_MSIL1C_{q}"
    ps=re.findall(r"<Prefix>([^<]*SAFE)/",get(f"{G}?prefix={r}&delimiter=/")); l1="none"
    if ps:
        ks=re.findall(r"<Key>([^<]*IMG_DATA/[^<]*_B..\.jp2)",get(f"{G}?prefix={ps[-1]}/GRANULE/"));k={x[-7:-4]:x for x in ks}
        kw['l10']=np.stack([rd(f"{G}/{k[b]}",bn,1024) for b in B10]);kw['l20']=np.stack([rd(f"{G}/{k[b]}",bn,512) for b in B20]);l1=ps[-1][-40:]
    np.savez(out,**kw);return name,[str((t0-a).days)+"d" for a,_ in prev],l1
  except Exception as e: return m['region'],m['date'],repr(e)[:200]
pick=[m for m in sc if (m['region'],m['date'][5:7]) in {('UA_POLTAVA','09'),('VN_TRAMCHIM','02'),('EG_NILEDELTA','06'),('KE_NAKURU','11'),('CD_YANGAMBI','02'),('VN_KONKAKINH','03'),('VN_THAIBINH','12'),('KH_TONLESAP','01'),('EG_NILEDELTA','12')}]
with F.ThreadPoolExecutor(9) as ex:
    for r in ex.map(one,pick): print(*r,flush=True)
