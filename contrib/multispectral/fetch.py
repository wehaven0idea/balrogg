import sys,re,subprocess,urllib.request as U,os,numpy as np,tifffile,imagecodecs,concurrent.futures as F
S=sys.argv[1]; G="https://storage.googleapis.com/"
get=lambda u:U.urlopen(u,timeout=120).read()
def dl(u,p):
    if not os.path.exists(p): subprocess.run(["curl","-sf","--retry","3","-o",p,u],check=True)
    return p
def ls(b,p,d=True):
    t=get(f"{G}{b}?prefix={p}"+("&delimiter=/" if d else "")).decode()
    return re.findall(r"<Prefix>([^<]*/)</Prefix>",t)[1:] if d else list(zip(re.findall(r"<Key>([^<]*)</Key>",t),re.findall(r"<Size>(\d+)",t)))
def crop(a,n):
    # deterministic rule: centre crop
    y=(a.shape[0]-n)//2; x=(a.shape[1]-n)//2; return a[y:y+n,x:x+n]
def save(name,bands):
    a=np.stack(bands).astype('<u2'); a.tofile(f"{S}/data/{name}_{a.shape[0]}x{a.shape[1]}x{a.shape[2]}.raw")
    print(name,a.shape,[(int(b.min()),int(b.max()),len(np.unique(b))) for b in a],"zero%",(a==0).mean(),flush=True)
# Landsat 8 L1TP: name, path/row, month
for name,pr in [("l8_toulouse","198/030"),("l8_amazon","231/062"),("l8_sahara","190/043"),("l8_iowa","026/031"),("l8_alps","195/028")]:
    try:
        ps=[p for p in ls("gcp-public-data-landsat",f"LC08/01/{pr}/") if "L1TP" in p and p.endswith("T1/")]
        ps=[p for p in ps if re.search(r"_\d{6}_20(19|20)0[678]",p)]
        best=None
        for p in ps:
            id=p.split("/")[-2]; m=get(f"{G}gcp-public-data-landsat/{p}{id}_MTL.txt").decode()
            c=float(re.search(r"CLOUD_COVER = ([\d.-]+)",m)[1])
            if best is None or c<best[0]: best=(c,p,id)
        c,p,id=best; print(name,id,"cloud",c)
        with F.ThreadPoolExecutor(8) as ex:
            fs=list(ex.map(lambda b:dl(f"{G}gcp-public-data-landsat/{p}{id}_B{b}.TIF",f"{S}/dl/{id}_B{b}.TIF"),[1,2,3,4,5,6,7,9]))
        save(name,[crop(tifffile.imread(f),1024) for f in fs])
        for f in fs: os.remove(f)
    except Exception as e: print(name,"ERR",repr(e))
for name,t in [("s2_toulouse","31/T/CJ"),("s2_amazon","20/M/RB"),("s2_sahara","32/R/PN"),("s2_iowa","15/T/VG"),("s2_alps","32/T/LS")]:
    try:
        z="".join(t.split("/"))
        ps=[p for y in ("2020","2021","2019") for s in "AB" for p in ls("gcp-public-data-sentinel-2",f"tiles/{t}/S2{s}_MSIL1C_{y}0") if re.search(r"_20\d\d0[678]\d\dT",p)]
        best=None
        for p in ps[:14]:
            m=get(f"{G}gcp-public-data-sentinel-2/{p}MTD_MSIL1C.xml").decode()
            c=float(re.search(r"Cloud_Coverage_Assessment>([\d.]+)",m)[1])
            ks=[k for k,s in ls("gcp-public-data-sentinel-2",p+"GRANULE/",False) if re.search(r"IMG_DATA/.*_B..\.jp2$",k)]
            sz=sum(int(s) for k,s in ls("gcp-public-data-sentinel-2",p+"GRANULE/",False) if k in ks)
            # full-swath granules only: prefer large files
            if len(ks)==13 and sz>4e8 and (best is None or c<best[0]): best=(c,p,ks)
        c,p,ks=best; print(name,p.split("/")[-2],"cloud",c)
        k={x[-7:-4]:x for x in ks}
        def rd(b): 
            f=dl(f"{G}gcp-public-data-sentinel-2/{k[b]}",f"{S}/dl/{name}_{b}.jp2"); a=imagecodecs.jpeg2k_decode(open(f,'rb').read()); os.remove(f); return a
        with F.ThreadPoolExecutor(4) as ex: r=dict(zip(k,ex.map(rd,k)))
        save(name+"10",[crop(r[b],1024) for b in ("B02","B03","B04","B08")])
        save(name+"20",[crop(r[b],1024) for b in ("B05","B06","B07","B8A","B11","B12")])
    except Exception as e: print(name,"ERR",repr(e))
