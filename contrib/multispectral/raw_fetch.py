import sys,re,io,os,json,numpy as np;S=sys.argv[1];sys.path.insert(0,__import__("os").path.dirname(__file__));import remote_zip as rz,tifffile,urllib.request as U,concurrent.futures as F
def sv(n,a): np.save(f"{S}/raw/{n}.npy",a);print(n,a.shape,a.dtype,"min/max",[(int(b.min()),int(b.max())) for b in a][:13],"uniq",[len(np.unique(b[:512])) for b in a][:13],flush=True)
def phi(k):
    z=rz.Z(18746355,"phisat2_L0.zip");L=[i.filename for i in z.infolist()];d=sorted({f.split('/')[1] for f in L if f.count('/')>1});s=d[k]
    fs=sorted(f for f in L if f'/{s}/' in f and '_Raw_Band' in f)
    b=[tifffile.imread(io.BytesIO(z.read(f))) for f in fs]; h=min(x.shape[0] for x in b);sv(f"phi_{s.split('_')[2].lstrip('0')}",np.stack([x[:h] for x in b]))
def ven(j):
    r=json.load(U.urlopen("https://zenodo.org/api/records/14174195"));fs=sorted(f['key'] for f in r['files'] if 'Original' in f['key']);
    if j==0:print("venus orig zips",fs[:3],len(fs),flush=True)
    z=rz.Z(14174195,fs[j*7%len(fs)]);i=[i for i in z.infolist() if i.filename.endswith('.tif')][j];a=tifffile.imread(io.BytesIO(z.read(i.filename)));print(i.filename,a.shape,a.dtype,flush=True)
    a=np.moveaxis(a,-1,0) if a.ndim==3 and a.shape[-1]<a.shape[0] else a; sv("ven_"+str(j),a if a.ndim==3 else a[None])
def s2(q):
    zf,k=q;z=rz.Z(8367083,zf);L=[i.filename for i in z.infolist() if i.filename.endswith('.tif')];g=sorted({f.rsplit('_B',1)[0] for f in L});p=g[k%len(g)]
    fs=[f for b in("B02","B03","B04","B08","B05","B06","B07","B8A","B11","B12") for f in L if f.startswith(p) and f.endswith(b+".tif")]
    b=[tifffile.imread(io.BytesIO(z.read(f))) for f in fs];print(p.split('/')[0],[x.shape for x in b],flush=True);sv(f"s2_{zf[:-4]}_{k}_10",np.stack(b[:4]));sv(f"s2_{zf[:-4]}_{k}_20",np.stack(b[4:8]))
def w(a):
    try:a[0](a[1])
    except Exception as e:print(a[0].__name__,a[1],repr(e)[:200],flush=True)
J=[(phi,k) for k in(0,12,25,38,50)]+[(ven,j) for j in range(3)]+[(s2,q) for q in(("2.zip",3),("5.zip",20),("9.zip",30),("14.zip",10))]
with F.ThreadPoolExecutor(6) as ex:list(ex.map(w,J))
