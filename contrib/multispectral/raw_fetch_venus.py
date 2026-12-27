import sys,io,json,collections,numpy as np;S=sys.argv[1];sys.path.insert(0,__import__("os").path.dirname(__file__));import remote_zip as rz,tifffile,concurrent.futures as F
Z={k:rz.Z(14174195,"ASH_L0_OriginalBands_%02d.zip"%k) for k in range(1,12)};D=collections.defaultdict(dict)
for k,z in Z.items():
    for i in z.infolist():
        if i.filename.endswith('.tif'): p,b=i.filename[:-4].rsplit('_B',1);D[p.split('/')[-1]][int(b)]=(k,i.filename)
ok=sorted(p for p in D if len(D[p])==12);print(len(D),len(ok),collections.Counter(len(v) for v in D.values()))
for q in(len(ok)//5,len(ok)//2,len(ok)*4//5):
    p=ok[q];b=[tifffile.imread(io.BytesIO(Z[k].read(f))) for _,(k,f) in sorted(D[p].items())];print(p,{x.shape for x in b},[(int(x.min()),int(x.max())) for x in b]);h=min(x.shape[0] for x in b);w=min(x.shape[1] for x in b);np.save(f"{S}/raw/venus_{q}.npy",np.stack([x[:h,:w] for x in b]))
