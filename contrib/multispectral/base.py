import sys,re,os,numpy as np,imagecodecs as ic
p=sys.argv[1];n=os.path.basename(p);z,y,x=map(int,re.search(r"_(\d+)x(\d+)x(\d+)",n).groups())
a=np.fromfile(p,'<u2').reshape(z,y,x);r={}
def chk(e,d,b): assert np.array_equal(np.squeeze(d(e)),b); return len(e)
r['j2k']=sum(chk(ic.jpeg2k_encode(b.copy(),level=0,reversible=True,codecformat='j2k'),ic.jpeg2k_decode,b) for b in a)
r['jpegls']=sum(chk(ic.jpegls_encode(b.copy()),ic.jpegls_decode,b) for b in a)
r['jxl_e9']=sum(chk(ic.jpegxl_encode(b.copy(),lossless=True,effort=9),ic.jpegxl_decode,b) for b in a)
r['zstd19+d']=sum(len(ic.zstd_encode(np.diff(b,axis=1,prepend=0).astype('<u2').tobytes(),19)) for b in a)
print(n.split('_%dx'%z)[0],*(f"{k} {v*8/a.size:.4f}" for k,v in r.items()),flush=True)
