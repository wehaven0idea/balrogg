import sys,time,numpy as np,imagecodecs as I
f,m=sys.argv[1:3];Z,H,W=map(int,f.rsplit("_",1)[1][:-4].split("x"));a=np.fromfile(f,'<u2').reshape(Z,H,W)
E={"jxl3":lambda b:I.jpegxl_encode(b,lossless=True,effort=3,numthreads=1),"jxl7":lambda b:I.jpegxl_encode(b,lossless=True,effort=7,numthreads=1),"jxl9":lambda b:I.jpegxl_encode(b,lossless=True,effort=9,numthreads=1),
"jls":lambda b:I.jpegls_encode(b),"zstd_delta":lambda b:I.zstd_encode(np.diff(b.astype('i2'),axis=1,prepend=0).astype('<i2').tobytes(),19)}[m]
D={"jxl":I.jpegxl_decode,"jls":I.jpegls_decode}
n=0;t=0;ok=True
for z in range(Z):
    b=np.ascontiguousarray(a[z]);s=time.process_time();e=E(b);t+=time.process_time()-s;n+=len(e)
    if m[:3] in D:ok&=bool((D[m[:3]](e)==b).all())
print(f.split("/")[-1].rsplit("_",1)[0],m,"%.4f"%(n*8/a.size),"ok" if ok else "FAIL","%.2f Msamp/s"%(a.size/t/1e6),flush=True)
