"""vs.py WORK FRAME_ZxHxW.raw NOISE.json : noise-scaled rounding + rawl against fixed-rate CCSDS 122 (BPE.MOD) at equal rate.
WORK holds fast/rawl, idc/bpe (BPE.MOD), dr/nearq.py and vs/."""
import sys,os,json,numpy as np,subprocess as sp
S,f,nj=sys.argv[1:4];sys.path.insert(0,S+"/dr");import nearq
n,(Z,H,W)=os.path.basename(f)[:-4].rsplit("_",1)[0],nearq.split(f)[1];a=np.fromfile(f,'<u2').reshape(Z,H,W);N=json.load(open(nj));D=f"{S}/vs/{n}.";d=f"{Z}x{H}x{W}"
A=a.astype(np.float32);sg=np.stack([np.sqrt(b*np.maximum(x,1)) for b,x in zip(N,A)]);use=[z for z in range(Z) if np.median(a[z])>50]
def run(*c):return sp.run([str(x) for x in c],capture_output=True,text=True).stdout
def met(R,t,bits):
    e=R-A;e=e[use];s=sg[use];k=100;h,w=H//k*k,W//k*k;bm=lambda x:x[:,:h,:w].reshape(-1,h//k,k,w//k,k).mean((2,4))
    r2=float(((e/s).astype(float)**2).mean());B=np.abs(bm(e))/bm(A[use])*100;C=np.abs(e.mean(1))/A[use].mean(1)*100
    bn=np.abs(bm(e))/(bm(s)/k) # block mean error in units of its own noise
    print("%-9s %-22s %.3f bits err/noise %.3f noise +%.1f%% maxerr/noise %.1f blockmean p99 %.4f%% (%.2f of its noise) col max %.3f%%"%(n,t,bits,r2**.5,100*((1+r2)**.5-1),float(np.abs(e/s).max()),np.percentile(B,99),np.sqrt((bn**2).mean()),C[:,20:-20].max()),flush=True);return bits,r2**.5
for m in("s1","s2"):
    o=np.empty_like(a);R=np.empty_like(A)
    for z in range(Z):q,r=nearq.table(m,N[z],np.bincount(a[z].ravel()));o[z]=q[a[z]];R[z]=r[o[z]]
    g=f"{D}{m}_{d}.raw";o.tofile(g);sh=f[:-len(d)-5]+".sh"
    if os.path.exists(sh):open(f"{D}{m}.sh","w").write(open(sh).read())
    b=float(run(S+"/fast/rawl","e",g,d,D+m).split()[2]);assert "RT_OK" in run(S+"/fast/rawl","d",g,d,D+m);p=met(R,"rawl step "+m,b)
    if m=="s1":P1=p
    else:P2=p
off=np.zeros((Z,W),int)
for z in range(Z):
    c=np.median(a[z],axis=0);k=np.pad(c,50,'reflect');sm=np.array([np.median(k[i:i+101]) for i in range(W)]);off[z]=np.rint(c-sm)
def ccsds(rate,t,eq):
    R=np.empty_like(A);tot=0;ps=[]
    for z in range(Z):
        x=a[z].astype(int)-(off[z] if eq else 0);lo=min(0,x.min());x=x-lo;g=f"{D}b{z}";np.minimum(x,16383).astype('<u2').tofile(g)
        run(S+"/idc/bpe","-e",g,"-o",g+".c","-r",rate,"-w",W,"-h",H,"-b",14,"-t",t,"-s",1024);run(S+"/idc/bpe","-d",g+".c","-o",g+".d")
        tot+=os.path.getsize(g+".c");R[z]=np.fromfile(g+".d",'<u2').reshape(H,W).astype(np.float32)+lo+(off[z] if eq else 0)
    return met(R,"ccsds122 r%.2f %s%s"%(rate,"int" if t else "float"," eq" if eq else ""),tot*8/a.size)
ccsds(4,1,1);ccsds(4,0,0)
C=[ccsds(r,0,1) for r in(2.,round(P1[0],2),round(P2[0],2),3.4,4.)];C.sort(key=lambda t:t[1])
for nm,p in(("s1",P1),("s2",P2)):
    print(n,"rate for CCSDS 122 to match the error of rawl",nm,": %.3f vs %.3f"%(np.interp(np.log(p[1]),np.log([c[1] for c in C]),[c[0] for c in C],left=np.nan,right=np.nan),p[0]))
