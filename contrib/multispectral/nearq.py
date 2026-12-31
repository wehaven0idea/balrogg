#!/usr/bin/env python3
"""Bounded-error rounding placed in front of rawl, rawx or rawz (they stay unchanged and lossless).
  nearq.py q IN_ZxHxW.raw OUT%s_ZxHxW.raw MODE[,MODE...]    MODE: m1 = error at most 1 count, m2, ...; s0.5 = step of 0.5 noise sigma, s1, ...
Writes OUT, its .sh and OUT.npz (one table per band: count -> code, code -> restored count).
  nearq.py r CODES_ZxHxW.raw OUT.f32 [ORIGINAL.raw]   restore counts (32-bit floats) from the codes and their .npz
  nearq.py cal MODEL.json FRAME_ZxHxW.raw ...   noise model of one sensor from several frames, needed by the s modes (NOISE=MODEL.json)
Noise model per band: variance = b*signal, with the lowest b found in any frame, because terrain texture only ever adds to it."""
import sys,re,os,shutil,json,numpy as np
from numpy.lib.stride_tricks import sliding_window_view
def split(f):
    n,d=re.match(r"(.*)_(\d+x\d+x\d+)\.raw$",f).groups();return n,tuple(map(int,d.split("x")))
def noise(b):
    """One band -> variance/signal: residual of two-sided interpolation, lower quartile over smooth 16x16 blocks."""
    H,W=b.shape;h=min(H,1536)//16*16;y=(H-h)//2;B=b[y:y+h].astype(np.float32)
    P=lambda dy,dx:B[2+dy:h-2+dy,2+dx:W-2+dx]
    N=[(-1,0),(1,0),(0,-1),(0,1),(-1,-1),(-1,1),(1,-1),(1,1),(-2,0),(2,0),(0,-2),(0,2)]
    c=lambda v:v-v.mean(0)
    t=c(P(0,0));F=[c(P(*q)) for q in N];w=1/(4+np.abs(F[0]-F[1])+np.abs(F[2]-F[3]))
    X=np.stack([(f*w)[::2].ravel() for f in F],1);T=(t*w)[::2].ravel();G=X.T@X;k=np.linalg.solve(G+np.eye(12)*G.trace()*1e-7,X.T@T)
    r=(t-sum(a*f for a,f in zip(k,F)))/np.sqrt(1+(k**2).sum());h2,w2=r.shape[0]//16*16,r.shape[1]//16*16
    bl=lambda v:v[:h2,:w2].reshape(h2//16,16,w2//16,16).transpose(0,2,1,3).reshape(-1,256)
    m=bl(P(0,0)).mean(1);v=bl(r).var(1);o=np.argsort(m);pts=[]
    for g in np.array_split(o,24):
        q=np.percentile(v[g],25)
        if q>.05 and m[g].mean()>1:pts.append((m[g].mean(),q))
    if len(pts)<12:return float('nan') # mostly saturated or empty
    p=np.array(pts);return float(np.percentile(np.maximum(p[:,1]-1/12,.02)/p[:,0],25))
def table(mode,b,h):
    q,r=table0(mode,b,len(h)-1);n=h.sum();k=np.ones(7)/6;k[3]=0;nb=np.convolve(h.astype(float),k,'same')
    for x in np.flatnonzero((h>1e-4*n)&(h>5*nb)): # saturation and flag values keep a code of their own
        m=np.flatnonzero(q==q[x])
        if len(m)==1:continue
        up=m[m>x];dn=m[m<x]
        if len(dn):q[x:]+=1
        if len(up):q[x+1:]+=1
    v=np.arange(len(h));c=np.bincount(q);return q,(np.bincount(q,v)/c if mode[0]=='s' else np.array([v[q==i][len(v[q==i])//2] for i in range(len(c))]) if len(c)!=len(r) else r)
def table0(mode,b,top):
    a=0.
    v=np.arange(top+1)
    if mode[0]=='m':
        s=2*int(mode[1:])+1;q=(v+s//2)//s;return q,np.minimum(np.arange(q[-1]+1)*s,top)
    k=float(mode[1:]);st=np.maximum(k*np.sqrt(a+b*v),1.);e=np.concatenate([[0],np.cumsum(1/st[:-1])]);q=np.floor(e+.5+1e-9).astype(int);q-=q[0]
    n=np.bincount(q);return q,np.bincount(q,v)/np.maximum(n,1)
def bits(sg):
    """entropy of a rounded Gaussian of standard deviation sg"""
    from math import erf
    x=np.arange(-int(6*sg+3),int(6*sg+3)+2)-.5;c=np.array([.5*(1+erf(t/sg/2**.5)) for t in x]);p=np.diff(c);p=p[p>0];return float(-(p*np.log2(p)).sum())
def main():
    if sys.argv[1]=="cal":
        from concurrent.futures import ProcessPoolExecutor as E
        L=[]
        with E(3) as ex:
            for f in sys.argv[3:]:
                Z,H,W=split(f)[1];a=np.memmap(f,'<u2','r',shape=(Z,H,W));L.append(list(ex.map(noise,[np.array(b) for b in a])));print(os.path.basename(f),np.round(L[-1],4),flush=True)
        json.dump(np.nanmin(L,0).tolist(),open(sys.argv[2],"w"));print("model",np.round(np.nanmin(L,0),4));return
    if sys.argv[1]=="r":
        f,g=sys.argv[2:4];Z,H,W=split(f)[1];o=np.fromfile(f,'<u2').reshape(Z,H,W);T=np.load(f+".npz");a=np.stack([T[f"r{z}"][o[z]] for z in range(Z)]).astype('<f4');a.tofile(g)
        if len(sys.argv)>4: # compare with the original
            e=a-np.fromfile(sys.argv[4],'<u2').reshape(Z,H,W);print(os.path.basename(f),"restored: maxerr %.1f rms %.3f, tables %.5f bits/sample"%(np.abs(e).max(),np.sqrt((e.astype(float)**2).mean()),os.path.getsize(f+".npz")*8/o.size))
        return
    _,_,f,g,modes=sys.argv;n,(Z,H,W)=split(f);a=np.fromfile(f,'<u2').reshape(Z,H,W);name=os.path.basename(n);N=json.load(open(os.environ["NOISE"]))
    G=np.logspace(-1.5,3,120);LB=np.array([bits(t) for t in G]);fl=np.mean([np.interp(np.sqrt(B*b[::7,::7].astype(float)),G,LB).mean() for B,b in zip(N,a)])
    print(name,"noise-only floor %.3f bits"%fl,"sigma at median",np.round([np.sqrt(B*np.median(b)) for B,b in zip(N,a)],2),flush=True)
    for mode in modes.split(","):
        o=np.empty_like(a);T={};L=[]
        for z in range(Z):
            q,r=table(mode,N[z],np.bincount(a[z].ravel()));o[z]=q[a[z]];T[f"q{z}"]=q;T[f"r{z}"]=r.astype('f4')
            d=(r[o[z]]-a[z]).astype(np.float32);rel=d/np.sqrt(N[z]*np.maximum(a[z],1)).astype(np.float32);bm=rel[:H//16*16,:W//16*16].reshape(H//16,16,W//16,16).mean((1,3))
            L.append((np.abs(d).max(),(d.astype(float)**2).mean(),abs(d.mean(dtype=float)),(rel.astype(float)**2).mean(),np.sqrt((bm.astype(float)**2).mean())*16))
        out=g.replace("%s",mode);o.tofile(out);np.savez_compressed(out+".npz",**T)
        if os.path.exists(n+".sh"):shutil.copy(n+".sh",split(out)[0]+".sh")
        L=np.array(L);e=L[:,3].mean();print(name,mode,"maxerr %.1f rms %.3f bias %.4f err/noise %.3f noise +%.1f%% blockmean %.3f worst %.3f"%(L[:,0].max(),np.sqrt(L[:,1].mean()),L[:,2].max(),e**.5,100*((1+e)**.5-1),np.sqrt((L[:,4]**2).mean()),L[:,4].max()),flush=True)
if __name__=="__main__":main()
