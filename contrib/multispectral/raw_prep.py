# raw crops (no resampling) + integer band shifts, chained between neighbouring bands
import numpy as np,sys,glob,os
S=sys.argv[1]
def shift(a,b,m=1):
    n=min(a.shape[0],a.shape[1],1024);y=(a.shape[0]-n)//2;x=(a.shape[1]-n)//2;a,b=(q[y:y+n,x:x+n].astype(float) for q in(a,b));a,b=(np.diff(np.diff(q,axis=0)[:,:-1],axis=1)[:, :] if 0 else q-q.mean(0,keepdims=1) for q in(a,b));w=np.hanning(n);W=np.outer(w,w);A,B=np.fft.fft2(a*W),np.fft.fft2(b*W);C=A*np.conj(B);C/=abs(C)**.7+1e-9;c=np.fft.ifft2(C).real;k=np.unravel_index(c.argmax(),c.shape);return tuple(int((v+n//2)%n-n//2) for v in k),c.max()/c.std()
def al(a,b,guess=None):  # b[y+dy,x+dx] ~ a[y,x]
    best=None
    for y0 in (0,.5,1):
        n=1024 if min(a.shape)>=1100 else 512; Y=int((a.shape[0]-n)*y0);X=(a.shape[1]-n)//2
        s,q=shift(a[Y:Y+n,X:X+n],b[Y:Y+n,X:X+n]); s=(-s[0],-s[1]); best=max(best or (0,),(q,s))
    return best
for f in sorted(glob.glob(S+"/raw/*.npy")):
    n=os.path.basename(f)[:-4];a=np.load(f,mmap_mode='r');a=a[...,0] if a.ndim==4 else a
    if a.shape[0]<4: continue
    H=min(a.shape[1],3072);a=np.array(a[:,(a.shape[1]-H)//2:(a.shape[1]-H)//2+H]);W=min(a.shape[2],2560);a=a[:,:,(a.shape[2]-W)//2:(a.shape[2]-W)//2+W]
    if n.startswith("s2"): a=a[:,16:-16];
    Z=len(a);sh=[(0,0)];q=[0]
    for z in range(1,Z):  # try each earlier band, keep the sharpest match
        c=max((al(a[p],a[z]),p) for p in range(max(0,z-3),z));(k,s),p=c;sh.append((sh[p][0]+s[0],sh[p][1]+s[1]) if k>25 else (0,0));q.append(k)
    a.astype('<u2').tofile(f"{S}/rawc/{n}_{Z}x{a.shape[1]}x{a.shape[2]}.raw");open(f"{S}/rawc/{n}.sh","w").write("\n".join("%d %d"%s for s in sh));print(n,a.shape,sh,["%.0f"%v for v in q],"max",a.max(),flush=True)
