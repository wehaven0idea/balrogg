# every scenario, 512x512 (10 m) / 256x256 (20 m) centre crops, decode checked
import sys,os,glob,subprocess,re,numpy as np,concurrent.futures as F
S=sys.argv[1]; only=sys.argv[2:] 
sc=sorted(os.path.basename(f)[:-4] for f in glob.glob(S+"/big/[A-Z]*.npz")); sc=[n for n in sc if not only or n in only]
cr=lambda a,m:a[...,(a.shape[-1]-m)//2:(a.shape[-1]+m)//2,(a.shape[-1]-m)//2:(a.shape[-1]+m)//2]
def run(tag,planes,skip,ccsds=False,**e):
    a=np.concatenate(planes).astype('<u2').copy();p=f"{S}/win/{tag}.raw";a.tofile(p);d="%dx%dx%d"%a.shape;q={k:str(v) for k,v in e.items()}
    if ccsds: r=min(float(subprocess.run([S+"/scripts/ccsds123",p,d,"x"],capture_output=True,text=True,env=dict(os.environ,**v)).stdout.split()[4]) for v in({},{"REORD":"1"}))
    else:
        o=subprocess.run([S+"/scripts/bandx",p,d,"x"],capture_output=True,text=True,env=dict(os.environ,SKIP=str(skip),CHECK="1",**q)).stdout; r=float(o.split()[2]); assert "RT_OK" in o,(tag,o)
    os.remove(p);return r
def job(j):
    n,k,res=j;z=np.load(f"{S}/big/{n}.npz");m=512 if res=='10' else 256;o=[3,2,1,0] if res=='10' else list(range(6));T=f"{n}_{k}_{res}"
    if k=='aux' or k=='auxC':
        a=np.load(f"{S}/big/aux_{n}.npz"); return j,run(T,[cr(a[x],256)[None] for x in('WVP','AOT','SCL')],0,k=='auxC')
    lvl=k[0]; g={'1':'l','2':'x'}[lvl]
    if g+res not in z: return j,float('nan')
    x=cr(z[g+res],m); xo=x[o]; mode=k[1:]
    if mode=='C': return j,run(T,[x],0,True)
    if mode=='A': return j,run(T,[xo],0)
    if mode in('X','XT','T'):
        ref=[]
        if 'X' in mode and res=='20':
            q=cr(z[g+'10'],512).astype(np.int64);ref.append(np.minimum(q[:,::2,::2]+q[:,1::2,::2]+q[:,::2,1::2]+q[:,1::2,1::2],65535))
        if 'T' in mode: ref+=[cr(p,m) for p in z['p'+res]]
        return j,run(T,ref+[xo],sum(len(r) for r in ref),MAXR=14,NB2=5) if ref else float('nan')
    if 'l'+res not in z: return j,float('nan')
    a=np.load(f"{S}/big/aux_{n}.npz");up=(lambda q:cr(q,256)) if res=='20' else (lambda q:cr(q,256).repeat(2,0).repeat(2,1))
    return j,run(T,[cr(z['l'+res],m)[o],up(a['WVP'])[None],up(a['AOT'])[None],xo],len(o)+2,SRC=1,NBX=0,BS=1)
js=[(n,k,r) for n in sc for k in('1C','1A','1X','1XT','2C','2A','2X','2XT','2G') for r in('10','20') if not(k[1:]=='X' and r=='10')]+[(n,k,'20') for n in sc for k in('aux','auxC')]
done={tuple(l.split()[:3]) for l in open(S+'/final2.txt')}; js=[j for j in js if j not in done]
with F.ThreadPoolExecutor(4) as ex, open(S+"/final2.txt","a") as f:
    for j,r in ex.map(job,js): print(*j,"%.4f"%r,file=f,flush=True)
print("done",len(js))
