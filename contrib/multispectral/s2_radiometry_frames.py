"""Same rounding on raw Sentinel-2 frames: size, added noise, block and column means."""
import sys,os,numpy as np,subprocess as sp
S,f=sys.argv[1:3] # S: folder holding fast/rawl, hw/rawz and rad/f/ ; f: s2_*_10 or s2_*_20 raw frame
n,d=os.path.basename(f)[:-4].rsplit("_",1);Z,H,W=map(int,d.split("x"));a=np.fromfile(f,'<u2').reshape(Z,H,W)
T={"10":[("B2",128*3.751,206),("B3",128*4.175,235),("B4",108*4.505,218),("B8",103*6.136,220.8)],"20":[("B5",74.5*5.188,243),("B6",68*4.853,220.6),("B7",67*4.516,227.1),("B8A",52.5*5.114,160.8)]}[n[-2:]]
def tab(var,k):
    v=np.arange(4096);st=np.maximum(k*np.sqrt(var),1.);e=np.concatenate([[0],np.cumsum(1/st[:-1])]);q=np.floor(e+.5+1e-9).astype(int);q-=q[0];return q,np.bincount(q,v)/np.maximum(np.bincount(q),1)
def size(x,t):
    g=f"{S}/rad/f/{n}.{t}_{d}.raw";x.astype('<u2').tofile(g);r=[]
    if os.path.exists(f[:-len(d)-5]+".sh"):open(f"{S}/rad/f/{n}.{t}.sh","wb").write(open(f[:-len(d)-5]+".sh","rb").read())
    for ex,i in((S+"/fast/rawl",2),(S+"/hw/rawz",1)):
        c=f"{S}/rad/f/{n}.{t}.c";o=sp.run([ex,"e",g,d,c],capture_output=True,text=True).stdout.split();k=sp.run([ex,"d",g,d,c],capture_output=True,text=True).stdout;r.append(o[i]+(" ok" if "RT_OK" in k else " FAIL"))
    return r
print(n,"lossless",size(a,"ll"),flush=True)
for k in(1,2):
    o=np.empty_like(a);res=[]
    for z,(b,cn,snr) in enumerate(T):
        s=cn/snr;al=min(.56,.8*s);be=(s*s-al*al)/cn;q,r=tab(al*al+be*np.maximum(np.arange(4096)-50.,0),k);o[z]=q[a[z]];x=a[z].astype(float);e=r[o[z]]-x;sg=np.maximum(x-50,1)
        ok=(x>60)&(x<4000);h,w=H//100*100,W//100*100;bl=lambda t:t[:h,:w].reshape(h//100,100,w//100,100).mean((1,3));B=np.abs(bl(e))/np.maximum(bl(x)-50,5)*100
        c=np.abs(e.mean(0))/np.maximum(x.mean(0)-50,5)*100;nv=al*al+be*np.maximum(x-50,0)
        res.append("%s mean %.4f%% 1ha.. blocks p99 %.3f%% columns max %.3f%% noise+ %.1f%% maxerr %.1f"%(b,abs(e[ok].mean())/sg[ok].mean()*100,np.percentile(B,99),c[20:-20].max(),100*(np.sqrt(1+(e**2/nv)[ok].mean())-1),np.abs(e).max()))
    print(n,k,"sigma",size(o,f"k{k}"),"\n   "+"\n   ".join(res),flush=True)
