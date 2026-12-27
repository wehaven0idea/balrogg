import subprocess as P,numpy as np,glob,os,sys
D=sys.argv[2]+"/"  # folder holding idcx and bpe, with a subfolder rd/
def run(c,**e): return P.run(c,capture_output=True,text=True,env={**os.environ,**{k:str(v) for k,v in e.items()}},timeout=100).stdout
def stock(a,n,args):
    t=0;s=0
    for z,b in enumerate(a):
        f=f"{D}rd/{n}.s{z}";b.tofile(f);run([D+"bpe","-e",f,"-o",f+".b","-w",str(b.shape[1]),"-h",str(b.shape[0]),"-b","14","-s","1024"]+args);run([D+"bpe","-d",f+".b","-o",f+".d"])
        t+=os.path.getsize(f+".b");s+=((np.fromfile(f+".d",'<u2').reshape(b.shape).astype(float)-b)**2).sum()
    return t*8/a.size,(s/a.size)**.5
f=sys.argv[1];n,d=os.path.basename(f)[:-4].rsplit("_",1);a=np.fromfile(f,'<u2').reshape(tuple(map(int,d.split("x"))))
A=[];B=[];C=[]
for st in range(0,7):
    o=run([D+"idcx","e",f,d,D+"rd/"+n+".xz"],STOP=st).split();r=run([D+"idcx","d",f,d,D+"rd/"+n+".xz"],STOP=st).split();A.append((float(o[2]),float(r[-1])))
    B.append(stock(a,n,["-t","1","-p",str(st)]))
for q in(1,2,3,4,5,6): C.append(stock(a,n,["-t","0","-p",str(q)]))
def at(C,e): # rate at given rmse, log interpolation
    C=sorted(((x,y) for x,y in C if y>0),key=lambda t:t[1]);y=np.log([c[1] for c in C]);return float(np.interp(np.log(e),y,[c[0] for c in C],left=np.nan,right=np.nan))
print(n);print("  new  ",*["%.3f@%.2f"%t for t in A]);print("  int  ",*["%.3f@%.2f"%t for t in B]);print("  float",*["%.3f@%.2f"%t for t in C])
for x,e in A[1:]: 
    i,fl=at(B,e),at(C,e);print("   rmse %.2f: new %.3f | std int %.3f float %.3f  -> %.1f%% vs best"%(e,x,i,fl,100*(x/np.nanmin([i,fl])-1)))
