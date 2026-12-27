# compares own codecs with the published per-window lossless rates (JSON only)
import sys,json,glob,subprocess,os,numpy as np,concurrent.futures as F
S=sys.argv[1];lim=int(sys.argv[2])
P=glob.glob(S+"/zen/x/*/results/confirmatory/")[0]
pub={r['id']:r for r in json.load(open(P+"conf_fresh.json"))};sa={r['id']:r for r in json.load(open(P+"conf_sa.json"))}
def job(a):
    i,st=a; f,w=i.rsplit('_w',1); r,c=int(w[0]),int(w[1]); z=np.load(f"{S}/bench/{f}.npz")
    n,k=(512,'x10') if st=='set10' else (256,'x20'); x=z[k][:,r*n:(r+1)*n,c*n:(c+1)*n]
    p=f"{S}/win/{i}_{st}.raw"; x.astype('<u2').tofile(p); d="x".join(map(str,x.shape))
    run=lambda b,**e:subprocess.run([S+"/scripts/"+b,p,d,i],capture_output=True,text=True,env=dict(os.environ,**e)).stdout
    m=float(run("ccsds123",K3="1")); t=min(float(run("ccsds123").split()[4]),float(run("ccsds123",REORD="1").split()[4])); b=run("bandx",CHECK="1"); os.remove(p)
    return i,st,pub[i][st]['LOSSLESS']['rate'],sa[i][st]['LOSSLESS'],m,t,float(b.split()[2]),'RT_OK' in b
js=[(i,st) for i in pub for st in ('set10','set20') if st in pub[i]][:lim]
with F.ThreadPoolExecutor(4) as ex, open(S+"/pub.txt","w") as f:
    for r in ex.map(job,js): print(*r,file=f,flush=True)
