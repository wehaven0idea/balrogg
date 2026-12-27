import numpy as np,sys,glob,os;S=sys.argv[1]
for f in sorted(glob.glob(S+"/rawc/*.raw")):
    n,d=os.path.basename(f)[:-4].rsplit("_",1);Z,H,W=map(int,d.split("x"));a=np.fromfile(f,'<u2').reshape(Z,H,W);s=np.loadtxt(f"{S}/rawc/{n}.sh",dtype=int)
    y0,x0=-s.min(0);y1,x1=s.max(0);b=np.stack([a[z][y0+s[z,0]:H-y1+s[z,0],x0+s[z,1]:W-x1+s[z,1]] for z in range(Z)]);b.tofile(f"{S}/rawal/{n}_{Z}x{b.shape[1]}x{b.shape[2]}.raw")
