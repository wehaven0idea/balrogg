import numpy as np,sys,os # noise power, diagonal against axial high frequencies, in the smoothest blocks; a wavelet coder cuts the diagonal first
for f in sys.argv[1:]:
    n,d=os.path.basename(f)[:-4].rsplit("_",1);Z,H,W=map(int,d.split("x"));a=np.memmap(f,'<u2','r',shape=(Z,H,W));o=[]
    for z in range(Z):
        b=np.array(a[z,H//2-256:H//2+256,64:64+(W-128)//32*32],float);b-=np.median(b-b.mean(1,keepdims=True),0);b=b.reshape(16,32,-1,32).transpose(0,2,1,3).reshape(-1,32,32)
        b=b[np.argsort(b.std((1,2)))[len(b)//50:len(b)//5]];w=np.hanning(32);p=(np.abs(np.fft.fft2((b-b.mean((1,2),keepdims=True))*w*w[:,None]))**2).mean(0);o.append(p[12:21,12:21].mean()/((p[12:21,3:6].mean()+p[3:6,12:21].mean())/2))
    print(n,"diagonal/axial",np.round(o,2))
