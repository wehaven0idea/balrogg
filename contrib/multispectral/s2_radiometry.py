"""Effect of nearq-style rounding on Sentinel-2 SNR at Lref and on bias, from ESA requirements, measured SNR and product gains."""
import sys,numpy as np
from math import erf
B="B1 B2 B3 B4 B5 B6 B7 B8 B8A B9 B10 B11 B12".split()
L=[129,128,128,108,74.5,68,67,103,52.5,9,6,4,1.5];R=[129,154,168,142,117,89,105,174,72,114,50,100,100]
G=[4.109,3.751,4.175,4.505,5.188,4.853,4.516,6.136,5.114,8.492,54.86,35.15,106.13]
# measured SNR: B1-B5 from the March 2023 L1C data quality report, the rest from a 2016 ESA table
M=dict(B1=1367,B2=206,B3=235,B4=218,B5=243,B6=220.6,B7=227.1,B8=220.8,B8A=160.8,B9=228.9,B10=389.9,B11=159.2,B12=217.4)
P=50;top=4095;v=np.arange(top+1)
cdf=np.vectorize(lambda t:.5*(1+erf(t/2**.5)))
def steps(var,k):
    st=np.maximum(k*np.sqrt(var),1.);e=np.concatenate([[0],np.cumsum(1/st[:-1])]);q=np.floor(e+.5+1e-9).astype(int);q-=q[0];r=np.bincount(q,v)/np.maximum(np.bincount(q),1);return r[q]
def ev(cn,sig,r): # exact expectation over noise and 12-bit ADC at one radiance
    a=np.arange(max(0,int(cn+P-7*sig-3)),min(top,int(cn+P+7*sig+3))+1);c=cdf((np.append(a-.5,a[-1]+.5)-cn-P)/sig);p=np.diff(c);p/=p.sum()
    m0=(p*a).sum();m1=(p*r[a]).sum();return m0,((p*(a-m0)**2).sum())**.5,m1,((p*(r[a]-m1)**2).sum())**.5
print("band CNref sigma | SNR req, lossless, layer1(1s), coarse(2s) | bias at any radiance, % of signal: 1s, 2s | same if noise model is 2x too high (1s)")
for b,l,q,g in zip(B,L,R,G):
    cn=l*g;src="meas" if b in M else "REQ";snr=M.get(b,q);sg=cn/snr;al=min(.56,.8*sg);be=(sg*sg-al*al)/cn
    var=lambda x:al*al+be*np.maximum(x-P,0)
    o=[]
    for k in(1,2,None):
        r=steps(var(v)*(4 if k is None else 1),k or 1);s=ev(cn,sg,r);bi=[]
        for c in np.concatenate([np.linspace(.1*cn,2*cn,150)]):
            z=ev(c,(al*al+be*c)**.5,r);bi.append(abs(z[2]-z[0])/c*100)
        o.append((cn/ev(cn,sg,v.astype(float))[1],cn/s[3],max(bi)))
    print("%-4s %6.0f %5.2f %s| %5d %6.0f %6.0f %6.0f | %.4f%% %.4f%% | SNR %.0f bias %.3f%%"%(b,cn,sg,src,q,o[0][0],o[0][1],o[1][1],o[0][2],o[1][2],o[2][1],o[2][2]))
