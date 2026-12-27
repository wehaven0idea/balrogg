import sys,numpy as np
R={}
for l in open(sys.argv[1]+"/final2.txt"): n,k,r,v=l.split();R[n,k,r]=float(v)
sc=sorted({k[0] for k in R}); dev=("EG_NILEDELTA_2025-06-06","VN_TRAMCHIM_2025-02-28")
g=lambda n,k,r:R.get((n,k,r),np.nan)
tot=lambda n,k,k20=None:(4*g(n,k,'10')+1.5*g(n,k20 or k,'20'))/5.5
C=[("L1 CCSDS",lambda n:tot(n,'1C')),("L1 alone",lambda n:tot(n,'1A')),("L1 +xres",lambda n:tot(n,'1A','1X')),("L1 +xres+time",lambda n:tot(n,'1XT')),("L2 CCSDS",lambda n:tot(n,'2C')),("L2 alone",lambda n:tot(n,'2A')),("L2 +xres",lambda n:tot(n,'2A','2X')),("L2 +x+time",lambda n:tot(n,'2XT')),("L2|L1",lambda n:tot(n,'2G')),("aux",lambda n:g(n,'aux','20')),("auxCCSDS",lambda n:g(n,'auxC','20'))]
print("%-26s"%"scene (10+20 m weighted)",*("%13s"%c for c,_ in C),"| L1C+L2A pair CCSDS -> best, saving (incl. aux)")
A=[]
for n in sc:
    v=[f(n) for _,f in C]; a=5.5*(v[0]+v[4])+.75*v[10]; b=5.5*(np.nanmin([v[2],v[3]])+v[8])+.75*v[9]; c=5.5*(v[1]+v[5])+.75*v[9]
    A.append((n,v,a,b,c)); print("%-26s"%(n+("*" if n in dev else "")),*("%13.3f"%x for x in v),"| %.1f -> %.1f  %.1f%%  (separately %.1f%%)"%(a,b,100*(1-b/a),100*(1-c/a)))
for lab,f in(("HELD-OUT with L1C",lambda n:n not in dev and "NAKURU" not in n),("all with L1C",lambda n:"NAKURU" not in n),("HELD-OUT L2 only",lambda n:n not in dev)):
    q=[x for x in A if f(x[0])];v=np.mean([x[1] for x in q],0);a,b,c=(np.mean([x[i] for x in q]) for i in(2,3,4));print("%-26s"%lab,*("%13.3f"%x for x in v),"| %.1f -> %.1f %.1f%% (separately %.1f%%)"%(a,b,100*(1-b/a),100*(1-c/a)))
