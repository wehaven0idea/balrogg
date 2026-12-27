// CCSDS 123.0-B lossless predictor + sample-adaptive coder: exact bit count.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <algorithm>
typedef long long i64; using namespace std;
int NZ,NY,NX; vector<uint16_t> I;
static inline i64 S(int z,int y,int x){return I[((size_t)z*NY+y)*NX+x];}
bool COL=false;int DD=16;
double run(int P,int Om,int vmax,int tl,bool full){
  const int D=DD,vmin=-1,Umax=18,g0=1,gs=6,K=5; const i64 smid=1ll<<(DD-1),smax=(1ll<<DD)-1; i64 bits=0;
  vector<vector<int>> dc(NZ,vector<int>(NX*(size_t)NY));
  for(int z=0;z<NZ;z++){int Pz=min(z,P),C=Pz+(full?3:0); vector<i64> W(C+1),U(C+1);
    i64 w=(7ll<<Om)/8; int o=full?3:0; for(int i=0;i<Pz;i++){W[o+i]=w;w/=8;}
    i64 G=1<<g0,Sg=((3ll*(1<<(K+6))-49)*G)>>7;
    for(int y=0;y<NY;y++)for(int x=0;x<NX;x++){ i64 t=(i64)y*NX+x,s=S(z,y,x),sg=0,sd;
      if(t){ if(COL)sg=y?4*S(z,y-1,x):4*S(z,y,x-1); else if(!y)sg=4*S(z,y,x-1); else if(!x)sg=2*(S(z,y-1,x)+(NX>1?S(z,y-1,x+1):0)); else if(x==NX-1)sg=S(z,y,x-1)+S(z,y-1,x-1)+2*S(z,y-1,x); else sg=S(z,y,x-1)+S(z,y-1,x-1)+S(z,y-1,x)+S(z,y-1,x+1);
        dc[z][t]=4*s-sg;
        if(full){ if(!y)U[0]=U[1]=U[2]=0; else {U[0]=4*S(z,y-1,x)-sg;U[1]=x?4*S(z,y,x-1)-sg:U[0];U[2]=x?4*S(z,y-1,x-1)-sg:U[0];}}
        for(int i=0;i<Pz;i++)U[o+i]=dc[z-1-i][t];
        i64 dh=0;for(int i=0;i<C;i++)dh+=W[i]*U[i];
        i64 h=dh+((sg-4*smid)*(1ll<<Om))+(smid<<(Om+2))+(1ll<<(Om+1)); h=max<i64>(0,min(h,(smax<<(Om+2))+(1ll<<(Om+1)))); sd=h>>(Om+1);
      } else sd=(z&&P)?2*S(z-1,y,x):2*smid;
      i64 sh=sd>>1,dl=s-sh,th=min(sh,smax-sh),a=llabs(dl),m; if(a>th)m=a+th; else {i64 q=(sd&1)?-dl:dl; m=(q>=0)?2*a:2*a-1;}
      if(t){ i64 e=2*s-sd; int rho=max<i64>(vmin,min<i64>(vmax,vmin+((t-NX)>>tl)))+D-Om; int sn=e>=0?1:-1;
        for(int i=0;i<C;i++){i64 v=sn*U[i],q; if(rho>=0)q=((v>>rho)+1)>>1; else q=((v<<-rho)+1)>>1; W[i]=max(-(1ll<<(Om+2)),min(W[i]+q,(1ll<<(Om+2))-1));}
        i64 r=Sg+((49*G)>>7);int k=0;while(k<D-2&&(G<<(k+1))<=r)k++; i64 u=m>>k; bits+=u<Umax?u+1+k:Umax+D;
        if(G<(1<<gs)-1){Sg+=m;G++;}else{Sg=(Sg+m+1)>>1;G=(G+1)>>1;}
      } else bits+=D;
    }}
  return (double)bits/((double)NZ*NY*NX);}
int main(int c,char**v){sscanf(v[2],"%dx%dx%d",&NZ,&NY,&NX);I.resize((size_t)NZ*NY*NX);FILE*f=fopen(v[1],"rb");if(fread(I.data(),2,I.size(),f)!=I.size())return 1;
  int mx=0;for(auto q:I)mx=max<int>(mx,q);DD=mx<4096?12:mx<16384?14:16;double b=99;char bs[99]="";double z0=99;
  for(int col=0;col<2;col++){COL=col;for(int full=0;full<2;full++)for(int P:{0,1,3})for(int vm:{1,3,5}){ if(!full&&!P)continue; double r=run(P,DD==12?17:DD==14?18:19,vm,6,full);if(!P)z0=min(z0,r);if(r<b){b=r;sprintf(bs,"%s,%s,P%d,vmax%d",col?"col":"neigh",full?"full":"reduced",P,vm);}}}
  printf("%s D%d ccsds_best %.4f %s | best with no other band %.4f\n",v[3],DD,b,bs,z0);}
