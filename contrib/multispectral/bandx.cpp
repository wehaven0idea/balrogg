// bandx: lossless multispectral codec prototype.
// Per-pixel 2-D recursive weighted least squares over spatial + inter-band
// regressors, several experts, whole distributions mixed by a logistic mixer.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <vector>
#include <algorithm>
#include <chrono>
using namespace std; typedef uint32_t u32; typedef uint16_t u16; typedef uint64_t u64;
#define AL alignas(64)
static float opt(const char*n,float d){const char*s=getenv(n);return s?atof(s):d;}
struct RC{ // carryless binary range coder, 16-bit probabilities
  vector<uint8_t> o; const uint8_t*in=0,*end=0; u32 lo=0,hi=~0u,x=0; bool dec=false;
  void start(const uint8_t*p,size_t n){dec=true;in=p;end=p+n;for(int i=0;i<4;i++)x=x<<8|get();}
  uint8_t get(){return in<end?*in++:0;}
  int code(int b,u32 p1){u32 m=lo+(u32)(((u64)(hi-lo)*p1)>>16); if(dec)b=x<=m; if(b)hi=m;else lo=m+1;
    while(!((lo^hi)>>24)){if(dec)x=x<<8|get();else o.push_back(hi>>24);lo<<=8;hi=hi<<8|255;}return b;}
  void flush(){for(int i=0;i<4;i++){o.push_back(lo>>24);lo<<=8;}}
};
const int PAD=4,NMAX=72;
struct Plane{int W,H,st;vector<float>d;Plane(int h,int w,float v=0):W(w),H(h),st(w+2*PAD),d((size_t)(h+2*PAD)*(w+2*PAD),v){}
  float*at(int y,int x){return &d[(size_t)(y+PAD)*st+x+PAD];}};
struct LS{ // 2-D exponentially windowed normal equations
  int n,m,W;float lh,lv;vector<float>V,Sm;AL float L[NMAX*(NMAX+3)/2+16],O[NMAX*(NMAX+3)/2+16];float w[NMAX];float ridge;
  void init(int n_,int W_,float lh_,float lv_,float r){n=n_;W=W_;lh=lh_;lv=lv_;ridge=r;m=((n+1)*(n+2)/2+7)&~7;V.assign((size_t)m*W+16,0);Sm=V;memset(L,0,sizeof L);memset(w,0,sizeof w);}
  void row(){ // two-sided horizontal smoothing of the column statistics
    memset(L,0,sizeof L);AL float a[NMAX*(NMAX+3)/2+16]={0};
    for(int x=0;x<W;x++){float*v=&V[(size_t)x*m],*s=&Sm[(size_t)x*m];for(int i=0;i<m;i++){a[i]=a[i]*lh+v[i];s[i]=a[i];}}
    memset(a,0,sizeof a);
    for(int x=W-1;x>=0;x--){float*v=&V[(size_t)x*m],*s=&Sm[(size_t)x*m];for(int i=0;i<m;i++){a[i]*=lh;s[i]+=a[i];a[i]+=v[i];}}}
  // u[0..n-1] regressors, u[n] target; layout: row i holds entries (i,0..i)
  void solve(int x){const float*s=&Sm[(size_t)x*m];AL float A[NMAX+1][NMAX+8];int k=0;
    for(int i=0;i<=n;i++)for(int j=0;j<=i;j++,k++)A[i][j]=s[k]+L[k];
    float tr=0;for(int i=0;i<n;i++)tr+=A[i][i]; float rg=ridge*tr/n+1e-6f; 
    // Cholesky, row oriented on the upper triangle via transposed copy
    AL float U[NMAX+1][NMAX+8];for(int i=0;i<=n;i++)for(int j=i;j<=n;j++)U[i][j]=A[j][i];
    float id[NMAX];
    for(int i=0;i<n;i++){float p=U[i][i]+rg+1e-5f*0;float q=p>rg*0.5f?1/sqrtf(p):0;id[i]=q;for(int j=i;j<=n;j++)U[i][j]*=q;
      for(int k2=i+1;k2<n;k2++){float f=U[i][k2];float*a=U[k2],*b=U[i];
#pragma GCC ivdep
        for(int j=k2;j<=n;j++)a[j]-=f*b[j];}}
    for(int i=n-1;i>=0;i--){float t=U[i][n];for(int j=i+1;j<n;j++)t-=U[i][j]*w[j];w[i]=t*id[i];}
  }
  float pred(const float*u){float t=0;for(int i=0;i<n;i++)t+=w[i]*u[i];return t;}
  void upd(int x,const float*u,float wt){int k=0;for(int i=0;i<=n;i++){float f=u[i]*wt;for(int j=0;j<=i;j++)O[k++]=f*u[j];}for(;k<m;k++)O[k]=0;
    float*v=&V[(size_t)x*m];for(int i=0;i<m;i++){L[i]=(L[i]+O[i])*lh;v[i]=v[i]*lv+O[i];}}
};
const int GMAX=20; const int NG=4;
struct LSD{ // 2-D exponentially windowed normal equations
  int n,m,W;double lh,lv;vector<double>V,Sm;AL double L[GMAX*(GMAX+3)/2+16],O[GMAX*(GMAX+3)/2+16];double w[GMAX];double ridge;
  void init(int n_,int W_,double lh_,double lv_,double r){n=n_;W=W_;lh=lh_;lv=lv_;ridge=r;m=((n+1)*(n+2)/2+7)&~7;V.assign((size_t)m*W+16,0);Sm=V;memset(L,0,sizeof L);memset(w,0,sizeof w);}
  void row(){ // two-sided horizontal smoothing of the column statistics
    memset(L,0,sizeof L);AL double a[GMAX*(GMAX+3)/2+16]={0};
    for(int x=0;x<W;x++){double*v=&V[(size_t)x*m],*s=&Sm[(size_t)x*m];for(int i=0;i<m;i++){a[i]=a[i]*lh+v[i];s[i]=a[i];}}
    memset(a,0,sizeof a);
    for(int x=W-1;x>=0;x--){double*v=&V[(size_t)x*m],*s=&Sm[(size_t)x*m];for(int i=0;i<m;i++){a[i]*=lh;s[i]+=a[i];a[i]+=v[i];}}}
  // u[0..n-1] regressors, u[n] target; layout: row i holds entries (i,0..i)
  void solve(int x){const double*s=&Sm[(size_t)x*m];AL double A[GMAX+1][GMAX+8];int k=0;
    for(int i=0;i<=n;i++)for(int j=0;j<=i;j++,k++)A[i][j]=s[k]+L[k];
    double tr=0;for(int i=0;i<n;i++)tr+=A[i][i]; double rg=ridge*tr/n+1e-9; 
    // Cholesky, row oriented on the upper triangle via transposed copy
    AL double U[GMAX+1][GMAX+8];for(int i=0;i<=n;i++)for(int j=i;j<=n;j++)U[i][j]=A[j][i];
    double id[GMAX];
    for(int i=0;i<n;i++){double p=U[i][i]+rg+0;double q=p>rg*0.5?1/sqrt(p):0;id[i]=q;for(int j=i;j<=n;j++)U[i][j]*=q;
      for(int k2=i+1;k2<n;k2++){double f=U[i][k2];double*a=U[k2],*b=U[i];
#pragma GCC ivdep
        for(int j=k2;j<=n;j++)a[j]-=f*b[j];}}
    for(int i=n-1;i>=0;i--){double t=U[i][n];for(int j=i+1;j<n;j++)t-=U[i][j]*w[j];w[i]=t*id[i];}
  }
  double pred(const double*u){double t=0;for(int i=0;i<n;i++)t+=w[i]*u[i];return t;}
  void upd(int x,const double*u,double wt){int k=0;for(int i=0;i<=n;i++){double f=u[i]*wt;for(int j=0;j<=i;j++)O[k++]=f*u[j];}for(;k<m;k++)O[k]=0;
    double*v=&V[(size_t)x*m];for(int i=0;i<m;i++){L[i]=(L[i]+O[i])*lh;v[i]=v[i]*lv+O[i];}}
};
static inline float cdfL(float z){return 1.f/(1.f+expf(-z));}
const int NE=12; // LS experts
const int NI=40; const int NC2=32,NSB2=8; /* inputs from NC2 on: value-comb experts */ // mixer inputs
const int CW=1024;
struct Comb{ // how often each exact value occurs, relative to its neighbourhood
  vector<float> h; float inc=1,gr; float cum[CW+1]; int lo0=0,n=64;
  void init(float n){h.assign(65536+64,0.f);gr=1+1/n;}
  void add(int v){h[v+16]+=inc;inc*=gr;if(inc>1e12f){for(auto&q:h)q*=1e-12f;inc=1;}}
  float m_,i_; 
  float F(int t){float z=(t-.5f-m_)*i_;return 1.f/(1.f+expf(-min(20.f,max(-20.f,z))));}
  void prep(float mu,float isc,float a){ m_=mu;i_=isc;static const float WM=opt("WM",12); n=64;while(n<CW&&n*isc<WM)n*=2;lo0=min(65536-n,max(0,(int)lrintf(mu)-n/2));const float*p=&h[lo0+16];float s=0,al=a*inc;AL float w[CW],f[CW],ps[CW+20];
    for(int i=-8;i<=8;i++)s+=p[i];
    for(int i=0;i<n;i++){w[i]=(p[i]+al)/(s*(1/17.f)+al);s=max(s+p[i+9]-p[i-8],0.f);}
    for(int i=0;i<n;i++){float z=fabsf((lo0+i-mu)*isc),e=expf(-min(z,30.f));f[i]=isc*e/((1+e)*(1+e));}
    float u=0,vv=0;for(int i=0;i<n;i++){u+=f[i];vv+=f[i]*w[i];} float in=max(F(lo0+n)-F(lo0),1e-9f)/max(vv,1e-12f);
    cum[0]=F(lo0);for(int i=0;i<n;i++)cum[i+1]=cum[i]+(w[i]*f[i]*in)+1e-9f;}
  float G(int t){return t<=lo0?(t<=0?0.f:F(t)):t>=lo0+n?(t>=65536?cum[n]+1-F(lo0+n):cum[n]+F(t)-F(lo0+n)):cum[t-lo0];}
  float st(int lo,int t,int hi){float g=G(t),a=max(g-G(lo),0.f),b=max(G(hi)-g,0.f);return min(9.f,max(-9.f,logf((a+1e-7f)/(b+1e-7f))));}
};
struct Codec{
  int Z,H,W; vector<Plane> P,E,Q; int sp_=-1,wv=-1,ao=-1; vector<int> pr; RC rc; bool dec; double bits=0;
  Codec(int z,int h,int w,bool d):Z(z),H(h),W(w),dec(d){}
  void band(int b,const vector<int>&refs,float mid,vector<u16>*src,vector<u16>*dst){
    static const float LH0=opt("LH0",.98),LH1=opt("LH1",.93),LH2=opt("LH2",.8),LH3=opt("LH3",.95),RG=opt("RG",3e-6),MR=opt("MR",.0015),BP=opt("BP",1.5);
    static const int NS0=opt("NSP",10),NB2=opt("NB2",3);
    Plane&C=P[b],&R=E[b]; int nr=refs.size(),nb=min(nr,NB2);
    static const int cy[]={0,-1,-1,-1,0,-2,-2,-2,-1,-1,-2,-2},cx[]={-1,0,-1,1,-2,0,-1,1,-2,2,-2,2};
    static const int gy[]={-1,0,0,1,-1,-1,1,1},gx[]={0,-1,1,0,-1,1,-1,1};
    int st=C.st; int n0=NS0+nr+8*nb; int n2=4+min(nr,4)+(nb?4:0);
    LS ls[NE]; ls[0].init(n0,W,LH0,LH0,RG);ls[1].init(n0,W,LH1,LH1,RG*3);ls[2].init(n2,W,LH2,LH2,RG*10);ls[3].init(NS0,W,LH3,LH3,RG*3);
    static const float LH4=opt("LH4",.996),LH5=opt("LH5",.75),LHS=opt("LHS",.97),RS=opt("RS",1e-3),CD=opt("CD",.9995); static const int OFF=opt("OFF",0);
    ls[4].init(n0,W,LH4,LH4,RG);ls[5].init(n2,W,LH5,LH5,RG*30);ls[7].init(6+1,W,LHS,LHS,RS);
    const int NC=15; static const float G0=opt("G0",.985),G1=opt("G1",.95),G2=opt("G2",.88),G3=opt("G3",.8),GR=opt("GR",1e-8),FL=opt("FL",.03);
    int np=min<int>(pr.size(),3); static const int NBX=opt("NBX",3); static const float BS=opt("BS",1); vector<vector<float>> bx;
    if(sp_>=0){static const float K[]={opt("K1",50),opt("K2",20),opt("K3",100)}; // half-widths of source moving averages (known to the decoder)
      vector<double> I((size_t)(H+1)*(W+1),0.); for(int y=0;y<H;y++){double t=0;for(int x=0;x<W;x++){t+=*P[sp_].at(y,x);I[(size_t)(y+1)*(W+1)+x+1]=I[(size_t)y*(W+1)+x+1]+t;}}
      for(int q=0;q<NBX;q++){int R=max(1,(int)(K[q]*BS)); vector<float> m((size_t)H*W); for(int y=0;y<H;y++)for(int x=0;x<W;x++){int a=max(0,y-R),b2=min(H,y+R+1),c2=max(0,x-R),d=min(W,x+R+1);
        m[(size_t)y*W+x]=(I[(size_t)b2*(W+1)+d]-I[(size_t)a*(W+1)+d]-I[(size_t)b2*(W+1)+c2]+I[(size_t)a*(W+1)+c2])/((double)(b2-a)*(d-c2));} bx.push_back(move(m));}}
    const int nB=bx.size(),nG=8+nB+np; LSD gs[NG]; if(sp_>=0){gs[0].init(nG,W,G0,G0,GR);gs[1].init(nG,W,G1,G1,GR);gs[2].init(nG,W,G2,G2,GR*10);gs[3].init(nG,W,G3,G3,GR*100);} const float fl=sp_>=0?FL:.15f;
    Comb cb[4]; static const float CN=opt("CN",20000),CF=opt("CF",3000),CA=opt("CA",.1); cb[0].init(1e7f);cb[1].init(CN);cb[2].init(CF);cb[3].init(1e7f);
    vector<float> mw3((size_t)8*NSB2*NI,0.f);
    vector<LS> cl(NC); for(auto&q:cl)q.init(n0,1,1,1,RG); vector<int> cn(NC,0);
    vector<Plane> Ee(NE+1,Plane(H,W,8)); // abs errors per expert, and blend
    // scale model: log s = th . f
    const int NF=8; float th[NF]={0}; th[1]=.7f;th[2]=.3f; float thg[NF];for(auto&g:thg)g=1e-2f;
    // mixer sets
    const int ND=64,NSB=12; vector<float> mw((size_t)ND*NSB*NI,0.f),mw2((size_t)ND*NI*8,0.f); for(size_t i=0;i<mw.size();i++)mw[i]=i%NI<NC2?1.f/NC2*1.2f:0; for(size_t i=0;i<mw2.size();i++)mw2[i]=i%NI<NC2?1.f/NC2*1.2f:0;
    const int NA=33; vector<float> ap((size_t)ND*NSB*NA); for(size_t i=0;i<ap.size();i++)ap[i]=cdfL(((int)(i%NA)-16)*.5f);
    for(int y=0;y<H;y++){ C.at(y,-1)[0]=C.at(y-1,0)[0]; for(int i=2;i<=PAD;i++)*C.at(y,-i)=*C.at(y-1,0);
      for(int e=0;e<8;e++)if(e!=6)ls[e].row(); if(sp_>=0)for(auto&q:gs)q.row();
      for(int x=0;x<W;x++){ float*c=C.at(y,x); AL float u[NMAX+8],u2[NMAX+8],u3[NMAX+8],u7[NMAX+8]; float loc=0;
        float mc=.25f*(c[-1]+c[-st]+c[-st-1]+c[-st+1]); int k=0;
        for(int i=0;i<NS0;i++)u[k++]=c[cy[i]*st+cx[i]]-mc;
        int k2=0;for(int i=0;i<4;i++)u2[k2++]=u[i];
        for(int r=0;r<nr;r++){float*q=P[refs[r]].at(y,x);float mr=.25f*(q[-1]+q[-st]+q[-st-1]+q[-st+1]);u[k++]=q[0]-mr;if(r<4)u2[k2++]=q[0]-mr;
          if(r<nb)for(int i=0;i<8;i++)u[k++]=q[gy[i]*st+gx[i]]-mr; if(r==0)for(int i=0;i<4;i++)u2[k2++]=q[gy[i]*st+gx[i]]-mr;}
        memcpy(u3,u,sizeof(float)*NS0);
        AL double ug[GMAX+8]={0}; double my=0; if(sp_>=0){static const int ry[]={0,0,-1,-1,-1,-1,-1,-2,-2,-2,-2,-2},rx[]={-1,-2,-2,-1,0,1,2,-2,-1,0,1,2};
          float*X=P[sp_].at(y,x),*V=P[wv].at(y,x),*A=P[ao].at(y,x); double mx=0,mv=0,ma=0; for(int i=0;i<12;i++){int o=ry[i]*st+rx[i];my+=c[o];mx+=X[o];mv+=V[o];ma+=A[o];}my/=12;mx/=12;mv/=12;ma/=12;
          double dx=(X[0]-mx)*.02,x1=(X[0]-1500)*.001,dv=(V[0]-mv)*.01,da=(A[0]-ma)*.2,v1=(V[0]-2000)*.001;
          double nb8=0;for(int i=0;i<8;i++)nb8+=X[gy[i]*st+gx[i]];
          ug[0]=dx;ug[1]=1;ug[2]=dx*v1;ug[3]=dv;ug[4]=dv*x1;ug[5]=da;ug[6]=da*x1;ug[7]=(nb8/8-mx)*.02; for(int q=0;q<nB;q++){double t=0;for(int i=0;i<12;i++)t+=bx[q][(size_t)max(0,y+ry[i])*W+min(W-1,max(0,x+rx[i]))];ug[8+q]=(bx[q][(size_t)y*W+x]-t/12)*.2;}
          for(int i=0;i<np;i++)ug[8+nB+i]=min(200.f,max(-200.f,Q[pr[i]].at(y,x)[0]))*.1;}
        int cls=0; {float sd=0; if(nr){float*q=P[refs[0]].at(y,x);float mr=.25f*(q[-1]+q[-st]+q[-st-1]+q[-st+1]);
          sd=(fabsf(q[-1]-mr)+fabsf(q[-st]-mr)+fabsf(q[-st-1]-mr)+fabsf(q[-st+1]-mr))*.25f+1; float g=(q[0]-mr)/sd; loc=(fabsf(q[1]-q[0])+fabsf(q[st]-q[0]))/sd; cls=(g<-1.5f?0:g<-.5f?1:g<.5f?2:g<1.5f?3:4)*3+(loc<1?0:loc<2.5f?1:2);} }
        float*us[NE]={u,u,u2,u3,u,u2,u,u7,0,0,0,0}; float mu[NE+1],se[NE+1]; float ws=0,ms=0;
        for(int ei=0;ei<NE;ei++){int e=ei<7?ei:ei<11?ei+1:7; float p;
          if(e>=8){if(sp_<0)p=ms/ws;else{gs[e-8].solve(x);double t=my;for(int i=0;i<nG;i++)t+=gs[e-8].w[i]*ug[i];p=t;}} else if(e==6){LS&k=cl[cls]; if((cn[cls]&31)==0||cn[cls]<256)k.solve(0); p=k.pred(u)+mc;}
          else if(e==7){float b=ms/ws; for(int i=0;i<7;i++)u7[i]=mu[i]-b; if(sp_>=0)for(int i=0;i<4;i++)u7[i]=mu[8+i]-b; ls[7].solve(x); p=ls[7].pred(u7)+b; mu[NE]=b;}
          else {ls[e].solve(x);p=ls[e].pred(us[e])+mc;}
          if(OFF>>e&1)p=ms>0?ms/ws:mc; p=min(65535.f,max(0.f,p)); if(!(p==p))p=mc; mu[e]=p;
          float*q=Ee[e].at(y,x);se[e]=(2*(q[-1]+q[-st])+q[-st-1]+q[-st+1]+q[-2]+q[-2*st]+.5f*(q[-st+2]+q[-st-2]))*(1/9.f)+fl;
          float iv=powf(se[e],-2*BP*2); if(e==3)iv*=.3f; ws+=iv;ms+=iv*p;}
        float bl=mu[NE]; mu[NE]=ms/ws;
        // scale features
        float*q=Ee[NE].at(y,x); float near=(q[-1]+q[-st]+.5f*(q[-st-1]+q[-st+1]))*(1/3.f)+fl,wide=(q[-1]+q[-st]+q[-st-1]+q[-st+1]+q[-2]+q[-3]+q[-2*st]+q[-2*st-1]+q[-2*st+1]+q[-st-2]+q[-st+2]+q[-3*st])*(1/12.f)+fl;
        float f[NF]={1,logf(near),logf(wide),0,0,0,0,0};
        for(int r=0;r<min(nr,2);r++){float*g=E[refs[r]].at(y,x);float ce=g[0]+.3f,nn=(g[-1]+g[1]+g[-st]+g[st]+g[-st-1]+g[-st+1]+g[st-1]+g[st+1])*.125f+.3f;
          float ca=(g[-1]+g[-st]+g[-st-1]+g[-st+1])*.25f+.3f; f[3+2*r]=logf(ce/ca)*.5f;f[4+2*r]=logf(nn/ca);}
        float sp=0;for(int e=0;e<3;e++)sp+=fabsf(mu[sp_>=0?e+8:e]-mu[NE]); f[7]=logf((sp+fl)/wide)*.5f;
        float ls_=0;for(int i=0;i<NF;i++)ls_+=th[i]*f[i]; ls_=min(10.f,max(sp_>=0?-3.5f:-2.f,ls_)); float s=expf(ls_); // mean abs err
        float sl=s*.72f; // logistic scale from MAE (MAE = 2 ln2 s)
        // experts for the mixer: centre, inverse scale
        AL float em[NI],is[NI];int kd[NI];
        float sr=1/sl; for(int i=0;i<NC2;i++){em[i]=mu[NE];is[i]=sr;}
        is[1]=sr*1.5f;is[2]=sr*.6f; em[3]=mu[0];em[4]=mu[1];em[5]=mu[2];em[6]=mu[3];is[6]=1/(se[3]*.72f);
        is[7]=1/(.72f*wide);is[8]=1/(.72f*near);
        // shifted copies let the mixer learn bias and curvature
        em[9]+=.5f*sl;em[10]-=.5f*sl; is[11]=sr*2.5f; is[12]=1/(se[0]*.72f);em[12]=mu[0]; is[13]=1/(se[1]*.72f);em[13]=mu[1]; is[14]=1/(se[2]*.72f);em[14]=mu[2]; em[15]=mc;is[15]=1/(se[3]*2.f);
        for(int j=0;j<4;j++){em[16+j]=mu[4+j];is[16+j]=1/(se[4+j]*.72f);em[20+j]=mu[4+j];}
        for(int j=0;j<4;j++){em[24+j]=em[28+j]=mu[8+j];is[24+j]=1/(se[8+j]*.72f);is[28+j]=sp_>=0?1/(se[8+j]*.4f):sr;}
        AL float Fl[NI],Fh[NI]; for(int i=0;i<NC2;i++){Fl[i]=0;Fh[i]=1;} bool cbr=false;
        int lo=0,hi=65536; float pl=0,ph=1; int node=1,sb=min(NSB-1,max(0,(int)(ls_*1.5f+(sp_>=0?5:1)))); int rs=min(7,max(0,(int)((f[1]-f[2])*3+4)));
        int v=dec?0:(*src)[(size_t)y*W+x];
        while(hi-lo>1){ float pm=.5f*(pl+ph),lg=logf(pm/(1-pm)); int t=(int)ceilf(mu[NE]+sl*lg); // split value: is v<t
          if(ph-pl<1e-5f)t=(lo+hi)>>1; t=min(hi-1,max(lo+1,t));
          AL float Fm[NI],si[NI]; float tt=t-.5f;
          for(int i=0;i<NC2;i++){float z=(tt-em[i])*is[i];z=min(20.f,max(-20.f,z));Fm[i]=1.f/(1.f+expf(-z));}
          for(int i=0;i<NC2;i++){float a=max(Fm[i]-Fl[i],0.f)+1e-7f,bb=max(Fh[i]-Fm[i],0.f)+1e-7f;si[i]=min(7.f,max(-7.f,logf(a/bb)));}
          int wb=0; for(int i=NC2;i<NI;i++)si[i]=0;
          { if(!cbr){cbr=true; for(int i=0;i<3;i++)cb[i].prep(mu[NE],sr,CA); cb[3].h.swap(cb[1].h);cb[3].inc=cb[1].inc;int be=sp_>=0?9:1;cb[3].prep(mu[be],1/(se[be]*.72f),CA);cb[3].h.swap(cb[1].h);}
            for(int i=0;i<4;i++)si[NC2+i]=cb[i].st(lo,t,hi); wb=hi-lo>64?0:1+min(6,(int)log2f(hi-lo-1.f)); }
          float*w3=&mw3[((size_t)wb*NSB2+min(NSB2-1,sb))*NI];
          int nd=min(node,ND-1); float*w1=&mw[((size_t)nd*NSB+sb)*NI],*w2=&mw2[((size_t)nd*8+rs)*NI]; float d=0;
          for(int i=0;i<NI;i++)d+=(w1[i]+w2[i])*si[i]; d*=.5f; for(int i=0;i<NI;i++)d+=w3[i]*si[i]; d=min(11.f,max(-11.f,d)); float pr=cdfL(d);
          float ax=(min(7.99f,max(-7.99f,d))+8)*2;int ai=(int)ax;float af=ax-ai;float*aq=&ap[((size_t)nd*NSB+sb)*NA+ai]; float pa=aq[0]*(1-af)+aq[1]*af;
          float pf=.6f*pr+.4f*pa; u32 pi=(u32)(pf*65536.f);pi=min(65535u-16,max(16u,pi));
          int bit=rc.code(v<t,pi); bits-=log2(bit?pi/65536.:1-pi/65536.);
          float er=(bit-pr)*MR; for(int i=0;i<NI;i++){w1[i]+=er*si[i];w2[i]+=er*si[i];w3[i]+=er*si[i]*.5f;}
          aq[0]+=(bit-aq[0])*(1-af)*.01f;aq[1]+=(bit-aq[1])*af*.01f;
          if(bit){hi=t;ph=pm;memcpy(Fh,Fm,sizeof Fh);}else{lo=t;pl=pm;memcpy(Fl,Fm,sizeof Fl);} node=node<ND?node*2+bit:node; if(node>=ND)node=ND-1;
        }
        v=lo; if(v>0)for(int i=0;i<3;i++)cb[i].add(v); if(dst)(*dst)[(size_t)y*W+x]=v; c[0]=v;
        float ae=fabsf(v-mu[NE]); *Ee[NE].at(y,x)=ae; R.at(y,x)[0]=ae; for(int e=0;e<NE;e++)*Ee[e].at(y,x)=fabsf(v-mu[e]);
        // Laplace-likelihood gradient for the log-scale: d/dl (l + ae/s)
        float g=1-min((ae+(sp_>=0?.02f:.1f))/s,6.f);for(int i=0;i<NF;i++){thg[i]+=(g*f[i])*(g*f[i]);} float lr=.0015f; for(int i=0;i<NF;i++)th[i]-=lr*g*f[i]/(1+f[i]*f[i]*.2f);
        float wt=1/(s*s+.5f); u[n0]=v-mc;u2[n2]=v-mc;u3[NS0]=v-mc; u7[7]=v-bl;
        if(sp_>=0){ug[nG]=v-my;double wd=1/(s*s+.02);for(auto&q:gs)q.upd(x,ug,wd);} Q[b].at(y,x)[0]=v-mu[NE];
        for(int e=0;e<8;e++){ if(e==6){LS&k=cl[cls];k.upd(0,u,wt);for(int i=0;i<k.m;i++){k.V[i]=0;k.L[i]*=CD;}cn[cls]++;} else ls[e].upd(x,us[e],wt);}
      }
      for(int i=0;i<PAD;i++){*C.at(y,W+i)=*C.at(y,W-1);*R.at(y,W+i)=*R.at(y,W-1);for(auto&q:Ee)*q.at(y,W+i)=*q.at(y,W-1);}
      for(auto&q:Ee)for(int i=1;i<=PAD;i++){*q.at(y,-i)=*q.at(y,0);}
      for(int i=1;i<=PAD;i++){*R.at(y,-i)=*R.at(y,0);*C.at(y,-i)=*C.at(y,0);}
    }
    for(int i=0;i<PAD;i++){memcpy(&C.d[(size_t)(H+PAD+i)*st],&C.d[(size_t)(H+PAD-1)*st],4*st);memcpy(&R.d[(size_t)(H+PAD+i)*st],&R.d[(size_t)(H+PAD-1)*st],4*st);}
  }
};
int main(int c,char**v){ // bx raw ZxHxW name [order] [check]
  int Z,H0,W0;sscanf(v[2],"%dx%dx%d",&Z,&H0,&W0); int H=H0,W=W0,cr=opt("CROP",0); if(cr){H=min(H,cr);W=min(W,cr);}
  FILE*f=fopen(v[1],"rb");vector<u16>all((size_t)Z*H0*W0);if(fread(all.data(),2,all.size(),f)!=all.size())return 1;fclose(f);
  vector<vector<u16>> im(Z,vector<u16>((size_t)H*W));for(int z=0;z<Z;z++)for(int y=0;y<H;y++)for(int x=0;x<W;x++)im[z][(size_t)y*W+x]=all[((size_t)z*H0+y)*W0+x];
  const int SKIP=opt("SKIP",0); vector<int> ord; if(c>4&&strchr(v[4],',')){for(char*p=strtok(v[4],",");p;p=strtok(0,","))ord.push_back(atoi(p));}else if(SKIP)for(int i=0;i<Z;i++)ord.push_back(i); else if(Z==4)ord={3,2,1,0}; else if(Z==8)ord={4,3,2,1,0,5,6,7}; else for(int i=0;i<Z;i++)ord.push_back(i);
  // reference choice: correlation of horizontal+vertical second differences (transmitted)
  vector<vector<int>> refs(Z); const int NOREF=opt("NOREF",0); const size_t MAXR=opt("MAXR",7); vector<float> mid(Z);
  vector<vector<double>> cc(Z,vector<double>(Z)); for(int a=0;a<Z;a++)for(int b=0;b<=a;b++){double q=0;for(int y=1;y<H;y++)for(int x=1;x<W;x++){size_t i=(size_t)y*W+x;double da=2.*im[a][i]-im[a][i-1]-im[a][i-W],db=2.*im[b][i]-im[b][i-1]-im[b][i-W];q+=da*db;}cc[a][b]=cc[b][a]=q;}
  for(int i=0;i<Z;i++){int b=ord[i];refs[b]=vector<int>(ord.begin(),ord.begin()+i);sort(refs[b].begin(),refs[b].end(),[&](int p,int q){return fabs(cc[b][p])/sqrt(cc[p][p]+1)>fabs(cc[b][q])/sqrt(cc[q][q]+1);});if(refs[b].size()>MAXR)refs[b].resize(MAXR);mid[b]=im[b][0];if(NOREF)refs[b].clear();}
  auto T=chrono::steady_clock::now(); auto run=[&](Codec&k,bool d,vector<vector<u16>>*out){for(int z=0;z<Z;z++){k.P.emplace_back(H,W,mid[z]);k.E.emplace_back(H,W,8);k.Q.emplace_back(H,W,0);}
    for(int b:ord){double b0=k.bits; if(b<SKIP){ // plane the decoder already has
      Plane&q=k.P[b];for(int y=-PAD;y<H+PAD;y++)for(int x=-PAD;x<W+PAD;x++)*q.at(y,x)=im[b][(size_t)min(H-1,max(0,y))*W+min(W-1,max(0,x))]; if(out)(*out)[b]=im[b]; continue;}static const int SRC=opt("SRC",0); if(SRC){k.sp_=b-SKIP;k.wv=SKIP-2;k.ao=SKIP-1;auto&q=refs[b];q.erase(remove_if(q.begin(),q.end(),[&](int i){return i==k.wv||i==k.ao;}),q.end());}
      if(b0==b0){} k.band(b,refs[b],mid[b],d?0:&im[b],out?&(*out)[b]:0);if(getenv("VB"))fprintf(stderr,"  band %d %.4f\n",b,(k.bits-b0)/((double)H*W)); k.pr.insert(k.pr.begin(),b);}};
  Codec e(Z,H,W,false);run(e,false,0);e.rc.flush(); double te=chrono::duration<double>(chrono::steady_clock::now()-T).count();
  size_t hdr=8+Z*2+Z*(Z+1)/2; const char*ok="-";
  if(getenv("CHECK")){Codec d(Z,H,W,true);d.rc.start(e.rc.o.data(),e.rc.o.size());vector<vector<u16>>o(Z,vector<u16>((size_t)H*W));run(d,true,&o);ok=o==im?"RT_OK":"RT_FAIL";}
  printf("%s bx %.4f  %.1fs %s\n",v[3],(e.rc.o.size()+hdr)*8./((double)(Z-SKIP)*H*W),te,ok);}
