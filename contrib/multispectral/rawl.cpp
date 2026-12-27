// rawl: light, fast lossless codec for raw push-broom frames. Integer pixel path, no feedback in the encoder.
// Build: g++ -O3 -march=native -mprefer-vector-width=512 -fwrapv -fopenmp-simd rawl.cpp -o rawl
// Use:   rawl e NAME_ZxHxW.raw ZxHxW out | rawl d NAME_ZxHxW.raw ZxHxW in   (d decodes and compares; NAME.sh holds "dy dx" per band)
// Env:   default = predict from one other band; K=0 = bands alone; K=0 PREV=1 BL=16 = streaming (previous strip's parameters)
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <ctime>
#include <vector>
#include <string>
#include <algorithm>
#ifdef __AVX512BW__
#include <immintrin.h>
#endif
using namespace std; typedef int32_t i32; typedef uint32_t u32; typedef uint64_t u64; typedef uint16_t u16; typedef int16_t i16; typedef uint8_t u8;
static int opt(const char*n,int d){const char*s=getenv(n);return s?atoi(s):d;}
static inline int cl(int v,int a,int b){return v<a?a:v>b?b:v;}
#define R __restrict
enum{F=3,WB=7,NO=5,NR=6,NF=NO+NR,PADN=16,SY=64,NC=128,NS=20,PB=14,LN=16};
static int TX,TY,BL,SUBY,SUBX,CO,PREV,DD;
// ---- static tables: NS scales, 2 shapes, 4 sub-sample phases, 64 symbols (63 = escape)
struct ES{u32 rcp;u16 f,c;u32 xm;u8 sh;}; static ES EST[NS*2*4][SY]; static u16 CD[NS*2*4][SY+8];
static u8 SL[NS*8][64];alignas(64) static i32 FR[NS*8*64],RCP[NS*8*64];static double scl(int s){return .14*pow(2.,s/4.);} // mean absolute error in DN; scale s>=NS reuses the last octave with raw low bits
static void tables(){for(int s=0;s<NS;s++)for(int g=0;g<2;g++)for(int ph=0;ph<4;ph++){double m=scl(s),mu=(ph+.5)/4-.0625;auto cdf=[&](double x){x=(x-mu+.5)/m;return g?.5*erfc(-x*.7979/sqrt(2.)):1/(1+exp(-x*1.386));};
  int f[SY],t=0,b=0;for(int i=0;i<SY-1;i++){double p=cdf(i-31)-cdf(i-32);if(p<2e-6)p=0;f[i]=p>0?max(1,(int)lrint(p*((1<<PB)-4))):0;}f[SY-1]=3;for(int i=0;i<SY;i++){t+=f[i];if(f[i]>f[b])b=i;}f[b]+=(1<<PB)-t;
  int id=(s*2+g)*4+ph,c=0;for(int i=0;i<SY;i++){CD[id][i]=c;ES&e=EST[id][i];e.f=f[i];e.c=c;e.xm=(u32)f[i]<<17;int h=0;while((u32)f[i]>(1u<<h))h++;if(f[i]<2){e.rcp=~0u;e.sh=0;}else{e.rcp=(u32)(((1ull<<(h+31))+f[i]-1)/f[i]);e.sh=h-1;}FR[id*64+i]=f[i]|(i32)((u32)c<<16);RCP[id*64+i]=(i32)e.rcp;c+=f[i];}for(int i=SY;i<SY+8;i++)CD[id][i]=65535;for(int q=0,i=0;q<64;q++){while(i<SY-1&&CD[id][i]+f[i]<=(q<<8))i++;SL[id][q]=i;}}}
static int STX,STY;static float LC[126][64];
static inline int bin(int e){if(e<16)return e;int l=31-__builtin_clz(e);return min(63,16+(l-4)*4+((e>>(l-2))&3));}
static double binv(int b){if(b<16)return (b+.25)/8;int l=(b-16)/4+4;return (1<<l)*(1+((b-16)%4+.5)/4)/8.;}
static void costs(){for(int q=0;q<63;q++)for(int g=0;g<2;g++)for(int b=0;b<64;b++){double m=scl(q),e=binv(b),w=.5,c=0;for(int sg=-1;sg<=1;sg+=2){auto F2=[&](double x){return g?.5*erfc(-x*.7979/sqrt(2.)/m):1/(1+exp(-x/m*1.386));};double p=F2(sg*e+w)-F2(sg*e-w);p=max(p,1e-9);c+=.5*min(-log2(p),30.);}LC[q*2+g][b]=c;}}
struct BW{vector<u8>b;size_t n=0;u64 a=0;int k=0;void put(u32 v,int c){a|=(u64)v<<k;k+=c;while(k>=8){if(n+16>b.size())b.resize(b.size()*2+4096);b[n++]=(u8)a;a>>=8;k-=8;}}void flush(){if(k>0){int c=k;put(0,8-c);}}};
struct BR{const u8*p;u64 a=0;int k=0;u32 get(int c){while(k<c){a|=(u64)*p++<<k;k+=8;}u32 v=a&((1ull<<c)-1);a>>=c;k-=c;return v;}};
struct Band{vector<u16>v;vector<i16>e;}; // samples and absolute errors (1/8 DN), row stride W
struct Line{vector<i32>b;i32*p;void init(int W){b.assign(W+2*PADN,0);p=b.data()+PADN;}};
struct Co{int W;vector<i32>c,r;vector<i32>zz; // detector steps, 1/8 DN << 6
  Line up,u2,cur,r0,rm,rp,ea,ew,E0,Em,Ep;vector<i32>f[NF],base,part;
  void init(int w){W=w;c.assign(W+2*PADN,0);r=c;for(Line*l:{&up,&u2,&cur,&r0,&rm,&rp,&ea,&ew,&E0,&Em,&Ep})l->init(W);for(auto&q:f)q.assign(W+PADN,0);base.assign(W+PADN,0);part=base;}};
static void load(Line&l,const u16*s,int W,int sh){i32*R d=l.p;if(!s){for(int i=-PADN;i<W+PADN;i++)d[i]=1<<(DD-3+sh);return;}for(int i=0;i<W;i++)d[i]=(i32)s[i]<<sh;for(int i=1;i<=PADN;i++){d[-i]=d[0];d[W-1+i]=d[W-1];}}
static void loadx(Line&l,const u16*s,int W,int dx){i32*R d=l.p;int a=max(0,-dx),b=min(W,W-dx);for(int i=a;i<b;i++)d[i]=(i32)s[i+dx]<<F;for(int i=-PADN;i<a;i++)d[i]=(i32)s[0]<<F;for(int i=b;i<W+PADN;i++)d[i]=(i32)s[W-1]<<F;}
static void loade(Line&l,const i16*s,int W,int dx){i32*R d=l.p;int a=max(0,-dx),b=min(W,W-dx);for(int i=a;i<b;i++)d[i]=s[i+dx];for(int i=-PADN;i<a;i++)d[i]=s[0];for(int i=b;i<W+PADN;i++)d[i]=s[W-1];}
// features not depending on the current line; those that do are finished by the caller
static void feats(Co&k,bool ref,int a,int b){const i32*R u=k.up.p,*R w=k.cur.p,*R n2=k.u2.p,*R c=k.c.data()+PADN;i32*R f0=k.f[0].data(),*R f1=k.f[1].data(),*R f2=k.f[2].data(),*R f3=k.f[3].data(),*R f4=k.f[4].data();i32*R bs=k.base.data();
  for(int x=a;x<b;x++){i32 d0=(c[x]+32)>>6,d1=(c[x+1]+32)>>6,N=u[x],W=w[x-1]+d0;bs[x]=(N+W)>>1;f0[x]=N-W;f1[x]=u[x+1]-d1-N;f2[x]=u[x-1]+d0-N;f3[x]=n2[x]-N;f4[x]=w[x-2]+((c[x-1]+32)>>6)-w[x-1];}
  if(ref){const i32*R r0=k.r0.p,*R rm=k.rm.p,*R rp=k.rp.p,*R q=k.r.data()+PADN;i32*R g0=k.f[5].data(),*R g1=k.f[6].data(),*R g2=k.f[7].data(),*R g3=k.f[8].data(),*R g4=k.f[9].data(),*R g5=k.f[10].data();
    for(int x=a;x<b;x++){i32 e0=(q[x]+32)>>6,e1=(q[x+1]+32)>>6,C=r0[x],N=rm[x],W=r0[x-1]+e0;g0[x]=C-((N+W)>>1);g1[x]=N-W;g2[x]=r0[x+1]-e1-C;g3[x]=rp[x]-C;g4[x]=rm[x+1]-e1-N;g5[x]=rm[x-1]+e0-N;}}}
// features and prediction in one pass (encoder: the whole current line is known)
static __attribute__((noinline)) void kern(const Co&k,bool ref,const i32*w,int a,int b,i32*R P,int mx){const i32*R u=k.up.p,*R cu=k.cur.p,*R n2=k.u2.p,*R c=k.c.data()+PADN;const i32 w0=w[0],w1=w[1],w2=w[2],w3=w[3],w4=w[4];
  if(!ref){for(int x=a;x<b;x++){i32 d0=(c[x]+32)>>6,d1=(c[x+1]+32)>>6,N=u[x],W=cu[x-1]+d0;i32 s=(N-W)*w0+(u[x+1]-d1-N)*w1+(u[x-1]+d0-N)*w2+(n2[x]-N)*w3+(cu[x-2]+((c[x-1]+32)>>6)-cu[x-1])*w4;s=((N+W)>>1)+((s+64)>>WB);s=s<0?0:s;P[x]=s>mx?mx:s;}return;}
  const i32*R r0=k.r0.p,*R rm=k.rm.p,*R rp=k.rp.p,*R q=k.r.data()+PADN;const i32 v0=w[5],v1=w[6],v2=w[7],v3=w[8],v4=w[9],v5=w[10];
  for(int x=a;x<b;x++){i32 d0=(c[x]+32)>>6,d1=(c[x+1]+32)>>6,N=u[x],W=cu[x-1]+d0;i32 s=(N-W)*w0+(u[x+1]-d1-N)*w1+(u[x-1]+d0-N)*w2+(n2[x]-N)*w3+(cu[x-2]+((c[x-1]+32)>>6)-cu[x-1])*w4;
    i32 e0=(q[x]+32)>>6,e1=(q[x+1]+32)>>6,C=r0[x],M=rm[x],L=r0[x-1]+e0;s+=(C-((M+L)>>1))*v0+(M-L)*v1+(r0[x+1]-e1-C)*v2+(rp[x]-C)*v3+(rm[x+1]-e1-M)*v4+(rm[x-1]+e0-M)*v5;
    s=((N+W)>>1)+((s+64)>>WB);s=s<0?0:s;P[x]=s>mx?mx:s;}}
static inline i32 lev(i32 a){float f=(float)(a+4);i32 b;memcpy(&b,&f,4);b=(b>>22)-((127+2)<<1);return b>31?31:b;} // half-octave level
static inline i32 rel(i32 a,i32 g){return (4*a>=g)+(4*a>=3*g)+(2*a>=3*g);}
typedef i32 __attribute__((may_alias)) ali32;
static __attribute__((noinline)) void errline(const i32*R c,const i32*R p,i32*R er,i16*R eo,i16*R ro,u8*R fo,int W){
  for(int x=0;x<W;x++){i32 e=c[x]-p[x];i32 g=e>>31;e=(e^g)-g;e=e>16383?16383:e;er[x]=e;eo[x]=(i16)e;ro[x]=(i16)((c[x]-(p[x]&~7))>>F);}
  for(int x=0;x<W;x++)fo[x]=(u8)((p[x]&7)>>1);}
static __attribute__((noinline)) void ctxline(const i32*R a,const i32*R r,const i32*R er,u8*R o,i32*R tmp,int W){float*f=(float*)tmp;const ali32*t=tmp;
  for(int x=0;x<W;x++)((float __attribute__((may_alias))*)f)[x]=(float)(a[x]+3*er[x-1]+er[x-2]+4);
  for(int x=0;x<W;x++){i32 b=(t[x]>>22)-258;b=b>31?31:b;o[x]=(u8)(b+r[x]);}}
static void solve(double*A,double*b,int n,i32*out){double tr=0;for(int i=0;i<n;i++)tr+=A[i*n+i];for(int i=0;i<n;i++)A[i*n+i]+=A[i*n+i]*.01+tr*1e-3/n+1e-6;double L[NF*NF],y[NF];
  for(int i=0;i<n;i++)for(int j=0;j<=i;j++){double t=A[i*n+j];for(int k=0;k<j;k++)t-=L[i*n+k]*L[j*n+k];L[i*n+j]=i==j?sqrt(max(t,1e-12)):t/L[j*n+j];}
  for(int i=0;i<n;i++){double t=b[i];for(int k=0;k<i;k++)t-=L[i*n+k]*y[k];y[i]=t/L[i*n+i];}for(int i=n-1;i>=0;i--){double t=y[i];for(int k=i+1;k<n;k++)t-=L[k*n+i]*y[k];y[i]=t/L[i*n+i];}
  for(int i=0;i<n;i++)out[i]=cl((int)lrint(y[i]*(1<<WB)),-255,255);}
struct Codec{int Z,H,W;vector<Band>B;vector<int>sy,sx,ord;BW side,raw;vector<u16>rs;size_t rn=0;vector<u8>meta;double t[5]={0};
  static double now(){timespec s;clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&s);return s.tv_sec+s.tv_nsec*1e-9;}
  BR bs,br;const u16*rp;bool dec;
  void refl(Co&k,const Band&b,int y,int dy,int dx,bool first){auto L=[&](int yy){return b.v.data()+(size_t)cl(yy,0,H-1)*W;};auto E=[&](int yy){return b.e.data()+(size_t)cl(yy,0,H-1)*W;};
    if(first){loadx(k.rm,L(y+dy-1),W,dx);loadx(k.r0,L(y+dy),W,dx);loade(k.Em,E(y+dy-1),W,dx);loade(k.E0,E(y+dy),W,dx);}else{swap(k.rm,k.r0);swap(k.r0,k.rp);swap(k.Em,k.E0);swap(k.E0,k.Ep);}
    loadx(k.rp,L(y+dy+1),W,dx);loade(k.Ep,E(y+dy+1),W,dx);}
  static void upd(vector<i32>&c,const Line&l,int W){i32*R d=c.data()+PADN;const i32*R v=l.p;const int s=CO;for(int x=1;x<W;x++)d[x]+=(((v[x]-v[x-1])<<6)-d[x])>>s;}
  void run(int zi){int z=ord[zi];bool ref=zi>0&&opt("K",1);int q=ref?ord[zi-1]:0,dy=ref?sy[q]-sy[z]:0,dx=ref?sx[q]-sx[z]:0,n=ref?NF:NO,NT=(W+TX/2)/TX;if(NT<1)NT=1;
    Band&b=B[z];if(dec)b.v.assign((size_t)H*W,0);b.e.assign((size_t)H*W,0);Co k;k.init(W);const int mx=((1<<DD)-1)<<F;
    vector<i32>w(NT*n,0),wp(NT*n,0);u8 tab[NC],tu[NC];for(int c=0;c<NC;c++)tab[c]=tu[c]=(u8)cl(((c&31)*2-4)*2,0,124);vector<i32>P(W+PADN);vector<u8>ctx((size_t)TY*W),ph((size_t)TY*W);vector<i16>rr((size_t)TY*W);vector<i32>lw(NT*n,0);
    auto te=[&](int t){return t==NT-1?W:(t+1)*TX;};
    static vector<float>fx[NF+1];for(auto&f:fx)f.resize(W);
    if(!dec){swap(rs,rs);}
    for(int y0=0;y0<H;y0+=TY){int y1=min(H,y0+TY);double T0=now();
      if(!dec){ // weights: least squares on a sparse grid of this strip (PREV: of the strip before)
        int ya=PREV?max(0,y0-TY):y0,yb=PREV?y0:y1; if(yb>ya){vector<double>A(NT*n*n,0),bb(NT*n,0);
        for(int y=ya+SUBY/2;y<yb;y+=SUBY){if(!y)continue;const u16*V=b.v.data();load(k.up,V+(size_t)(y-1)*W,W,F);load(k.u2,V+(size_t)max(0,y-2)*W,W,F);load(k.cur,V+(size_t)y*W,W,F);if(ref)refl(k,B[q],y,dy,dx,true);feats(k,ref,0,W);
          const int M=W/SUBX;const i32*u=k.up.p,*c=k.cur.p,*bs=k.base.data();float*R tg=fx[NF].data();static vector<float>gw;gw.resize(W);float*R g=gw.data();const int off=(y/SUBY)%SUBX;
          for(int i=0;i<M;i++){int x=i*SUBX+off;float l=16.f+abs(k.f[0][x])+abs(k.f[1][x])+abs(k.f[2][x]);g[i]=1/l;tg[i]=(c[x]-bs[x])*g[i];}(void)u;
          for(int j=0;j<n;j++){float*R o=fx[j].data();const i32*R f=k.f[j].data()+off;for(int i=0;i<M;i++)o[i]=f[i*SUBX]*g[i];}
          for(int t=0;t<NT;t++){int a=t*TX/SUBX,e=min(M,te(t)/SUBX);for(int i=0;i<n;i++){const float*R p=fx[i].data();for(int j=0;j<=i;j++){const float*R r=fx[j].data();float s=0;
#pragma omp simd reduction(+:s)
for(int x=a;x<e;x++)s+=p[x]*r[x];
A[(t*n+i)*n+j]+=s;}float s=0;
#pragma omp simd reduction(+:s)
for(int x=a;x<e;x++)s+=p[x]*tg[x];
bb[t*n+i]+=s;}}}
        for(int t=0;t<NT;t++){double A2[NF*NF];memcpy(A2,&A[t*n*n],n*n*8);solve(A2,&bb[t*n],n,&w[t*n]);}
        }else for(int t=0;t<NT;t++)for(int i=0;i<n;i++)w[t*n+i]=i==5?96:0;
        for(int v:w)side.put(v+256,9);
      }else for(i32&v:w)v=(int)bs.get(9)-256;
      double T1=now();t[0]+=T1-T0;
      auto open=[&](int y){const u16*V=b.v.data();if(y==y0&&(!dec||!y)||y<=1){load(k.up,y?V+(size_t)(y-1)*W:0,W,F);load(k.u2,y>1?V+(size_t)(y-2)*W:y?V:0,W,F);}else{swap(k.u2,k.up);swap(k.up,k.cur);for(int i=1;i<=PADN;i++){k.up.p[-i]=k.up.p[0];k.up.p[W-1+i]=k.up.p[W-1];}}
        if(ref)refl(k,B[q],y,dy,dx,y==y0);};
      const i16*EE=b.e.data();
      // part of the context known before the line
      auto cpart=[&](int y,i32*R a,i32*R rr){const i16*R e1=EE+(size_t)max(0,y-1)*W;static vector<i32>pe;pe.resize(W+2);i32*R p=pe.data()+1;if(y)for(int x=0;x<W;x++)p[x]=e1[x];else for(int x=0;x<W;x++)p[x]=64;p[-1]=p[0];p[W]=p[W-1];for(int x=0;x<W;x++)a[x]=2*p[x]+p[x+1]+p[x-1];
        if(ref){const i32*R E0=k.E0.p,*R Em=k.Em.p,*R Ep=k.Ep.p;for(int x=0;x<W;x++)rr[x]=rel(2*E0[x]+E0[x+1]+Ep[x]+16,2*Em[x]+E0[x-1]+Em[x+1]+16)*32;}else memset(rr,0,W*4);};
      static vector<i32>ca,cr;ca.resize(W);cr.resize(W);
      if(!dec){
        for(int y=y0;y<y1;y++){open(y);load(k.cur,b.v.data()+(size_t)y*W,W,F);k.cur.p[-1]=k.cur.p[-2]=k.up.p[0];
          for(int t=0;t<NT;t++)kern(k,ref,&w[t*n],t*TX,te(t),P.data(),mx);
          size_t o=(size_t)(y-y0)*W;errline(k.cur.p,P.data(),k.ea.p,b.e.data()+(size_t)y*W,&rr[o],&ph[o],W);k.ea.p[-1]=k.ea.p[-2]=64;
          cpart(y,ca.data(),cr.data());ctxline(ca.data(),cr.data(),k.ea.p,ctx.data()+o,k.ew.p,W);
          upd(k.c,k.cur,W);if(ref)upd(k.r,k.r0,W);}
        double T2=now();t[1]+=T2-T1;
        // scale per context, from this strip
        // histogram of error size per context, then the table with the smallest coded size
        if(PREV)memcpy(tu,tab,NC);static u32 hh[NC][64];memset(hh,0,sizeof hh);for(int y=y0;y<y1;y+=STY){const u8*o=ctx.data()+(size_t)(y-y0)*W;const i16*e=b.e.data()+(size_t)y*W;for(int x=(y/STY)%STX;x<W;x+=STX)hh[o[x]][bin(e[x])]++;}
        for(int c=0;c<NC;c++){int s=tab[c];double m=0,cn=0;for(int i=0;i<64;i++)cn+=hh[c][i];if(cn>4){double acc=0;int md=0;for(;md<63&&(acc+=hh[c][md])<cn/2;md++);
            int s0=cl((int)lrint(4*log2(max(binv(md)/.75,.05)/.14)),0,62);float hf[64];for(int i=0;i<64;i++)hf[i]=(float)hh[c][i];double best=1e30;for(int q=max(0,s0-5);q<=min(62,s0+7);q++)for(int g=0;g<2;g++){float l=0;const float*R lc=LC[q*2+g];
#pragma omp simd reduction(+:l)
for(int i=0;i<64;i++)l+=hf[i]*lc[i];
if(l<best)best=l,s=q*2+g;}}(void)m;
          if(s!=tab[c]){side.put(1,1);side.put(s,7);tab[c]=s;}else side.put(0,1);}
        if(PREV)swap(tab,tu);double T3=now();t[2]+=T3-T2;
        // rANS, blocks of BL lines, written backwards
        for(int yb=y0;yb<y1;yb+=BL){int ye=min(y1,yb+BL);size_t N=(size_t)(ye-yb)*W;static vector<u16>sym;sym.resize(N+64);
          static i32 T2[NC*4+16];static u8 kt[NC];int anyk=0;for(int c=0;c<NC;c++){int s=tab[c]>>1,g=tab[c]&1,kk=0;while(s>=NS){s-=4;kk++;}kt[c]=kk;anyk|=kk;for(int p=0;p<4;p++)T2[c*4+p]=(((s*2+g)*4+(kk?max(0,3-kk):p))<<6)|kk<<16|(kk?1<<(kk-1):0)<<20;}
          const u8*co=ctx.data()+(size_t)(yb-y0)*W,*fo=ph.data()+(size_t)(yb-y0)*W;const i16*ro=rr.data()+(size_t)(yb-y0)*W;const u16*vo=b.v.data()+(size_t)yb*W;u16*so=sym.data();size_t i=0;
          auto slow=[&](size_t i){int t=T2[co[i]*4+fo[i]],kk=t>>16&15,id=(t&65535)>>6,rh=ro[i]+(t>>20),q=(rh>>kk)+31;if((u32)q<62u&&EST[id][q].f){if(kk)raw.put(rh&((1<<kk)-1),kk);so[i]=(u16)(id<<6|q);}else{raw.put(vo[i],16);so[i]=(u16)(id<<6|63);}};
#ifdef __AVX512BW__
          const __m512i c62=_mm512_set1_epi32(62),c31=_mm512_set1_epi32(31),lo=_mm512_set1_epi32(65535);
          for(;i+16<=N;i+=16){__m512i x=_mm512_or_si512(_mm512_slli_epi32(_mm512_cvtepu8_epi32(_mm_loadu_si128((const __m128i*)(co+i))),2),_mm512_cvtepu8_epi32(_mm_loadu_si128((const __m128i*)(fo+i))));
            __m512i t=_mm512_i32gather_epi32(x,T2,4),rh=_mm512_add_epi32(_mm512_cvtepi16_epi32(_mm256_loadu_si256((const __m256i*)(ro+i))),_mm512_srli_epi32(t,20)),kv=_mm512_and_si512(_mm512_srli_epi32(t,16),_mm512_set1_epi32(15)),q=_mm512_add_epi32(_mm512_srav_epi32(rh,kv),c31);
            __m512i sy=_mm512_or_si512(_mm512_and_si512(t,lo),q);__mmask16 bad=_mm512_cmpge_epu32_mask(q,c62);
            if(!bad){__m512i g=_mm512_i32gather_epi32(sy,FR,4);bad=_mm512_testn_epi32_mask(g,lo);}
            if(!bad){_mm256_storeu_si256((__m256i*)(so+i),_mm512_cvtepi32_epi16(sy));__mmask16 kn=_mm512_cmpgt_epi32_mask(t,lo);if(kn){alignas(64)u32 rv[16],kq[16];_mm512_store_si512(kq,kv);_mm512_store_si512(rv,_mm512_andnot_si512(_mm512_sllv_epi32(_mm512_set1_epi32(-1),kv),rh));while(kn){int j=__builtin_ctz(kn);kn&=kn-1;raw.put(rv[j],kq[j]);}}}else for(int j=0;j<16;j++)slow(i+j);}
#endif
          for(;i<N;i++)slow(i);(void)anyk;
          if(rs.size()<rn+N+N/2+128)rs.resize((rn+N*2+128)*2);static vector<u16>tmp;tmp.resize(N*2+128);u16*te2=tmp.data()+tmp.size(),*o=te2;alignas(64)u32 st[LN];for(auto&s:st)s=1u<<15;const u16*Sy=sym.data();
          i=N;auto one=[&](u32&x,u32 s){const ES&e=EST[s>>6][s&63];if(x>=e.xm){*--o=(u16)x;x>>=16;}if(e.f<2){x=(x<<PB)+e.c;return;}u32 q=(u32)(((u64)x*e.rcp)>>32)>>e.sh;x=(q<<PB)+(x-q*e.f)+e.c;};
          while(i&(LN-1)){i--;one(st[i&(LN-1)],Sy[i]);}
#ifdef __AVX512BW__
          {__m512i X=_mm512_load_si512(st);const __m512i m16=_mm512_set1_epi32(65535);const __m512i one1=_mm512_set1_epi32(1);
          while(i){i-=16;__m512i sy=_mm512_cvtepu16_epi32(_mm256_loadu_si256((const __m256i*)(Sy+i)));__m512i fc=_mm512_i32gather_epi32(sy,FR,4),rc=_mm512_i32gather_epi32(sy,RCP,4);
            __m512i f=_mm512_and_si512(fc,m16),c=_mm512_srli_epi32(fc,16);__m512i sh=_mm512_sub_epi32(_mm512_set1_epi32(31),_mm512_lzcnt_epi32(_mm512_sub_epi32(f,one1))); // ceil(log2 f)-1
            __mmask16 m=_mm512_cmpge_epu32_mask(X,_mm512_slli_epi32(f,17));int n=__builtin_popcount(m);o-=n;_mm512_mask_compressstoreu_epi16(o,(__mmask32)m,_mm512_castsi256_si512(_mm512_cvtepi32_epi16(X)));X=_mm512_mask_srli_epi32(X,m,X,16);
            __m512i ev=_mm512_srli_epi64(_mm512_mul_epu32(X,rc),32),od=_mm512_mul_epu32(_mm512_srli_epi64(X,32),_mm512_srli_epi64(rc,32));
            __m512i q=_mm512_srlv_epi32(_mm512_mask_blend_epi32(0xAAAA,ev,od),sh);
            __mmask16 f1=_mm512_cmpeq_epi32_mask(f,one1);q=_mm512_mask_mov_epi32(q,f1,X);
            __m512i rem=_mm512_sub_epi32(X,_mm512_mullo_epi32(q,f));X=_mm512_add_epi32(_mm512_add_epi32(_mm512_slli_epi32(q,PB),rem),c);}
          _mm512_store_si512(st,X);}
#else
          while(i){i-=LN;for(int j=LN-1;j>=0;j--)one(st[j],Sy[i+j]);}
#endif
          for(int j=LN-1;j>=0;j--){*--o=(u16)st[j];*--o=(u16)(st[j]>>16);}size_t m=te2-o;memcpy(rs.data()+rn,o,m*2);rn+=m;}
        t[3]+=now()-T3;if(PREV)memcpy(tab,tu,NC);
      }else{
        if(PREV)memcpy(tu,tab,NC);for(int c=0;c<NC;c++)if(bs.get(1))tab[c]=bs.get(7);if(PREV)swap(tab,tu);u8 kt[NC];u16 it[NC];for(int c=0;c<NC;c++){int s=tab[c]>>1,g=tab[c]&1,kk=0;while(s>=NS){s-=4;kk++;}kt[c]=kk;it[c]=(s*2+g)*4+(kk?max(0,3-kk):0);}
        u32 st[LN];size_t i=0;
        for(int y=y0;y<y1;y++){if((y-y0)%BL==0){for(int j=0;j<LN;j++){st[j]=(u32)rp[0]<<16|rp[1];rp+=2;}i=0;}
          open(y);k.cur.p[-1]=k.cur.p[-2]=k.up.p[0];
          // everything but the left neighbour, vectorised: run with a zero current line
          i32 w1=k.cur.p[-1];cpart(y,ca.data(),cr.data());memset(k.cur.p,0,W*4);k.cur.p[-1]=0;feats(k,ref,0,W);static vector<i32>Q;Q.resize(W);
          for(int t=0;t<NT;t++){const i32*wt=&w[t*n];const i32*R u=k.up.p,*R c=k.c.data()+PADN;i32*R o=Q.data();for(int x=t*TX;x<te(t);x++)o[x]=k.f[1][x]*wt[1]+k.f[2][x]*wt[2]+k.f[3][x]*wt[3];if(ref)for(int x=t*TX;x<te(t);x++)o[x]+=k.f[5][x]*wt[5]+k.f[6][x]*wt[6]+k.f[7][x]*wt[7]+k.f[8][x]*wt[8]+k.f[9][x]*wt[9]+k.f[10][x]*wt[10];(void)u;(void)c;}
          const i32*u=k.up.p,*c=k.c.data()+PADN;i32*cu=k.cur.p;cu[-1]=w1;u16*vo=b.v.data()+(size_t)y*W;i16*eo=b.e.data()+(size_t)y*W;int e1=64,e2=64;i32 wp2=w1;
          for(int t=0;t<NT;t++){i32 w0=w[t*n],w4=w[t*n+4];for(int x=t*TX;x<te(t);x++){i32 WW=w1+((c[x]+32)>>6),s=((u[x]+WW)>>1)+((Q[x]+(u[x]-WW)*w0+(wp2+((x?(c[x-1]+32)>>6:0)-w1))*w4+64)>>WB);s=s<0?0:s>mx?mx:s;
            int cc=lev(ca[x]+3*e1+e2)+cr[x],kk=kt[cc],id=it[cc];if(!kk)id|=(s&7)>>1;
            u32&X=st[i&(LN-1)];i++;u32 m=X&((1<<PB)-1);const u16*R C=CD[id];int sm=SL[id][m>>8];while((u32)C[sm]+EST[id][sm].f<=m)sm++; X=EST[id][sm].f*(X>>PB)+m-C[sm];if(X<(1u<<15))X=X<<16|*rp++;
            int v;if(sm==63)v=br.get(16);else if(kk)v=(s>>F)+(int)(((u32)(sm-31)<<kk)|br.get(kk))-(1<<(kk-1));else v=(s>>F)+sm-31;
            vo[x]=v;wp2=w1;w1=v<<F;cu[x]=w1;int e=abs(w1-s);e=e>16383?16383:e;eo[x]=e;e2=e1;e1=e;}}
          upd(k.c,k.cur,W);if(ref)upd(k.r,k.r0,W);}
        if(PREV)memcpy(tab,tu,NC);
      }
    }
  }
};
int main(int argc,char**v){ // rawl e raw ZxHxW out | rawl d raw ZxHxW in (decode and compare)
  bool dec=v[1][0]=='d';int Z,H,W;sscanf(v[3],"%dx%dx%d",&Z,&H,&W);TX=opt("TX",320);TY=opt("TY",64);BL=opt("BL",64);SUBY=opt("SUBY",8);SUBX=opt("SUBX",2);CO=opt("CO",6);PREV=opt("PREV",0);tables();costs();STX=opt("STX",2);STY=opt("STY",2);
  vector<u16>a((size_t)Z*H*W);FILE*f=fopen(v[2],"rb");if(!f||fread(a.data(),2,a.size(),f)!=a.size())return 1;fclose(f);
  Codec c;c.Z=Z;c.H=H;c.W=W;c.dec=dec;c.sy.assign(Z,0);c.sx=c.sy;{string s=v[2];s=s.substr(0,s.rfind('_'))+".sh";f=fopen(s.c_str(),"r");for(int z=0;z<Z&&f;z++)if(fscanf(f,"%d %d",&c.sy[z],&c.sx[z])!=2)break;if(f)fclose(f);}
  c.ord.resize(Z);for(int z=0;z<Z;z++)c.ord[z]=z;if(opt("ORD",1))stable_sort(c.ord.begin(),c.ord.end(),[&](int p,int q){return c.sy[p]>c.sy[q];});
  int gap=0;for(int i=1;i<Z;i++)gap+=abs(c.sy[c.ord[i]]-c.sy[c.ord[i-1]]);
  c.B.resize(Z);double n=(double)Z*H*W;
  if(!dec){int mx=0;for(u16 q:a)mx=max<int>(mx,q);DD=8;while(mx>>DD)DD++;for(int z=0;z<Z;z++)c.B[z].v.assign(a.begin()+(size_t)z*H*W,a.begin()+(size_t)(z+1)*H*W);
    double t0=Codec::now();for(int i=0;i<Z;i++)c.run(i);double t1=Codec::now()-t0;c.side.flush();c.raw.flush();u32 h[4]={(u32)DD,(u32)c.side.n,(u32)c.raw.n,(u32)c.rn};f=fopen(v[4],"wb");fwrite(h,4,4,f);fwrite(c.side.b.data(),1,c.side.n,f);fwrite(c.raw.b.data(),1,c.raw.n,f);fwrite(c.rs.data(),2,c.rn,f);fclose(f);
    double by=16+4*Z+c.side.n+c.raw.n+c.rn*2.;printf("%s bits %.4f side %.4f raw %.4f | %.1f Msamp/s (fit %.2f pred %.2f stat %.2f code %.2f ns) gap %d lines\n",v[4],by*8/n,c.side.n*8/n,c.raw.n*8/n,n/t1/1e6,c.t[0]/n*1e9,c.t[1]/n*1e9,c.t[2]/n*1e9,c.t[3]/n*1e9,gap);
  }else{f=fopen(v[4],"rb");u32 h[4];if(fread(h,4,4,f)!=4)return 1;DD=h[0];vector<u8>s(h[1]+16),r(h[2]+16);vector<u16>w(h[3]+16);if(fread(s.data(),1,h[1],f)+fread(r.data(),1,h[2],f)+fread(w.data(),2,h[3],f)==0)return 1;fclose(f);c.bs.p=s.data();c.br.p=r.data();c.rp=w.data();
    double t0=Codec::now();for(int i=0;i<Z;i++)c.run(i);double t1=Codec::now()-t0;bool ok=true;for(int z=0;z<Z;z++)ok&=!memcmp(c.B[z].v.data(),&a[(size_t)z*H*W],(size_t)H*W*2);printf("%s %s decode %.1f Msamp/s\n",v[4],ok?"RT_OK":"RT_FAIL",n/t1/1e6);}
}
