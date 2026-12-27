// rawx: lossless codec for raw push-broom frames, integer arithmetic only.
// Line buffers: shifted earlier bands, two lines per band, a few words per detector.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
using namespace std; typedef int32_t i32; typedef int64_t i64; typedef uint32_t u32; typedef uint64_t u64; typedef uint16_t u16;
static int opt(const char*n,int d){const char*s=getenv(n);return s?atoi(s):d;}
static inline int cl(int v,int a,int b){return v<a?a:v>b?b:v;}
static inline int lg(u32 v){return v?32-__builtin_clz(v):0;}
struct RC{ // carry-propagating range coder: 40-bit registers, 22-bit cumulative frequencies
  static const u64 M=(1ull<<40)-1; vector<uint8_t>o;const uint8_t*in=0,*end=0;u64 low=0,rng=M,code=0;uint8_t cache=0;u64 cs=1;
  void sh(){if(low<(0xFFull<<32)||(low>>40)){uint8_t c=cache;do{o.push_back(c+(uint8_t)(low>>40));c=0xFF;}while(--cs);cache=(uint8_t)(low>>32);}cs++;low=(low<<8)&M;}
  void enc(u32 a,u32 b){u64 r=rng>>22;low+=r*a;rng=r*(b-a);while(rng<(1ull<<32)){rng<<=8;sh();}}
  void fin(){for(int i=0;i<6;i++)sh();}
  uint8_t g(){return in<end?*in++:0;} void st(const uint8_t*p,size_t n){in=p;end=p+n;for(int i=0;i<6;i++)code=(code<<8|g())&M;}
  u32 peek(){return (u32)min<u64>((1<<22)-1,code/(rng>>22));} void dec(u32 a,u32 b){u64 r=rng>>22;code-=r*a;rng=r*(b-a);while(rng<(1ull<<32)){rng<<=8;code=code<<8|g();}}
};
const int F=4;            // fractional bits of predictions
static i32 CDF[2][4097];  // cumulative table, argument (x/scale) in 1/128, centred at 2048
static void tables(){ // two shapes: logistic and Gaussian-like; a ROM in hardware
  for(int i=0;i<=4096;i++){double z=(i-2048)/128.;CDF[0][i]=(i32)lrint(4161536./(1+exp(-z*1.386))); CDF[1][i]=(i32)lrint(4161536.*.5*erfc(-z*.7979/sqrt(2.)));}
}
static int REC[1024]; // reciprocal ROM: scale index -> 2^20/scale
static int K,NN2,MU1,MU2,CO,GOL;

static double RDG,PW;static int RS,TX,TY,SUB,MODE,WB; // MODE bit0: transmitted tile weights, bit1: adaptive (NLMS) filters
struct Codec{int Z,H,W,D;vector<vector<u16>>v;vector<vector<int16_t>>se;vector<int>dy,dx;RC rc;bool dec;u64 gbits=0,wbits=0;
  static const int MI=80;
  struct Eq{vector<i32>c;vector<vector<i32>>r;}; // running detector steps, own band and references
  // inputs of the predictor: differences to a local mean, 1/16 DN. Uses decoded pixels only.
  int feat(int z,int nr,int y,int x,Eq&q,i32*u,int&N,int&Wv)const{ const u16*C=v[z].data();size_t p=(size_t)y*W+x;
    N=y?C[p-W]:x?C[p-1]:1<<(D-3); Wv=x?C[p-1]:N;int NW=y&&x?C[p-W-1]:N,NE=y&&x<W-1?C[p-W+1]:N,NN=y>1?C[p-2*W]:N,WW=x>1?C[p-2]:Wv;
    auto dq=[&](const vector<i32>&d,int i){return CO?(d[i]+32)>>6:0;};
    int d0=dq(q.c,x),d1=dq(q.c,x+1),dm=x?dq(q.c,x-1):0;
    int n16=N<<F,w16=(Wv<<F)+d0,nw16=(NW<<F)+d0,ne16=(NE<<F)-d1; int m=(2*n16+3*w16+ne16+3)/6;
    u[0]=n16-m;u[1]=w16-m;u[2]=ne16-m;u[3]=nw16-m;u[4]=(((NN<<F)+(WW<<F)+d0+dm)>>1)-m;int k=5;
    for(int r=0;r<nr;r++){int b=z-1-r,Y=y+dy[z*Z+b],X=x+dx[z*Z+b];const u16*B=v[b].data();const int16_t*R=se[b].data();
      size_t r0=(size_t)cl(Y,0,H-1)*W,rm=(size_t)cl(Y-1,0,H-1)*W,rp=(size_t)cl(Y+1,0,H-1)*W;int xc=cl(X,0,W-1),xl=cl(X-1,0,W-1),xr=cl(X+1,0,W-1);
      int e0=dq(q.r[r],x),e1=dq(q.r[r],x+1); int c=B[r0+xc]<<F,bN=B[rm+xc]<<F,bW=(B[r0+xl]<<F)+e0,bNW=(B[rm+xl]<<F)+e0,bNE=(B[rm+xr]<<F)-e1,bE=(B[r0+xr]<<F)-e1,bS=B[rp+xc]<<F;
      int l=(2*bN+3*bW+bNE+3)/6;u[k]=c-l;u[k+1]=bN-l;u[k+2]=bW-l;u[k+3]=bE-l;u[k+4]=bS-l;u[k+5]=bNW-l;k+=6;
      if(RS>0)u[k++]=R[r0+xc];if(RS>1)u[k++]=R[r0+xr];if(RS>2)u[k++]=R[rp+xc];if(RS>3)u[k++]=R[rp+xr];if(RS>4)u[k++]=R[rp+xl];
      if(CO&&X>0&&X<W)q.r[r][x]+=(((c-(B[r0+xl]<<F))<<6)-q.r[r][x])>>CO; }
    return m;}
  // encoder only: weighted least squares over the tile, any arithmetic is fine because the result is sent
  static void solve(vector<double>&A,vector<double>&b,int n,i32*out){ vector<double>L(A);double tr=0;for(int i=0;i<n;i++)tr+=A[i*n+i];for(int i=0;i<n;i++)L[i*n+i]+=A[i*n+i]*RDG+tr*RDG*.1/n+1e-3;
    for(int i=0;i<n;i++)for(int j=0;j<=i;j++){double t=L[i*n+j];for(int k=0;k<j;k++)t-=L[i*n+k]*L[j*n+k];L[i*n+j]=i==j?sqrt(max(t,1e-9)):t/L[j*n+j];}
    vector<double>y(n);for(int i=0;i<n;i++){double t=b[i];for(int k=0;k<i;k++)t-=L[i*n+k]*y[k];y[i]=t/L[i*n+i];}
    for(int i=n-1;i>=0;i--){double t=y[i];for(int k=i+1;k<n;k++)t-=L[k*n+i]*y[k];y[i]=t/L[i*n+i];}
    for(int i=0;i<n;i++)out[i]=cl((int)lrint(y[i]*(1<<WB)),-(2<<WB),(2<<WB)-1);}
  void band(int z,const u16*src){ const int nr=min(z,K),mxv=(1<<D)-1,NI=5+nr*(6+RS),NT=(W+TX-1)/TX; const bool LS=MODE&1,AD=MODE&2;
    vector<i32>w[2],wt((size_t)NT*NI,0);for(auto&q:w){q.assign(NI,0);q[0]=1<<14;q[1]=1<<14;q[2]=1<<13;q[3]=-(1<<12);}
    Eq q;q.c.assign(W+1,0);q.r.assign(nr,vector<i32>(W+1,0));
    vector<u32>cs(1024),cn(1024,4);for(int i=0;i<32;i++)for(int j=0;j<32;j++)cs[i*32+j]=(u32)(4*16*pow(2.,i/3.))+1;
    u32 ew[4]={4096,4096,4096,4096},sh[8][2];for(auto&s:sh)s[0]=s[1]=1<<16;
    auto&C=v[z];auto&E=se[z];E.assign((size_t)H*W,0);if(!dec)memcpy(C.data(),src,2*(size_t)H*W);
    for(int y=0;y<H;y++){
      if(LS&&y%TY==0){ if(!dec){Eq q2=q;vector<vector<double>>A(NT,vector<double>(NI*NI,0)),b(NT,vector<double>(NI,0));i32 u[MI];int N,Wv;
          for(int yy=y;yy<min(H,y+TY);yy++)for(int x=0;x<W;x++){int m=feat(z,nr,yy,x,q2,u,N,Wv);int t=C[(size_t)yy*W+x];if((x+yy*3)%SUB==0){auto&a=A[x/TX];auto&g=b[x/TX];double e=(t<<F)-m,wg=1/(64.+pow(abs(u[0])+abs(u[1])+abs(u[2]),PW));for(int i=0;i<NI;i++){double h=u[i]*wg;for(int j=0;j<=i;j++)a[i*NI+j]+=h*u[j];g[i]+=h*e;}} if(CO&&x)q2.c[x]+=(((t-Wv)<<(F+6))-q2.c[x])>>CO;}
          for(int t=0;t<NT;t++){solve(A[t],b[t],NI,&wt[t*NI]);} }
        for(auto&k:wt){const int B=WB+2;u32 st=1u<<(22-B);if(dec){u32 f=rc.peek()/st;rc.dec(f*st,(f+1)*st);k=(int)f-(2<<WB);}else{u32 f=k+(2<<WB);rc.enc(f*st,(f+1)*st);}wbits+=B;} }
      for(int x=0;x<W;x++){size_t p=(size_t)y*W+x;i32 u[MI];int N,Wv;int m=feat(z,nr,y,x,q,u,N,Wv);
      i32 pr[4];u32 nrm=1;int np=0,P;
      if(AD){for(int i=0;i<NI;i++)nrm+=(u32)(((i64)u[i]*u[i])>>4);for(int j=0;j<2;j++){i64 s=0;for(int i=0;i<NI;i++)s+=(i64)w[j][i]*u[i];pr[j]=cl(m+(i32)(s>>16),0,mxv<<F);}}
      if(LS){i64 s=0;const i32*k=&wt[x/TX*NI];for(int i=0;i<NI;i++)s+=(i64)k[i]*u[i];pr[2]=cl(m+(i32)((s+(1<<(WB-1)))>>WB),0,mxv<<F);}
      auto bl=[&](int a,int b){auto l=[&](u32 e){int k=lg(e);return k*8+(int)(k>3?(e>>(k-4))&7:0);};return cl((l(ew[b])-l(ew[a])),-8,8)+8;}; // weight of a, 0..16
      if(AD){int d=bl(0,1);P=(pr[0]*d+pr[1]*(16-d)+8)>>4;pr[3]=P;if(LS){d=bl(3,2);P=(P*d+pr[2]*(16-d)+8)>>4;}}else P=pr[2]; (void)np;
      auto ea=[&](int yy,int xx){return yy<0||xx<0||xx>=W?-1:abs((int)E[(size_t)yy*W+xx]);};
      int a1=ea(y,x-1),a2=ea(y-1,x),a3=ea(y-1,x+1),a4=ea(y-1,x-1),a5=ea(y,x-2),a6=ea(y-2,x);int def=a1>=0?a1:a2>=0?a2:64;for(int*t:{&a1,&a2,&a3,&a4,&a5,&a6})if(*t<0)*t=def;
      u32 act=2*a1+2*a2+a3+a4+a5+a6;int c1,c2=0,c3=(a1*3<a2)?0:(a2*3<a1)?2:1;{u32 t=act+3;int l=lg(t);c1=cl((l-3)*3+(int)((((t<<2)>>max(0,l-1))&3)*3>>2),0,31);}
      if(nr){int b=z-1,Y=y+dy[z*Z+b],X=x+dx[z*Z+b];auto e=[&](int yy,int xx){return (u32)abs((int)se[b][(size_t)cl(yy,0,H-1)*W+cl(xx,0,W-1)]);};
        u32 a=2*e(Y,X)+e(Y,X+1)+e(Y+1,X)+4,g=2*e(Y-1,X)+e(Y,X-1)+e(Y-1,X+1)+4;c2=a*4<g?0:a*2<g?1:a*4<g*3?2:a*3<g*4?3:a<g*2?4:a<g*3?5:a<g*5?6:7;}
      int cx=(c1*8+c2)*4+c3;u32 sc=max(6u,cs[cx]/cn[cx]);int l=lg(sc),rec=REC[min(1023,l<=6?(int)sc:(l-6)*32+(int)(sc>>(l-6)))];
      u32*sp=sh[min(7,c1/4)];const i32*T=CDF[sp[1]<sp[0]];
      auto cum=[&](int t)->u32{if(t<=0)return 0;if(t>mxv)return 1u<<22;i64 a=((i64)((t<<F)-8-P)*rec)>>13;int i=(int)(a<-2048?0:a>2047?4096:a+2048);return (u32)T[i]+(u32)(((i64)t*((1<<22)-4161536))>>D);};
      int val;if(dec){u32 f=rc.peek();int lo=0,hi=mxv+1;while(hi-lo>1){int md=(lo+hi)>>1;if(cum(md)<=f)lo=md;else hi=md;}val=lo;rc.dec(cum(val),cum(val+1));C[p]=val;}else{val=src[p];rc.enc(cum(val),cum(val+1));}
      int e=(val<<F)-P,ae=abs(e);E[p]=cl(e,-32000,32000);
      if(GOL){int pi=(P+8)>>F,th=min(pi,mxv-pi),d=val-pi,a=abs(d),M=a>th?a+th:d>=0?2*a:2*a-1;int kk=0;while((16u<<kk)*10<sc*14&&kk<D)kk++;u32 un=M>>kk;gbits+=un<24?un+1+kk:24+D;}
      {int i=(int)min<i64>(2047,((i64)ae*rec)>>13);for(int s=0;s<2;s++)sp[s]+=((i32)((LL[s][i]+4096)<<6)-(i32)sp[s])>>8;}
      cs[cx]+=ae;if(++cn[cx]>=256){cs[cx]=(cs[cx]+1)>>1;cn[cx]>>=1;}
      auto up=[&](int j){u32 a=abs((val<<F)-pr[j]);ew[j]+=((i32)(min(a,4095u)<<6)-(i32)ew[j])>>5;};
      if(AD){for(int j=0;j<2;j++){up(j);int l=lg(nrm)+(j?MU2:MU1);i64 g=cl((val<<F)-pr[j],-4095,4095);for(int i=0;i<NI;i++)w[j][i]=cl(w[j][i]+(i32)((((g*u[i])<<16>>l)+8)>>4),-(1<<18),1<<18);} up(3);if(LS)up(2);}
      if(CO&&x)q.c[x]+=(((val-Wv)<<(F+6))-q.c[x])>>CO;
    }}}
  static i32 LL[2][2048];
  static void llt(){for(int s=0;s<2;s++)for(int j=0;j<2048;j++){double dd=(CDF[s][min(4096,2048+j+2)]-CDF[s][max(0,2048+j-2)])/4.+.3;LL[s][j]=(i32)(-256*log2(dd/4161536*128));}}
};
i32 Codec::LL[2][2048];
int main(int c,char**v){int Z,H,W;sscanf(v[2],"%dx%dx%d",&Z,&H,&W);K=opt("K",3);MU1=opt("MU1",4);MU2=opt("MU2",8);CO=opt("CO",6);NN2=opt("BC",0);GOL=opt("GOL",1);tables();Codec::llt();RDG=pow(10.,-opt("RDG",20)/10.);PW=opt("PW",12)/10.;RS=opt("RS",5);TX=opt("TX",320);TY=opt("TY",64);SUB=opt("SUB",1);MODE=opt("MODE",1);WB=opt("WB",10);
  for(int i=0;i<1024;i++){i64 s=i<64?max(i,1):(i64)((i-32)%32+32)<<((i-32)/32);REC[i]=max(1,(int)((1<<20)/s));}
  vector<u16>a((size_t)Z*H*W);FILE*f=fopen(v[1],"rb");if(fread(a.data(),2,a.size(),f)!=a.size())return 1;fclose(f);
  vector<int>sy(Z,0),sx(Z,0);string sn=v[1];sn=sn.substr(0,sn.rfind('_'))+".sh";if(!opt("NOSH",0)){f=fopen(sn.c_str(),"r");for(int z=0;z<Z&&f;z++)if(fscanf(f,"%d %d",&sy[z],&sx[z])!=2)break;if(f)fclose(f);}
  int mx=0;for(auto q:a)mx=max<int>(mx,q);int D=max(8,lg(mx));
  auto mk=[&](bool d){Codec k;k.Z=Z;k.H=H;k.W=W;k.D=D;k.dec=d;k.v.assign(Z,vector<u16>((size_t)H*W));k.se.resize(Z);k.dy.resize(Z*Z);k.dx.resize(Z*Z);for(int z=0;z<Z;z++)for(int q=0;q<Z;q++){k.dy[z*Z+q]=sy[q]-sy[z];k.dx[z*Z+q]=sx[q]-sx[z];}return k;};
  Codec e=mk(false);u64 pb=0;for(int z=0;z<Z;z++){e.band(z,&a[(size_t)z*H*W]);if(getenv("VB")){fprintf(stderr," %.3f",(e.rc.o.size()-pb)*8./((double)H*W));pb=e.rc.o.size();}}e.rc.fin();const char*ok="-";
  if(opt("CHECK",0)){Codec d=mk(true);d.rc.st(e.rc.o.data(),e.rc.o.size());for(int z=0;z<Z;z++)d.band(z,0);ok="RT_OK";for(int z=0;z<Z;z++)if(memcmp(d.v[z].data(),&a[(size_t)z*H*W],2*(size_t)H*W))ok="RT_FAIL";}
  double n=(double)Z*H*W;printf("%s rawx %.4f golomb %.4f %s w%.4f\n",v[3],(e.rc.o.size()+16+4*Z)*8./n,e.gbits/n,ok,e.wbits/n);}
