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
const int PAD=4,NMAX=48;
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
static inline float cdfL(float z){return 1.f/(1.f+expf(-z));}
const int NE=8; // LS experts
const int NI=24; // mixer inputs
struct Codec{
  int Z,H,W; vector<Plane> P,E; RC rc; bool dec; double bits=0;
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
    const int NC=15; vector<LS> cl(NC); for(auto&q:cl)q.init(n0,1,1,1,RG); vector<int> cn(NC,0);
    vector<Plane> Ee(NE+1,Plane(H,W,8)); // abs errors per expert, and blend
    // scale model: log s = th . f
    const int NF=8; float th[NF]={0}; th[1]=.7f;th[2]=.3f; float thg[NF];for(auto&g:thg)g=1e-2f;
    // mixer sets
    const int ND=64,NSB=12; vector<float> mw((size_t)ND*NSB*NI,0.f),mw2((size_t)ND*NI*8,0.f); for(size_t i=0;i<mw.size();i++)mw[i]=1.f/NI*1.2f; for(auto&q:mw2)q=1.f/NI*1.2f;
    const int NA=33; vector<float> ap((size_t)ND*NSB*NA); for(size_t i=0;i<ap.size();i++)ap[i]=cdfL(((int)(i%NA)-16)*.5f);
    for(int y=0;y<H;y++){ C.at(y,-1)[0]=C.at(y-1,0)[0]; for(int i=2;i<=PAD;i++)*C.at(y,-i)=*C.at(y-1,0);
      for(int e=0;e<NE;e++)if(e!=6)ls[e].row();
      for(int x=0;x<W;x++){ float*c=C.at(y,x); AL float u[NMAX+8],u2[NMAX+8],u3[NMAX+8],u7[NMAX+8]; float loc=0;
        float mc=.25f*(c[-1]+c[-st]+c[-st-1]+c[-st+1]); int k=0;
        for(int i=0;i<NS0;i++)u[k++]=c[cy[i]*st+cx[i]]-mc;
        int k2=0;for(int i=0;i<4;i++)u2[k2++]=u[i];
        for(int r=0;r<nr;r++){float*q=P[refs[r]].at(y,x);float mr=.25f*(q[-1]+q[-st]+q[-st-1]+q[-st+1]);u[k++]=q[0]-mr;if(r<4)u2[k2++]=q[0]-mr;
          if(r<nb)for(int i=0;i<8;i++)u[k++]=q[gy[i]*st+gx[i]]-mr; if(r==0)for(int i=0;i<4;i++)u2[k2++]=q[gy[i]*st+gx[i]]-mr;}
        memcpy(u3,u,sizeof(float)*NS0);
        int cls=0; {float sd=0; if(nr){float*q=P[refs[0]].at(y,x);float mr=.25f*(q[-1]+q[-st]+q[-st-1]+q[-st+1]);
          sd=(fabsf(q[-1]-mr)+fabsf(q[-st]-mr)+fabsf(q[-st-1]-mr)+fabsf(q[-st+1]-mr))*.25f+1; float g=(q[0]-mr)/sd; loc=(fabsf(q[1]-q[0])+fabsf(q[st]-q[0]))/sd; cls=(g<-1.5f?0:g<-.5f?1:g<.5f?2:g<1.5f?3:4)*3+(loc<1?0:loc<2.5f?1:2);} }
        float*us[NE]={u,u,u2,u3,u,u2,u,u7}; float mu[NE+1],se[NE+1]; float ws=0,ms=0;
        for(int e=0;e<NE;e++){float p;
          if(e==6){LS&k=cl[cls]; if((cn[cls]&31)==0||cn[cls]<256)k.solve(0); p=k.pred(u)+mc;}
          else if(e==7){float b=ms/ws; for(int i=0;i<7;i++)u7[i]=mu[i]-b; ls[7].solve(x); p=ls[7].pred(u7)+b; mu[NE]=b;}
          else {ls[e].solve(x);p=ls[e].pred(us[e])+mc;}
          if(OFF>>e&1)p=ms>0?ms/ws:mc; p=min(65535.f,max(0.f,p)); if(!(p==p))p=mc; mu[e]=p;
          float*q=Ee[e].at(y,x);se[e]=(2*(q[-1]+q[-st])+q[-st-1]+q[-st+1]+q[-2]+q[-2*st]+.5f*(q[-st+2]+q[-st-2]))*(1/9.f)+.15f;
          float iv=powf(se[e],-2*BP*2); if(e==3)iv*=.3f; ws+=iv;ms+=iv*p;}
        float bl=mu[NE]; mu[NE]=ms/ws;
        // scale features
        float*q=Ee[NE].at(y,x); float near=(q[-1]+q[-st]+.5f*(q[-st-1]+q[-st+1]))*(1/3.f)+.2f,wide=(q[-1]+q[-st]+q[-st-1]+q[-st+1]+q[-2]+q[-3]+q[-2*st]+q[-2*st-1]+q[-2*st+1]+q[-st-2]+q[-st+2]+q[-3*st])*(1/12.f)+.2f;
        float f[NF]={1,logf(near),logf(wide),0,0,0,0,0};
        for(int r=0;r<min(nr,2);r++){float*g=E[refs[r]].at(y,x);float ce=g[0]+.3f,nn=(g[-1]+g[1]+g[-st]+g[st]+g[-st-1]+g[-st+1]+g[st-1]+g[st+1])*.125f+.3f;
          float ca=(g[-1]+g[-st]+g[-st-1]+g[-st+1])*.25f+.3f; f[3+2*r]=logf(ce/ca)*.5f;f[4+2*r]=logf(nn/ca);}
        float sp=0;for(int e=0;e<3;e++)sp+=fabsf(mu[e]-mu[NE]); f[7]=logf((sp+.2f)/wide)*.5f;
        float ls_=0;for(int i=0;i<NF;i++)ls_+=th[i]*f[i]; ls_=min(10.f,max(-2.f,ls_)); float s=expf(ls_); // mean abs err
        float sl=s*.72f; // logistic scale from MAE (MAE = 2 ln2 s)
        // experts for the mixer: centre, inverse scale
        AL float em[NI],is[NI];int kd[NI];
        float sr=1/sl; for(int i=0;i<NI;i++){em[i]=mu[NE];is[i]=sr;}
        is[1]=sr*1.5f;is[2]=sr*.6f; em[3]=mu[0];em[4]=mu[1];em[5]=mu[2];em[6]=mu[3];is[6]=1/(se[3]*.72f);
        is[7]=1/(.72f*wide);is[8]=1/(.72f*near);
        // shifted copies let the mixer learn bias and curvature
        em[9]+=.5f*sl;em[10]-=.5f*sl; is[11]=sr*2.5f; is[12]=1/(se[0]*.72f);em[12]=mu[0]; is[13]=1/(se[1]*.72f);em[13]=mu[1]; is[14]=1/(se[2]*.72f);em[14]=mu[2]; em[15]=mc;is[15]=1/(se[3]*2.f);
        for(int j=0;j<4;j++){em[16+j]=mu[4+j];is[16+j]=1/(se[4+j]*.72f);em[20+j]=mu[4+j];}
        AL float Fl[NI],Fh[NI]; for(int i=0;i<NI;i++){Fl[i]=0;Fh[i]=1;}
        int lo=0,hi=65536; float pl=0,ph=1; int node=1,sb=min(NSB-1,max(0,(int)(ls_*1.5f+1))); int rs=min(7,max(0,(int)((f[1]-f[2])*3+4)));
        int v=dec?0:(*src)[(size_t)y*W+x];
        while(hi-lo>1){ float pm=.5f*(pl+ph),lg=logf(pm/(1-pm)); int t=(int)ceilf(mu[NE]+sl*lg); // split value: is v<t
          if(ph-pl<1e-5f)t=(lo+hi)>>1; t=min(hi-1,max(lo+1,t));
          AL float Fm[NI],si[NI]; float tt=t-.5f;
          for(int i=0;i<NI;i++){float z=(tt-em[i])*is[i];z=min(20.f,max(-20.f,z));Fm[i]=1.f/(1.f+expf(-z));}
          for(int i=0;i<NI;i++){float a=max(Fm[i]-Fl[i],0.f)+1e-7f,bb=max(Fh[i]-Fm[i],0.f)+1e-7f;si[i]=min(7.f,max(-7.f,logf(a/bb)));}
          int nd=min(node,ND-1); float*w1=&mw[((size_t)nd*NSB+sb)*NI],*w2=&mw2[((size_t)nd*8+rs)*NI]; float d=0;
          for(int i=0;i<NI;i++)d+=(w1[i]+w2[i])*si[i]; d*=.5f; d=min(11.f,max(-11.f,d)); float pr=cdfL(d);
          float ax=(min(7.99f,max(-7.99f,d))+8)*2;int ai=(int)ax;float af=ax-ai;float*aq=&ap[((size_t)nd*NSB+sb)*NA+ai]; float pa=aq[0]*(1-af)+aq[1]*af;
          float pf=.6f*pr+.4f*pa; u32 pi=(u32)(pf*65536.f);pi=min(65535u-16,max(16u,pi));
          int bit=rc.code(v<t,pi); bits-=log2(bit?pi/65536.:1-pi/65536.);
          float er=(bit-pr)*MR; for(int i=0;i<NI;i++){w1[i]+=er*si[i];w2[i]+=er*si[i];}
          aq[0]+=(bit-aq[0])*(1-af)*.01f;aq[1]+=(bit-aq[1])*af*.01f;
          if(bit){hi=t;ph=pm;memcpy(Fh,Fm,sizeof Fh);}else{lo=t;pl=pm;memcpy(Fl,Fm,sizeof Fl);} node=node<ND?node*2+bit:node; if(node>=ND)node=ND-1;
        }
        v=lo; if(dst)(*dst)[(size_t)y*W+x]=v; c[0]=v;
        float ae=fabsf(v-mu[NE]); *Ee[NE].at(y,x)=ae; R.at(y,x)[0]=ae; for(int e=0;e<NE;e++)*Ee[e].at(y,x)=fabsf(v-mu[e]);
        // Laplace-likelihood gradient for the log-scale: d/dl (l + ae/s)
        float g=1-min((ae+.1f)/s,6.f);for(int i=0;i<NF;i++){thg[i]+=(g*f[i])*(g*f[i]);} float lr=.0015f; for(int i=0;i<NF;i++)th[i]-=lr*g*f[i]/(1+f[i]*f[i]*.2f);
        float wt=1/(s*s+.5f); u[n0]=v-mc;u2[n2]=v-mc;u3[NS0]=v-mc; u7[7]=v-bl;
        for(int e=0;e<NE;e++){ if(e==6){LS&k=cl[cls];k.upd(0,u,wt);for(int i=0;i<k.m;i++){k.V[i]=0;k.L[i]*=CD;}cn[cls]++;} else ls[e].upd(x,us[e],wt);}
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
  vector<int> ord; if(c>4&&strchr(v[4],',')){for(char*p=strtok(v[4],",");p;p=strtok(0,","))ord.push_back(atoi(p));}else if(Z==4)ord={3,2,1,0}; else if(Z==8)ord={4,3,2,1,0,5,6,7}; else for(int i=0;i<Z;i++)ord.push_back(i);
  // reference choice: correlation of horizontal+vertical second differences (transmitted)
  vector<vector<int>> refs(Z); const int NOREF=opt("NOREF",0); vector<float> mid(Z);
  vector<vector<double>> cc(Z,vector<double>(Z)); for(int a=0;a<Z;a++)for(int b=0;b<=a;b++){double q=0;for(int y=1;y<H;y++)for(int x=1;x<W;x++){size_t i=(size_t)y*W+x;double da=2.*im[a][i]-im[a][i-1]-im[a][i-W],db=2.*im[b][i]-im[b][i-1]-im[b][i-W];q+=da*db;}cc[a][b]=cc[b][a]=q;}
  for(int i=0;i<Z;i++){int b=ord[i];refs[b]=vector<int>(ord.begin(),ord.begin()+i);sort(refs[b].begin(),refs[b].end(),[&](int p,int q){return fabs(cc[b][p])/sqrt(cc[p][p]+1)>fabs(cc[b][q])/sqrt(cc[q][q]+1);});if(refs[b].size()>7)refs[b].resize(7);mid[b]=im[b][0];if(NOREF)refs[b].clear();}
  auto T=chrono::steady_clock::now(); auto run=[&](Codec&k,bool d,vector<vector<u16>>*out){for(int z=0;z<Z;z++){k.P.emplace_back(H,W,mid[z]);k.E.emplace_back(H,W,8);}
    for(int b:ord){double b0=k.bits;k.band(b,refs[b],mid[b],d?0:&im[b],out?&(*out)[b]:0);if(getenv("VB"))fprintf(stderr,"  band %d %.4f\n",b,(k.bits-b0)/((double)H*W));}};
  Codec e(Z,H,W,false);run(e,false,0);e.rc.flush(); double te=chrono::duration<double>(chrono::steady_clock::now()-T).count();
  size_t hdr=8+Z*2+Z*(Z+1)/2; const char*ok="-";
  if(getenv("CHECK")){Codec d(Z,H,W,true);d.rc.start(e.rc.o.data(),e.rc.o.size());vector<vector<u16>>o(Z,vector<u16>((size_t)H*W));run(d,true,&o);ok=o==im?"RT_OK":"RT_FAIL";}
  printf("%s bx %.4f  %.1fs %s\n",v[3],(e.rc.o.size()+hdr)*8./((double)Z*H*W),te,ok);}
