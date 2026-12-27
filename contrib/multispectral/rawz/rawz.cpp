// rawz: bit-exact software model, encoder and decoder of the Zynq core in rawz.v. Integer pixel path; every band on its own.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <vector>
#include <algorithm>
#include "rawz_vlc.h"
#include "rawz_fit.h"
typedef uint32_t u32;typedef uint16_t u16;typedef uint64_t u64;
static int opt(const char*n,int d){const char*s=getenv(n);return s?atoi(s):d;}
static inline int lg(u32 v){return 31-__builtin_clz(v);}
enum{F=3,TY=64,TS=9,NC=32,ESC=63,EMAX=1023,NS=16,MAXL=14};static int PICK,DLY,CR;
struct BW{vector<u32>w;u64 a=0;int n=0;void put(u32 v,int c){a=a<<c|v;n+=c;if(n>=32){n-=32;w.push_back((u32)(a>>n));a&=((u64)1<<n)-1;}}void flush(){w.push_back(n?(u32)(a<<(32-n)):0);a=0;n=0;}};
struct BR{const u32*p;u64 a=0;int n=0;u32 peek(int c){while(n<c){a=a<<32|*p++;n+=32;}return (u32)(a>>(n-c))&((1u<<c)-1);}u32 get(int c){u32 v=peek(c);n-=c;a&=((u64)1<<n)-1;return v;}};
static u16 CD[64][64],DT[64][1<<MAXL];
static void codes(){for(int t=0;t<64;t++){int c=0;for(int n=1;n<=MAXL;n++){for(int i=0;i<64;i++)if(VLC_LEN[t][i]==n){CD[t][i]=c;for(int j=c<<(MAXL-n);j<(c+1)<<(MAXL-n);j++)DT[t][j]=i|n<<6;c++;}c<<=1;}}}
struct Band{vector<i32>n,nn,c,e1;Par p[3];Sta st[2];};
int main(int argc,char**v){ // rawz e raw ZxHxW out | rawz d raw ZxHxW in (decodes and compares)
 if(argc<5)return 2;bool dec=v[1][0]=='d';int Z,H,W;if(sscanf(v[3],"%dx%dx%d",&Z,&H,&W)!=3)return 2;PICK=opt("PICK",37);DLY=opt("DLY",2);CR=opt("CR",16);codes();
 vector<u16>a((size_t)Z*H*W);FILE*f=fopen(v[2],"rb");if(!f||fread(a.data(),2,a.size(),f)!=a.size())return 1;fclose(f);int D=8,NT=((W-1)>>TS)+1;vector<u16>o;vector<u32>in;size_t ip=4;
 if(dec){o.assign(a.size(),0);f=fopen(v[4],"rb");u32 q;while(fread(&q,4,1,f)==1)in.push_back(q);fclose(f);Z=in[0]>>16;H=in[0]&65535;W=in[1]&65535;D=in[1]>>16;CR=in[2];in.push_back(0);in.push_back(0);}else{int m=0;for(u16 q:a)m=max<int>(m,q);while(m>>D)D++;}
 const int M=((1<<D)-1)<<F;vector<Band>B(Z);for(auto&b:B){b.n.assign(W,0);b.nn=b.c=b.n;b.e1.assign(W,64);for(auto&p:b.p)par_init(p,NT);for(auto&s:b.st){s.m.assign(NT*20,0);s.s.assign(NC*2,0);}}
 BW bw;vector<u32>out;BR br;int pk=0;double side=0;
 for(int y=0;y<H;y++){int rl=y%TY,sn=y/TY;const bool f0=rl==0,f1=rl==1,cz=f0&&sn%CR==0;
  if(f0){if(!dec){if(y){bw.flush();out.push_back(bw.w.size());out.insert(out.end(),bw.w.begin(),bw.w.end());bw.w.clear();
      for(auto&b:B){Par np=b.p[2];fit(b.st[0],np,NT);if(DLY==2){b.p[0]=b.p[1];b.p[1]=b.p[2]=np;}else b.p[0]=b.p[1]=b.p[2]=np;fill(b.st[0].m.begin(),b.st[0].m.end(),0);fill(b.st[0].s.begin(),b.st[0].s.end(),0);}}
     BW s;for(auto&b:B){for(int q:b.p[0].w)s.put(q+256,9);for(int q:b.p[0].tab)s.put(q,7);}s.flush();side+=s.w.size()*32.;out.insert(out.end(),s.w.begin(),s.w.end());
   }else{BR s;s.p=&in[ip];int nb=Z*(NT*45+NC*7);for(auto&b:B){for(i32&q:b.p[0].w)q=(i32)s.get(9)-256;for(int&q:b.p[0].tab)q=s.get(7);}ip+=nb/32+1;u32 n=in[ip++];br=BR();br.p=&in[ip];ip+=n;}}
  for(int z=0;z<Z;z++){Band&b=B[z];const u16*src=&a[((size_t)z*H+y)*W];u16*dst=dec?&o[((size_t)z*H+y)*W]:nullptr;i32 v1=0,v2=0,ea=64,eb=64,e0=64,n0=0,dm=0;Par&p=b.p[0];
   auto rd=[&](int x){return x>0&&x<W&&!cz?(b.c[x]+32)>>6:0;};
   for(int x=0;x<W;x++){i32 d0=rd(x),d1=rd(x+1),N=b.n[x],NE=x==W-1?N:b.n[x+1],NW=x?n0:N,W1=x?v1:N,WW=x>1?v2:W1,g[5],bs;
    if(f0){if(!x)W1=1<<(D-1)<<F,WW=W1;else if(x==1)WW=W1;bs=W1+d0;g[0]=g[1]=g[2]=g[3]=0;}else{i32 Wd=W1+d0;g[0]=N-Wd;g[1]=NE-d1-N;g[2]=NW+d0-N;g[3]=f1?0:b.nn[x]-N;bs=(N+Wd)>>1;}g[4]=WW+dm-W1;
    const i32*w=&p.w[(x>>TS)*5];i32 s=64;for(int i=0;i<5;i++)s+=g[i]*w[i];i32 P=cl(bs+(s>>7),0,M);
    i32 u=f0?64:b.e1[x],un=f0?64:x==W-1?u:b.e1[x+1],act=2*u+un+e0+3*ea+eb+4;if(!x)act+=u-e0;int l=lg(act),ctx=min(2*l+((act>>(l-1))&1)-4,NC-1);
    int te=p.tab[ctx],k=te>>4,sc=te&15,ph=k?max(0,3-k):(P&7)>>1,T=sc*4+ph,h=k?1<<(k-1):0;i32 cu;
    if(!dec){cu=src[x]<<F;i32 r=src[x]-(P>>F),t=r+h,q=(t>>k)+31;if(q>=0&&q<ESC){bw.put(CD[T][q],VLC_LEN[T][q]);if(k)bw.put(t&((1<<k)-1),k);}else{bw.put(CD[T][ESC],VLC_LEN[T][ESC]);bw.put(src[x],D);}}
    else{int t=DT[T][br.peek(MAXL)];br.get(t>>6);int q=t&63;i32 val=q==ESC?(i32)br.get(D):(((q-31)*(1<<k))|(k?(i32)br.get(k):0))-h+(P>>F);dst[x]=(u16)val;cu=val<<F;}
    i32 e=min(abs(cu-P),(int)EMAX);
    if(!dec&&++pk==PICK){pk=0;Sta&st=b.st[0];if(rl>=2){int l=lg(16+abs(g[0])+abs(g[1])+abs(g[2]));i32 q[6];for(int i=0;i<6;i++){i32 z=i<5?g[i]:cu-bs;q[i]=cl(l>6?z>>(l-6):z*(1<<(6-l)),-512,511);}int64_t*m=&st.m[(x>>TS)*20];int j=0;for(int i=0;i<5;i++)for(int k=0;k<=i;k++)m[j++]+=q[i]*q[k];for(int i=0;i<5;i++)m[j++]+=q[i]*q[5];}st.s[ctx*2]+=e;st.s[ctx*2+1]++;}
    // line memories
    if(x){i32 c=cz?0:b.c[x];b.c[x]=cl(c+((((cu-v1)<<6)-c)>>6),-32768,32767);}
    dm=d0;e0=u;n0=N;b.nn[x]=N;b.n[x]=cu;b.e1[x]=e;v2=v1;v1=cu;eb=ea;ea=e;}
  }}
 double n=(double)Z*H*W;
 if(!dec){bw.flush();out.push_back(bw.w.size());out.insert(out.end(),bw.w.begin(),bw.w.end());u32 h[4]={(u32)Z<<16|H,(u32)D<<16|W,(u32)CR,0};f=fopen(v[4],"wb");fwrite(h,4,4,f);fwrite(out.data(),4,out.size(),f);fclose(f);printf("bits %.4f side %.4f\n",(out.size()+4)*32./n,side/n);}
 else printf("%s\n",o==a?"RT_OK":"RT_FAIL");}
