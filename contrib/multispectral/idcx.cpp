// idcx: experiments around CCSDS 122.0-B (integer 9/7 wavelet + bit planes) for multi-band raw frames.
//  idcx e raw ZxHxW prefix : encode. ENT=1 own context coder; ENT=0 writes leftover images prefix.<z>.img
//                            (signed 16 bit) for an unmodified CCSDS 122 encoder.
//  idcx d raw ZxHxW prefix : decode from prefix.idc (and prefix.<z>.dec when ENT=0), compare with raw.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
using namespace std; typedef int32_t i32; typedef int64_t i64; typedef uint32_t u32; typedef uint16_t u16; typedef vector<i32> Im;
static int opt(const char*n,int d){const char*s=getenv(n);return s?atoi(s):d;}
static inline int cl(int v,int a,int b){return v<a?a:v>b?b:v;}
static inline int lg(u32 v){return v?32-__builtin_clz(v):0;}
// ---- integer 9/7 lifting, as in the standard
static void fwd1(i32*x,int n,i32*t){int h=n/2;auto X=[&](int i){if(i<0)i=-i;if(i>=n)i=2*(n-1)-i;return x[i];};i32*c=t,*d=t+h;
  for(int j=0;j<h;j++)d[j]=x[2*j+1]-((9*(X(2*j)+X(2*j+2))-X(2*j-2)-X(2*j+4)+8)>>4);
  for(int j=0;j<h;j++)c[j]=x[2*j]-((-(d[j?j-1:0]+d[j])+2)>>2); memcpy(x,t,n*4);}
static void inv1(i32*x,int n,i32*t){int h=n/2;const i32*c=x,*d=x+h;for(int j=0;j<h;j++)t[2*j]=c[j]+((-(d[j?j-1:0]+d[j])+2)>>2);
  auto X=[&](int i){if(i<0)i=-i;if(i>=n)i=2*(n-1)-i;return t[i];};for(int j=0;j<h;j++)t[2*j+1]=d[j]+((9*(X(2*j)+X(2*j+2))-X(2*j-2)-X(2*j+4)+8)>>4);memcpy(x,t,n*4);}
static void cols(Im&a,int W,int w,int h,bool inv){vector<i32>b(h),t(h);for(int x=0;x<w;x++){for(int y=0;y<h;y++)b[y]=a[(size_t)y*W+x];inv?inv1(b.data(),h,t.data()):fwd1(b.data(),h,t.data());for(int y=0;y<h;y++)a[(size_t)y*W+x]=b[y];}}
static void dwt(Im&a,int H,int W){vector<i32>t(max(H,W));for(int l=0;l<3;l++){for(int y=0;y<H>>l;y++)fwd1(&a[(size_t)y*W],W>>l,t.data());cols(a,W,W>>l,H>>l,false);}}
static void idwt(Im&a,int H,int W){vector<i32>t(max(H,W));for(int l=2;l>=0;l--){cols(a,W,W>>l,H>>l,true);for(int y=0;y<H>>l;y++)inv1(&a[(size_t)y*W],W>>l,t.data());}}
// ---- adaptive binary arithmetic coder, 12-bit logistic mixing (integer)
static int SQ[4096],ST[4096];
static void tabs(){for(int i=0;i<4096;i++)SQ[i]=cl((int)lrint(4096/(1+exp(-(i-2048)/256.))),1,4095);int p=0;for(int v=-2047;v<=2047;v++){int s=SQ[v+2048];for(;p<=s;p++)ST[p]=v;}for(;p<4096;p++)ST[p]=2047;}
struct P2{u16 a=32768,b=32768;int st()const{return ST[(a+b)>>5];}void up(int y){int t=y?65535:0;a+=(t-a)/16;b+=(t-b)/128;}};
struct AC{vector<uint8_t>o;const uint8_t*in=0,*end=0;u32 x1=0,x2=~0u,x=0;bool dec=false;
  void start(const uint8_t*p,size_t n){dec=true;in=p;end=p+n;for(int i=0;i<4;i++)x=x<<8|(in<end?*in++:0);}
  int bit(int y,int p16){u32 m=x1+(u32)(((uint64_t)(x2-x1)*p16)>>16);if(dec)y=x<=m;if(y)x2=m;else x1=m+1;while(!((x1^x2)>>24)){if(dec)x=x<<8|(in<end?*in++:0);else o.push_back(x2>>24);x1<<=8;x2=x2<<8|255;}return y;}
  int raw(int v,int n){int r=0;for(int i=n-1;i>=0;i--)r=r*2+bit(v>>i&1,32768);return r;}
  void fin(){for(int i=0;i<4;i++){o.push_back(x1>>24);x1<<=8;}}};
static int K,TX,TY,ENT,STOP,DS,NEI,WB=10,CTX; static bool dec; static AC ac;
static int cbit(P2&p,int y){int q=cl((p.a+p.b)>>1,64,65472);y=ac.bit(y,q);p.up(y);return y;}
struct Mix{int w[3]={24000,24000,24000};};
static int mbit(P2&a,P2&b,P2&c,Mix&m,int y){int s[3]={a.st(),b.st(),c.st()};i64 t=0;for(int i=0;i<3;i++)t+=(i64)s[i]*m.w[i];int d=cl((int)(t>>16),-2047,2047),p=SQ[d+2048];
  y=ac.bit(y,cl(p*16,32,65504));int e=((y<<12)-p)*3;for(int i=0;i<3;i++)m.w[i]+=(s[i]*e+(1<<9))>>10;a.up(y);b.up(y);c.up(y);return y;}
// signed value with context of the local error level: Elias-gamma like, adaptive
struct SV{P2 u[16][24],m[24][2],s;int code(int v,int act){int c=min(15,lg(act));u32 z=v?(u32)abs(v)+0:0;int n=lg(z),k=0;while(cbit(u[c][min(k,23)],k<n))k++;if(!k)return 0;int r=1;for(int i=k-2;i>=0;i--){int b=z>>i&1;b=i==k-2?cbit(m[min(k,23)][0],b):i==k-3?cbit(m[min(k,23)][1],b):ac.bit(b,32768);r=r*2+b;}return cbit(s,v<0)?-r:r;}};
struct Sub{int x0,y0,l,sh,id;}; // Mallat position (in units of size>>l), level, standard weight
static const Sub SB[10]={{0,0,3,3,0},{1,0,3,3,1},{0,1,3,3,2},{1,1,3,2,3},{1,0,2,2,4},{0,1,2,2,5},{1,1,2,1,6},{1,0,1,1,7},{0,1,1,1,8},{1,1,1,0,9}};
static inline int qE(u32 t){static const int L[]={0,1,2,3,4,5,7,9,12,16,21,28,38,54};int k=0;while(k<13&&t>(u32)L[k])k++;return k;}
static inline int q5(u32 t){return t<2?0:t<4?1:t<8?2:t<16?3:t<32?4:t<64?5:6;}
struct Model{P2 z1[10][18][14][7],z2[10][18][14][7],z3[10][18][8][7],rf[10][3][14],sg[10][9];Mix mz[10][18];SV ll;};
// bit planes of all subbands, strips of 64 lines; coefficients end up exact down to plane STOP
static void planes(Im&c,int H,int W,const Im*R,int dy,int dx){
  static Model*M=0;if(!M||opt("RST",1)){delete M;M=new Model;}
  Im m(c.size(),0); // known magnitudes
  auto stop=[&](int s){return max(0,STOP-SB[s].sh);};
  for(int st=0;st<H;st+=64){ int he=min(H,st+64);
    {const int b=stop(0);int h0=st>>3,h1=he>>3,w=W>>3;for(int y=h0;y<h1;y++)for(int x=0;x<w;x++){i32*p=&c[(size_t)y*W+x];auto Q=[&](int yy,int xx){return m[(size_t)yy*W+xx];};
      int N=y?Q(y-1,x):x?Q(y,x-1):0,L=x?Q(y,x-1):N,D=y&&x?Q(y-1,x-1):N,P=D>=max(N,L)?min(N,L):D<=min(N,L)?max(N,L):N+L-D;static vector<int>er;if((int)er.size()!=w+2||!y&&!x)er.assign(w+2,64);
      int act=(er[x+1]*2+er[x+2]+er[x])>>0;int v=dec?0:(*p>>b);int e=M->ll.code(v-P,act);v=P+e;m[(size_t)y*W+x]=v;er[x+1]=abs(e);if(dec)*p=(v<<b)+(b?1<<(b-1):0);}}
    int pm[10]={0},top=0;for(int s=1;s<10;s++){auto&B=SB[s];int w=W>>B.l,mx=0;if(!dec)for(int y=st>>B.l;y<he>>B.l;y++)for(int x=0;x<w;x++)mx|=abs(c[(size_t)(B.y0*(H>>B.l)+y)*W+B.x0*w+x]);pm[s]=ac.raw(lg(mx),5);top=max(top,pm[s]+B.sh);}
    for(int p=top-1;p>=STOP;p--)for(int s=1;s<10;s++){auto&B=SB[s];int b=p-B.sh;if(b<0||b>=pm[s])continue;int w=W>>B.l,h=H>>B.l,sb=min(b,17);size_t base=(size_t)(B.y0*h)*W+B.x0*w;
      size_t pb=B.l<3?(size_t)(B.y0*(h>>1))*W+B.x0*(w>>1):0; const Im*RR=R;
      for(int y=st>>B.l;y<he>>B.l;y++)for(int x=0;x<w;x++){size_t i=base+(size_t)y*W+x;auto G=[&](int yy,int xx)->u32{return yy<0||xx<0||yy>=h||xx>=w?0:(u32)abs(m[base+(size_t)yy*W+xx]);};
        u32 cr=G(y,x-1)+G(y,x+1)+G(y-1,x)+G(y+1,x),di=G(y-1,x-1)+G(y-1,x+1)+G(y+1,x-1)+G(y+1,x+1);u32 E=2*cr+di;int qe=qE(E>>b);
        int k=m[i],v=dec?0:c[i],a=abs(v);
        if(!k){ u32 pr=B.l<3?(u32)abs(m[pb+(size_t)(y>>1)*W+(x>>1)]):(u32)0;
          // other subbands of this level already refined at this plane, and leftover of the previous band
          u32 o=0;if(CTX){for(int q=s-1;q>0&&SB[q].l==B.l;q--)o+=abs(m[(size_t)(SB[q].y0*h+y)*W+SB[q].x0*w+x]);}
          u32 r=0;if(RR){int Y=cl(y+((dy+(1<<B.l>>1))>>B.l),0,h-1),X=cl(x+((dx+(1<<B.l>>1))>>B.l),0,w-1);const i32*q=&(*RR)[base+(size_t)Y*W+X];r=2*abs(*q)+(X?abs(q[-1]):0)+(X<w-1?abs(q[1]):0)+(Y?abs(q[-W]):0)+(Y<h-1?abs(q[W]):0);r=r*2/3;}
          u32 F=0;if(x>1)F+=G(y,x-2);if(y>1)F+=G(y-2,x);F+=G(y,x+2)+G(y-1,x+2)+G(y-1,x-2)+G(y-2,x-1)+G(y-2,x+1);
          int y1=mbit(M->z1[s][sb][qe][q5((pr*4)>>b)],M->z2[s][sb][qe][q5(r>>b)],M->z3[s][sb][min(7,q5(F*2>>b))][q5((o*4)>>b)],M->mz[s][sb],dec?0:a>>b&1);
          if(y1){auto sn=[&](int yy,int xx){return yy<0||xx<0||yy>=h||xx>=w?1:1+(m[base+(size_t)yy*W+xx]>0)-(m[base+(size_t)yy*W+xx]<0);};int n=cbit(M->sg[s][sn(y,x-1)*3+sn(y-1,x)],v<0);m[i]=n?-(1<<b):1<<b;}
        }else{int d=min(2,lg(abs(k)>>(b+1))-1);int y1=cbit(M->rf[s][d][qe],a>>b&1);if(y1)m[i]+=k<0?-(1<<b):1<<b;}
      }}
  }
  for(int s=1;s<10;s++){auto&B=SB[s];int w=W>>B.l,h=H>>B.l,b=stop(s);for(int y=0;y<h;y++)for(int x=0;x<w;x++){size_t i=(size_t)(B.y0*h+y)*W+B.x0*w+x;i32 v=m[i];if(b&&v)v+=v<0?-(1<<(b-1)):1<<(b-1);if(dec||STOP)c[i]=v;}}
  if(!dec&&STOP){int b=stop(0);for(int y=0;y<H>>3;y++)for(int x=0;x<W>>3;x++)c[(size_t)y*W+x]=(m[(size_t)y*W+x]<<b)+(b?1<<(b-1):0);}
}
static void solve(vector<double>&A,vector<double>&b,int n,double*out){double tr=0;for(int i=0;i<n;i++)tr+=A[i*n+i];for(int i=0;i<n;i++)A[i*n+i]+=A[i*n+i]*3e-3+tr*1e-4/n+1e-3;
  for(int i=0;i<n;i++)for(int j=0;j<=i;j++){double t=A[i*n+j];for(int k=0;k<j;k++)t-=A[i*n+k]*A[j*n+k];A[i*n+j]=i==j?sqrt(max(t,1e-9)):t/A[j*n+j];}
  vector<double>y(n);for(int i=0;i<n;i++){double t=b[i];for(int k=0;k<i;k++)t-=A[i*n+k]*y[k];y[i]=t/A[i*n+i];}for(int i=n-1;i>=0;i--){double t=y[i];for(int k=i+1;k<n;k++)t-=A[k*n+i]*out[k];out[i]=t/A[i*n+i];}}
static double SE=0,wbits=0,obits=0;static int ITER,GATE,WLS,PS;static vector<int>wp[10][64];static SV wsv[2];
int main(int argc,char**v){dec=v[1][0]=='d';int Z,H0,W0;sscanf(v[3],"%dx%dx%d",&Z,&H0,&W0);string pre=v[4];K=opt("K",3);TX=opt("TX",640);TY=opt("TY",64);ENT=opt("ENT",1);STOP=opt("STOP",0);DS=opt("DS",512);PS=STOP>0?opt("PS",3):0;STOP+=PS;NEI=opt("NEI",5);CTX=opt("CTX",1);ITER=opt("ITER",1);GATE=opt("GATE",60);WLS=opt("WLS",0);WB=opt("WB",6);tabs();
  int H=(H0+7)/8*8,W=(W0+7)/8*8;vector<u16>a((size_t)Z*H0*W0);FILE*f=fopen(v[2],"rb");if(!f||fread(a.data(),2,a.size(),f)!=a.size())return 1;fclose(f);
  vector<int>sy(Z,0),sx(Z,0);{string s=v[2];s=s.substr(0,s.rfind('_'))+".sh";f=fopen(s.c_str(),"r");for(int z=0;z<Z&&f;z++)if(fscanf(f,"%d %d",&sy[z],&sx[z])!=2)break;if(f)fclose(f);}
  vector<uint8_t>in;if(dec){f=fopen((pre+".idc").c_str(),"rb");int ch;while((ch=fgetc(f))!=EOF)in.push_back(ch);fclose(f);ac.start(in.data(),in.size());}
  vector<Im>im(Z),rs(Z);bool ok=true;int mxr=0; // de-striped decoded bands, leftover coefficients
  for(int z=0;z<Z;z++){ Im x((size_t)H*W);if(!dec)for(int y=0;y<H;y++)for(int i=0;i<W;i++)x[(size_t)y*W+i]=a[((size_t)z*H0+min(y,H0-1))*W0+min(i,W0-1)];
    size_t b0=ac.o.size(); vector<Im>off;
    if(DS){SV sv;int lines=DS<0?H:DS;for(int y0=0;y0<H;y0+=lines){int y1=min(H,y0+lines);Im o(W,0);
        if(!dec){vector<double>c(W,0);vector<int>d(y1-y0);for(int i=1;i<W;i++){for(int y=y0;y<y1;y++)d[y-y0]=x[(size_t)y*W+i]-x[(size_t)y*W+i-1];size_t q=d.size()/4;nth_element(d.begin(),d.begin()+q,d.end());nth_element(d.begin()+q,d.end()-q-1,d.end());double s=0;for(size_t k=q;k<d.size()-q;k++)s+=d[k];c[i]=c[i-1]+s/(d.size()-2*q);}
          const int R=opt("DSR",24);for(int i=0;i<W;i++){double s=0;int n=0;for(int k=max(0,i-R);k<=min(W-1,i+R);k++)s+=c[k],n++;o[i]=(int)lrint(c[i]-s/n);}}
        int q=8;for(int i=0;i<W;i++){int pv=off.empty()?0:off.back()[i];int e=sv.code(o[i]-pv,q);o[i]=pv+e;q=(q*3+abs(e)*8)/4;}off.push_back(o);
        if(!dec)for(int y=y0;y<y1;y++)for(int i=0;i<W;i++)x[(size_t)y*W+i]-=o[i];}}
    obits+=(ac.o.size()-b0)*8.;b0=ac.o.size();
    int nr=min(z,K),NR=nr?NEI+nr-1+1:0;for(auto&q:wp)for(auto&t:q)t.clear();Im c,pr((size_t)H*W,0);if(!dec){c=x;if(PS)for(auto&t:c)t=t*(1<<PS);dwt(c,H,W);}
    if(nr){vector<Im>rc(nr);for(int r=0;r<nr;r++){int q=z-1-r,dy=sy[q]-sy[z],dx=sx[q]-sx[z];Im t((size_t)H*W);for(int y=0;y<H;y++)for(int i=0;i<W;i++)t[(size_t)y*W+i]=im[q][(size_t)cl(y+dy,0,H-1)*W+cl(i+dx,0,W-1)]*(1<<PS);dwt(t,H,W);rc[r]=t;}
      for(int s=0;s<10;s++){auto&B=SB[s];int w=W>>B.l,h=H>>B.l;size_t base=(size_t)(B.y0*h)*W+B.x0*w;int tw=TX>>B.l,th=TY>>B.l;
        for(int ty=0;ty<h;ty+=th)for(int tx=0;tx<w;tx+=tw){int n=NR;
          auto reg=[&](int y,int xx,i32*u){const i32*q=&rc[0][base+(size_t)y*W+xx];int k=0;u[k++]=*q;if(NEI>1){u[k++]=xx?q[-1]:*q;u[k++]=xx<w-1?q[1]:*q;u[k++]=y?q[-W]:*q;u[k++]=y<h-1?q[W]:*q;}if(NEI>5){u[k++]=y&&xx?q[-W-1]:*q;u[k++]=y&&xx<w-1?q[-W+1]:*q;u[k++]=y<h-1&&xx?q[W-1]:*q;u[k++]=y<h-1&&xx<w-1?q[W+1]:*q;}for(int r=1;r<nr;r++)u[k++]=rc[r][base+(size_t)y*W+xx];u[k++]=s?0:256;};
          vector<int>wi(n,0);i32 u[32];const int ye=min(h,ty+th),xe=min(w,tx+tw),hh=ye-ty,ww=xe-tx;auto&pw=wp[s][tx/tw];if((int)pw.size()!=n)pw.assign(n,0);
          if(!dec){ // robust fit: each pass weights samples by the inverse local error energy of the pass before
            vector<double>e(hh*ww),e0,o(n,0);double mean=0;for(int y=ty;y<ye;y++)for(int xx=tx;xx<xe;xx++)mean+=e[(y-ty)*ww+xx-tx]=c[base+(size_t)y*W+xx];mean/=hh*ww;if(!s)for(auto&t:e)t-=mean;
            auto loc=[&](const vector<double>&e,int y,int x){double t=0;int k=0;for(int a=max(0,y-1);a<=min(hh-1,y+1);a++)for(int b=max(0,x-1);b<=min(ww-1,x+1);b++)t+=fabs(e[a*ww+b]),k++;return t/k;};
            auto cost=[&](const vector<double>&e){double t=0;for(int y=0;y<hh;y++)for(int x=0;x<ww;x++)t+=log2(loc(e,y,x)+.4);return t;};e0=e;double c0=cost(e),cb=c0-GATE;
            for(int it=0;it<ITER;it++){vector<double>A(n*n,0),b(n,0);for(int y=ty;y<ye;y++)for(int xx=tx;xx<xe;xx++){reg(y,xx,u);double l=ITER>1||WLS?loc(e,y-ty,xx-tx):0,g=1/(1+l*l),t=(double)c[base+(size_t)y*W+xx]*g;for(int i=0;i<n;i++){double q=u[i]*g;for(int j=0;j<=i;j++)A[i*n+j]+=q*u[j];b[i]+=u[i]*t;}}
              solve(A,b,n,o.data());vector<int>wn(n);for(int i=0;i<n;i++)wn[i]=cl((int)lrint(o[i]*(1<<WB)),-(1<<14),(1<<14)-1);if(s)wn[n-1]=0;
              for(int y=ty;y<ye;y++)for(int xx=tx;xx<xe;xx++){reg(y,xx,u);double t=c[base+(size_t)y*W+xx];for(int i=0;i<n;i++)t-=wn[i]*(double)u[i]/(1<<WB);e[(y-ty)*ww+xx-tx]=t;}
              double q=cost(e);if(q<cb){cb=q;wi=wn;}}}
          int on=0;for(int t:wi)on|=t!=0;static P2 gp[10];on=cbit(gp[s],on);
          if(on)for(int i=0;i<n;i++){if(i==n-1&&s)continue;int d=wsv[s>0].code(wi[i]-pw[i],1<<min(i,NEI));wi[i]=pw[i]+d;}if(on)pw=wi;
          for(int y=ty;y<min(h,ty+th);y++)for(int xx=tx;xx<min(w,tx+tw);xx++){reg(y,xx,u);i64 t=0;for(int i=0;i<n;i++)t+=(i64)wi[i]*u[i];pr[base+(size_t)y*W+xx]=(i32)((t+(1<<(WB-1)))>>WB);}}}}
    wbits+=(ac.o.size()-b0)*8.;
    if(dec)c.assign((size_t)H*W,0);else for(size_t i=0;i<c.size();i++)c[i]-=pr[i];
    if(ENT)planes(c,H,W,z&&CTX?&rs[z-1]:0,z?sy[z-1]-sy[z]:0,z?sx[z-1]-sx[z]:0);
    else{string n=pre+"."+to_string(z);vector<int16_t>t((size_t)H*W);if(!dec){Im g=c;idwt(g,H,W);for(size_t i=0;i<g.size();i++){mxr=max(mxr,abs(g[i]));t[i]=cl(g[i],-32768,32767);}f=fopen((n+".img").c_str(),"wb");fwrite(t.data(),2,t.size(),f);fclose(f);}
      else{f=fopen((n+".dec").c_str(),"rb");if(!f||fread(t.data(),2,t.size(),f)!=t.size())return 1;fclose(f);for(size_t i=0;i<c.size();i++)c[i]=t[i];dwt(c,H,W);}}
    rs[z]=c; if(dec||STOP){for(size_t i=0;i<c.size();i++)c[i]+=pr[i];idwt(c,H,W);if(PS)for(auto&t:c)t=(t+(1<<PS>>1))>>PS;im[z]=c;}else im[z]=x;
    if(dec||STOP)for(int y=0;y<H0;y++)for(int i=0;i<W0;i++){int o=DS?off[y/(DS<0?H:DS)][i]:0,d=im[z][(size_t)y*W+i]+o,e=d-a[((size_t)z*H0+y)*W0+i];SE+=(double)e*e;if(e)ok=false;}
    if(z>K){im[z-1-K+0].clear();im[z-1-K].shrink_to_fit();}
  }
  double n=(double)Z*H0*W0;if(!dec){ac.fin();f=fopen((pre+".idc").c_str(),"wb");fwrite(ac.o.data(),1,ac.o.size(),f);fclose(f);printf("%s bits %.4f stripes %.4f weights %.4f rmse %.4f maxleft %d\n",v[4],ac.o.size()*8./n,obits/n,wbits/n,sqrt(SE/n),mxr);}
  else printf("%s %s rmse %.4f\n",v[4],ok?"RT_OK":"DIFF",sqrt(SE/n));}
