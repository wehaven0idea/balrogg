// Drives the Verilog core with a frame, runs the software side (rawz_fit.h) and writes a file that must equal the model's.
#include "Vrawz.h"
#include "verilated.h"
#include "rawz_fit.h"
#include <cstdio>
#include <cstdlib>
#ifndef BWP
#define BWP 2
#endif
typedef uint32_t u32;typedef uint16_t u16;
struct BW{vector<u32>w;uint64_t a=0;int n=0;void put(u32 v,int c){a=a<<c|v;n+=c;if(n>=32){n-=32;w.push_back((u32)(a>>n));a&=((uint64_t)1<<n)-1;}}void flush(){w.push_back(n?(u32)(a<<(32-n)):0);a=0;n=0;}};
static Vrawz*t;static uint64_t cyc=0;
int main(int c,char**v){int Z,H,W;sscanf(v[2],"%dx%dx%d",&Z,&H,&W);int stall=c>4?atoi(v[4]):0,frames=c>5?atoi(v[5]):1;vector<u16>a((size_t)Z*H*W);FILE*f=fopen(v[1],"rb");if(fread(a.data(),2,a.size(),f)!=a.size())return 1;fclose(f);int m=0,D=8;for(u16 q:a)m=max<int>(m,q);while(m>>D)D++;
 int NT=((W-1)>>9)+1,NS=(H+63)/64,CR=16;t=new Vrawz;auto tick=[&]{t->clk=0;t->eval();t->clk=1;t->eval();cyc++;};t->rst=1;tick();tick();t->rst=0;srand(1);
 for(int fr=0;fr<frames;fr++){ // software clears both statistics banks, then starts
  for(int q=0;q<(2<<(BWP+8));q++){t->q_rd=1;t->q_addr=q;tick();}t->q_rd=0;tick();tick();
  t->cfg_w=W;t->cfg_z=Z;t->cfg_h=H;t->cfg_d=D;t->cfg_cr=CR;t->start=1;tick();t->start=0;
  vector<vector<Par>>ps(NS+3,vector<Par>(Z));vector<vector<u32>>pk(1);
  // small software thread: one bus operation per clock
  struct Op{int k,a,d;};vector<Op>ops;size_t oi=0;int fitted=0;vector<Sta>st(Z);int rq[3]={-1,-1,-1};int rs=-1;size_t rc=0,rt=0;
  auto load=[&](int s){for(int z=0;z<Z;z++){for(int k=0;k<NT;k++)for(int i=0;i<5;i++)ops.push_back({0,(s&1)<<(BWP+7)|z<<6|k<<3|i,ps[s][z].w[k*5+i]&511});for(int i=0;i<32;i++)ops.push_back({0,(s&1)<<(BWP+7)|1<<(BWP+6)|z<<6|i,ps[s][z].tab[i]});}ops.push_back({1,0,0});};
  for(int s=0;s<2;s++)for(auto&p:ps[s])par_init(p,NT);load(0);load(1);
  size_t i=0,N=a.size();int x=0,y=0,z=0;uint64_t c0=cyc,idle=0;bool done=false;
  while(!done){
   t->p_we=t->p_commit=0;if(oi<ops.size()){auto&o=ops[oi++];if(o.k==0){t->p_we=1;t->p_addr=o.a;t->p_data=o.d;}else t->p_commit=1;}
   t->q_rd=0;int rqn=-1;
   if(rs<0&&(int)t->q_strips>fitted&&fitted+2<NS){rs=fitted;rc=rt=0;for(auto&s:st){s.m.assign(NT*20,0);s.s.assign(64,0);}}
   size_t tot=(size_t)Z*256;if(rs>=0&&rc<tot){t->q_rd=1;t->q_addr=(rs&1)<<(BWP+8)|rc;rqn=rc++;}
   bool sv=i<N&&!(stall&&rand()%100<stall);t->s_valid=sv;t->s_data=i<N?a[((size_t)z*H+y)*W+x]:0;t->m_ready=!(stall&&rand()%100<stall);
   t->clk=0;t->eval();bool ac=sv&&t->s_ready;if(!ac&&i<N)idle++;if(t->m_valid&&t->m_ready){pk.back().push_back(t->m_data);if(t->m_last){if((int)pk.size()==NS)done=true;else pk.emplace_back();}}
   t->clk=1;t->eval();cyc++;
   if(ac){i++;if(++x==W){x=0;if(++z==Z){z=0;y++;}}}
   if(rq[0]>=0){int q=rq[0],b=q>>8,tl=q>>5&7,ix=q&31;int64_t d=(int32_t)t->q_data;if(ix<20){if(tl<NT)st[b].m[tl*20+ix]=d;}else if(ix<28)st[b].s[tl*8+ix-20]=d;rt++;}
   rq[0]=rqn;
   if(rs>=0&&rt==tot){ps[rs+2]=ps[rs+1];for(int b=0;b<Z;b++)fit(st[b],ps[rs+2][b],NT);load(rs+2);fitted++;rs=-1;}
   if(cyc-c0>N*20+100000){printf("TIMEOUT at %zu of %zu strips %d\n",i,N,(int)pk.size());return 1;}
  }
  while(t->busy)tick();printf("frame %d: %zu samples, %llu clocks, %llu input waits\n",fr,N,(unsigned long long)(cyc-c0),(unsigned long long)idle);
  if(fr==frames-1){vector<u32>out={(u32)Z<<16|(u32)H,(u32)D<<16|(u32)W,(u32)CR,0};for(int s=0;s<NS;s++){BW b;for(int z=0;z<Z;z++){for(int q:ps[s][z].w)b.put(q+256,9);for(int q:ps[s][z].tab)b.put(q,7);}b.flush();out.insert(out.end(),b.w.begin(),b.w.end());out.push_back(pk[s].size());out.insert(out.end(),pk[s].begin(),pk[s].end());}
   f=fopen(v[3],"wb");fwrite(out.data(),4,out.size(),f);fclose(f);}
 }}
