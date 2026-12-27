// Software side of rawz: strip statistics from the core -> parameters for the strip after next. Runs on the ARM.
#pragma once
#include <cstdint>
#include <cmath>
#include <vector>
#include <algorithm>
using namespace std;typedef int32_t i32;static inline int cl(int v,int a,int b){return v<a?a:v>b?b:v;}
enum{RZ_NC=32,RZ_NS=16,RZ_SMIN=4};
struct Par{vector<i32>w;vector<int>tab;}; // tab entry: raw low bits <<4 | scale
struct Sta{vector<int64_t>m,s;};
static int tabent(int s){s-=RZ_SMIN;int k=0;s=max(s,0);while(s>=RZ_NS){s-=4;k++;}return min(k,7)<<4|s;}
// software side (runs on the ARM): statistics of a strip -> parameters
static void fit(const Sta&st,Par&p,int NT){for(int t=0;t<NT;t++){const int64_t*q=&st.m[t*20];double L[5][6],tr=0;int k=0;for(int i=0;i<5;i++)for(int j=0;j<=i;j++)L[i][j]=L[j][i]=(double)q[k++];for(int i=0;i<5;i++)L[i][5]=(double)q[k++],tr+=L[i][i];
   if(tr<=0)continue;for(int i=0;i<5;i++)L[i][i]+=L[i][i]*.01+tr*2e-4+1;for(int i=0;i<5;i++)for(int k=0;k<5;k++)if(k!=i){double z=L[k][i]/L[i][i];for(int j=i;j<6;j++)L[k][j]-=z*L[i][j];}
   for(int i=0;i<5;i++)p.w[t*5+i]=cl((int)lrint(L[i][5]/L[i][i]*128),-255,255);}
  for(int c=0;c<RZ_NC;c++)if(st.s[c*2+1]>=4)p.tab[c]=tabent((int)lrint(4*log2(max((double)st.s[c*2]/st.s[c*2+1]/8,.1)/.14)));}
static void par_init(Par&p,int NT){static const int d[5]={0,40,-30,12,8};p.w.resize(NT*5);for(int i=0;i<NT*5;i++)p.w[i]=d[i%5];p.tab.clear();for(int i=0;i<RZ_NC;i++)p.tab.push_back(tabent(2*i-4));}
