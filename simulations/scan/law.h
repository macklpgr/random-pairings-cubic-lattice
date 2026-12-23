// survival for an arbitrary i.i.d. law on nearest-neighbour Z^3 (weights of the 15 matchings, lexicographic order)
#pragma once
#include "lab.h"
struct Law{uint32_t thr[16];uint8_t al[16];static const int M=15;
 void set(const double*w){double t=0;for(int i=0;i<M;i++)t+=w[i];double p[15];std::vector<int>lo,hi;for(int i=0;i<M;i++){p[i]=w[i]/t*M;(p[i]<1?lo:hi).push_back(i);thr[i]=~0u;al[i]=i;}
  while(!lo.empty()&&!hi.empty()){int a=lo.back(),b=hi.back();lo.pop_back();thr[a]=(uint32_t)(std::min(1.0,std::max(0.0,p[a]))*4294967295.0);al[a]=b;p[b]-=1-p[a];if(p[b]<1){hi.pop_back();lo.push_back(b);}}}
 inline int operator()(u64 h)const{int i=(int)mulhi(h,M);return (uint32_t)h<=thr[i]&&thr[i]?i:al[i];}};
struct SurvOut{std::vector<double>S;double ax[3];double rxx[6];}; // S[k]=P(T>2^k); ax = final survival by start axis; rxx = killed displacement tensor/n
static SurvOut survive(const Law&L,const Matchings&A,int K,int walks,u64 seed,bool usepar=false,const Law*L2=nullptr){
 static int8_t tab[15*6];static bool in=false;if(!in){for(int m=0;m<15;m++)for(int d=0;d<6;d++)tab[m*6+d]=A.m[m][d^1];in=true;}
 // optional two-colour law: L on x+y even, L2 on x+y odd; the colour is carried in the key-independent bit par
 SurvOut o;o.S.assign(K+1,0);double an[3]={0,0,0};for(int i=0;i<3;i++)o.ax[i]=0;for(int i=0;i<6;i++)o.rxx[i]=0;
 u64 dk[6],dx[6];for(int d=0;d<6;d++){dk[d]=(d&1)?-CK[d/2]:CK[d/2];dx[d]=(d&1)?-(1ull<<(21*(d/2))):(1ull<<(21*(d/2)));}const u64 off=(1ull<<20)|(1ull<<41)|(1ull<<62);
 const int W=8;u64 key[W],k0[W],pos[W],n[W];int d[W],d0[W],lev[W],pr[W],pr0[W];bool run[W];Rng R(seed);int started=0,alive=0;
 auto st=[&](int w){if(started<walks){key[w]=k0[w]=R();d[w]=d0[w]=started%6;pos[w]=off;n[w]=0;lev[w]=0;pr[w]=pr0[w]=(started/6)&1;run[w]=true;an[d0[w]/2]++;started++;alive++;}else{run[w]=false;key[w]=k0[w]=R();d[w]=0;d0[w]=7;pr[w]=0;pr0[w]=0;pos[w]=off;}};
 for(int w=0;w<W;w++)st(w);
 while(alive){u64 ch=1u<<16;for(int w=0;w<W;w++)if(run[w])ch=std::min(ch,(1ull<<lev[w])-n[w]);bool hit=false;u64 i=0;
  if(!L2)for(;i<ch&&!hit;i++)for(int w=0;w<W;w++){key[w]+=dk[d[w]];pos[w]+=dx[d[w]];d[w]=tab[L(mix(key[w]))*6+d[w]];hit|=(key[w]==k0[w])&(d[w]==d0[w]);}
  else for(;i<ch&&!hit;i++)for(int w=0;w<W;w++){key[w]+=dk[d[w]];pos[w]+=dx[d[w]];pr[w]^=d[w]<4;u64 h=mix(key[w]);d[w]=tab[(pr[w]?(*L2)(h):L(h))*6+d[w]];hit|=(key[w]==k0[w])&(d[w]==d0[w]);}
  for(int w=0;w<W;w++)if(run[w]){n[w]+=i;if(key[w]==k0[w]&&d[w]==d0[w]){alive--;st(w);continue;}
   if(n[w]==(1ull<<lev[w])){o.S[lev[w]]++;if(lev[w]==K){double x[3];for(int j=0;j<3;j++)x[j]=(double)((pos[w]>>(21*j))&0x1FFFFF)-1048576.0;double z=ldexp(1,K);o.rxx[0]+=x[0]*x[0]/z;o.rxx[1]+=x[1]*x[1]/z;o.rxx[2]+=x[2]*x[2]/z;o.rxx[3]+=x[0]*x[1]/z;o.rxx[4]+=x[0]*x[2]/z;o.rxx[5]+=x[1]*x[2]/z;o.ax[d0[w]/2]++;alive--;st(w);continue;}lev[w]++;}}}
 for(auto&s:o.S)s/=walks;for(int j=0;j<3;j++)o.ax[j]/=std::max(1.0,an[j]);for(int j=0;j<6;j++)o.rxx[j]/=walks;return o;}
