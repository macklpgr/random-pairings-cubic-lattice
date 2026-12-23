// Survival, displacement and closing for the uniform law on Z^D. usage: surv D K seconds seed out.csv
// S_n = P(T>n), hazard, killed and conditional moments at n=2^k, k<=K. Eight interleaved walkers.
#include "lab.h"
int main(int c,char**v){int D=atoi(v[1]),K=atoi(v[2]);double sec=atof(v[3]);u64 seed=atoll(v[4]);
 int P=2*D;Matchings A(P);int M=A.M;std::vector<int8_t>tab(M*P);for(int m=0;m<M;m++)for(int d=0;d<P;d++)tab[m*P+d]=A.m[m][d^1];
 u64 dk[8],dx[8];const int B=64/D;for(int d=0;d<P;d++){u64 s=(d&1)?~0ull:1ull;dk[d]=s*CK[d/2];dx[d]=(d&1)?-(1ull<<(B*(d/2))):(1ull<<(B*(d/2)));}
 const u64 off=[&]{u64 o=0;for(int i=0;i<D;i++)o+=1ull<<(B*i+B-1);return o;}();
 const int W=8;u64 key[W],k0[W],pos[W],sd[W];int d[W],d0[W];u64 n[W];int lev[W];
 std::vector<double>al(K+1),r2(K+1),r4(K+1),r22(K+1),r44(K+1);std::vector<u64>cl(K+2);u64 walks=0;Rng R(seed);Timer t;
 // closed walkers contribute 0 to killed moments. cl[k] counts closings with 2^(k-1) < T <= 2^k
 auto start=[&](int w){sd[w]=R();key[w]=k0[w]=sd[w];d[w]=d0[w]=R.below(P);pos[w]=off;n[w]=0;lev[w]=0;};
 bool run[W];int alive=W;for(int w=0;w<W;w++){start(w);run[w]=true;}
 auto rec=[&](int w){int k=lev[w];double q=0;for(int i=0;i<D;i++){double x=(double)(i64)((pos[w]>>(B*i))&((1ull<<B)-1))-(double)(1ull<<(B-1));q+=x*x;}al[k]++;double a=q/ldexp(1,k);r2[k]+=a;r4[k]+=a*a;r22[k]+=a*a;r44[k]+=a*a*a*a;};
 auto fin=[&](int w){walks++;if(t.s()>sec){run[w]=false;alive--;}else start(w);};
 const u64 NM=1ull<<K;
 // advance all walkers in lock step in chunks up to next event
 while(alive){for(int w=0;w<W;w++)if(!run[w]){ // park: give a dummy walk that is ignored
     }
   u64 ch=1u<<16;for(int w=0;w<W;w++)if(run[w])ch=std::min(ch,(1ull<<lev[w])-n[w]);
   bool hit=false;u64 i=0;
   for(;i<ch&&!hit;i++){
     #pragma clang loop unroll(full)
     for(int w=0;w<W;w++){key[w]+=dk[d[w]];pos[w]+=dx[d[w]];d[w]=tab[mulhi(mix(key[w]),M)*P+d[w]];hit|=(key[w]==k0[w])&(d[w]==d0[w]);}
   }
   for(int w=0;w<W;w++)if(run[w]){n[w]+=i;
     if(key[w]==k0[w]&&d[w]==d0[w]){int k=0;while((1ull<<k)<n[w])k++;cl[k]++;fin(w);continue;}
     if(n[w]==(1ull<<lev[w])){rec(w);if(n[w]==NM){fin(w);continue;}lev[w]++;}
   }
   if(hit)for(int w=0;w<W;w++)if(!run[w]&&key[w]==k0[w])k0[w]^=1; // silence parked walkers
 }
 FILE*f=fopen(v[5],"w");fprintf(f,"D,n,walks,S_n,S_se,closed_in_(n/2;n],hazard_dyadic,hazard_se,killed_R2_over_n,killed_R2_se,cond_R2_over_n,cond_R2_se,kurtosis_R4_over_R2sq,kurt_se\n");
 double N=walks;for(int k=0;k<=K;k++){double S=al[k]/N,prev=k?al[k-1]:N,h=cl[k]/prev;double m2=r2[k]/N,s2=sqrt((r22[k]/N-m2*m2)/N);double a=al[k];double c2=r2[k]/a,cs=sqrt((r22[k]/a-c2*c2)/a),c4=r4[k]/a,k4=c4/(c2*c2);double v4=(r44[k]/a-c4*c4)/a;
  fprintf(f,"%d,%llu,%.0f,%.7f,%.7f,%llu,%.4e,%.1e,%.5f,%.5f,%.5f,%.5f,%.4f,%.4f\n",D,(1ull<<k),N,S,sqrt(S*(1-S)/N),(unsigned long long)cl[k],h,sqrt((double)cl[k])/prev,m2,s2,c2,cs,k4,sqrt(v4)/(c2*c2)+2*k4*cs/c2);}
 fclose(f);fprintf(stderr,"D=%d walks=%.0f time=%.1f\n",D,N,t.s());}
