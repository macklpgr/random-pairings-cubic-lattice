// Adversarial search: minimise S_{2^K}(w) over laws with P(pair not matched) >= delta0 for each of the 12 non-opposite port pairs
// (these 12 conditions keep the law a distance away from the twelve known planar closed families).
// (1+lambda) evolution in log-weights with common random numbers. usage: adv delta0 K walks seconds seed start(random|planar) out.csv [ratio]
// with "ratio" the objective is S_{2^K}/S_{2^{K-4}} instead: it looks for laws whose survival is still falling at large scale
#include "law.h"
int main(int c,char**v){double d0=atof(v[1]);int K=atoi(v[2]),W=atoi(v[3]);double sec=atof(v[4]);Rng R(atoll(v[5]));std::string st=v[6];bool ratio=c>8;Matchings A(6);
 auto delta=[&](const std::vector<double>&w,int&pa,int&pb){double t=0;for(double x:w)t+=x;double best=2;for(int a=0;a<6;a++)for(int b=a+1;b<6;b++)if(b!=(a^1)){double z=0;for(int m=0;m<15;m++)if(A.m[m][a]!=b)z+=w[m];if(z/t<best){best=z/t;pa=a;pb=b;}}return best;};
 auto fix=[&](std::vector<double>&w){double t=0;for(double&x:w){x=std::max(x,0.0);t+=x;}for(double&x:w)x/=t;for(int it=0;it<200;it++){int a,b;double d=delta(w,a,b);if(d>=d0-1e-9)break;for(int m=0;m<15;m++)if(A.m[m][a]!=b)w[m]=d>0?w[m]*d0/d:d0/12;else w[m]*=(1-d0)/(1-d);double t2=0;for(double x:w)t2+=x;for(double&x:w)x/=t2;}
  };
 auto gs=[&]{return sqrt(-2*log(1-R.u()))*cos(2*M_PI*R.u());};
 Timer t;std::vector<double>gb;double gv=9;int ev=0,rs=0;
 while(t.s()<sec){rs++;std::vector<double>w(15);if(st=="planar"){for(auto&x:w)x=1e-3*R.u();w[4]=w[5]=0.5;}else for(auto&x:w)x=exp(3*gs());fix(w);
  auto val=[&](const std::vector<double>&q,int wk,u64 sd){Law L;L.set(q.data());ev++;auto o=survive(L,A,K,wk,sd);return ratio?o.S[K]/std::max(1e-9,o.S[K-4]):o.S[K];};
  double best=val(w,W/4,1);if(st!="planar")for(int i=0;i<30&&t.s()<sec;i++){std::vector<double>q(15);for(auto&x:q)x=exp(3*gs());fix(q);double z=val(q,W/4,1);if(z<best){best=z;w=q;}}
  best=val(w,W,7);double sg=1;int fail=0;u64 sd=7;int gen=0;
  while(t.s()<sec&&fail<45){gen++;if(gen%25==0){sd++;best=val(w,W,sd);}auto q=w;int mode=R.below(3);if(mode==0){for(auto&x:q)x=(x+1e-5)*exp(sg*gs()*0.5);}else if(mode==1){int i=R.below(15);q[i]=(q[i]+1e-4)*exp(3*sg*gs());}else{int i=R.below(15),j=R.below(15);double z=q[i]*R.u();q[i]-=z;q[j]+=z;}
   fix(q);double z=val(q,W,sd);if(z<best){best=z;w=q;fail=0;sg=std::min(2.0,sg*1.2);}else{fail++;sg=std::max(0.05,sg*0.97);}}
  double fin=val(w,4*W,991+rs);if(fin<gv){gv=fin;gb=w;}}
 Law L;L.set(gb.data());auto o=survive(L,A,K+4,4*W,31337);int a,b;double d=delta(gb,a,b);
 FILE*f=fopen(v[7],"a");if(ftell(f)==0){fprintf(f,"delta0,start,K,evals,restarts,delta,S_2^(K-8),S_2^(K-4),S_2^K,S_2^(K+4),walks_final");for(int i=0;i<15;i++)fprintf(f,",w%d",i);fprintf(f,"\n");}
 fprintf(f,"%.4f,%s,%d,%d,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%d",d0,(st+(ratio?"_ratio":"")).c_str(),K,ev,rs,d,o.S[K-8],o.S[K-4],o.S[K],o.S[K+4],4*W);for(double x:gb)fprintf(f,",%.5f",x);fprintf(f,"\n");fclose(f);}
