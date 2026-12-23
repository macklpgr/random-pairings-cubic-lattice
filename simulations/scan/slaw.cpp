// Survival curves for listed laws. stdin lines: tag K walks w0..w14 [w0'..w14' = law on odd x+y]. usage: slaw seed out.csv
// output: tag, n, S_n, se (long format) and a line of killed displacement tensor at n=2^K
#include "law.h"
#include <iostream>
#include <sstream>
int main(int c,char**v){u64 seed=atoll(v[1]);Matchings A(6);FILE*f=fopen(v[2],"a");if(ftell(f)==0)fprintf(f,"tag,walks,n,S_n,se,R2_over_n_killed_at_end\n");std::string l;int k=0;
 while(std::getline(std::cin,l)){std::stringstream s(l);std::string tag;int K,W;s>>tag>>K>>W;std::vector<double>w;double x;while(s>>x)w.push_back(x);Law a,b;a.set(w.data());bool two=w.size()==30;if(two)b.set(w.data()+15);
  auto o=survive(a,A,K,W,seed+1000*k++,false,two?&b:nullptr);for(int j=0;j<=K;j++)fprintf(f,"%s,%d,%llu,%.6f,%.6f,%.4f\n",tag.c_str(),W,1ull<<j,o.S[j],sqrt(o.S[j]*(1-o.S[j])/W),j==K?o.rxx[0]+o.rxx[1]+o.rxx[2]:0.0);fflush(f);}fclose(f);}
