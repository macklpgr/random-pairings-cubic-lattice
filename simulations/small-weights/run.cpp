// stdin lines: tag K walks w0..w14 ; prints S at 2^(K-12),2^(K-8),2^(K-4),2^K and per-axis S
#include "law.h"
#include <iostream>
#include <sstream>
int main(int c,char**v){int part=atoi(v[1]),np=atoi(v[2]);Matchings A(6);std::string l;int i=0;
 while(std::getline(std::cin,l)){if(i++%np!=part)continue;std::stringstream s(l);std::string t;int K,W;s>>t>>K>>W;double w[15];for(auto&x:w)s>>x;
  Law L;L.set(w);auto o=survive(L,A,K,W,12345+i);
  printf("%s %d %d %.4f %.4f %.4f %.4f  %.3f %.3f %.3f\n",t.c_str(),K,W,o.S[K-12],o.S[K-8],o.S[K-4],o.S[K],o.ax[0],o.ax[1],o.ax[2]);fflush(stdout);}}
