// Every support of an i.i.d. law on nearest-neighbour Z^3, up to the 48 cube symmetries, with equal weights.
// usage: scan K walks out.csv
#include "law.h"
#include <set>
#include <numeric>
int main(int c,char**v){int K=atoi(v[1]),W=atoi(v[2]);Matchings A(6);std::vector<std::vector<int>>G;int pm[3]={0,1,2};
 do for(int s=0;s<8;s++){std::vector<int>g(6);for(int i=0;i<3;i++)for(int b=0;b<2;b++)g[2*i+b]=2*pm[i]+(b^(s>>i&1));std::vector<int>q(15);for(int m=0;m<15;m++){std::vector<int>a(6);for(int i=0;i<6;i++)a[g[i]]=g[A.m[m][i]];q[m]=std::find(A.m.begin(),A.m.end(),a)-A.m.begin();}G.push_back(q);}while(std::next_permutation(pm,pm+3));
 FILE*f=fopen(v[3],"w");fprintf(f,"mask,size,orbit,oriented,cycle_rank_of_components,delta_min_nonopposite_pair,S_2^%d,S_2^%d,S_2^%d,axis_min_S,axis_max_S,local_exponent\n",K-6,K-3,K);int cnt=0;Timer t;
 for(int mask=1;mask<32768;mask++){std::set<int>orb;bool can=true;for(auto&q:G){int x=0;for(int m=0;m<15;m++)if(mask>>m&1)x|=1<<q[m];if(x<mask){can=false;break;}orb.insert(x);}if(!can)continue;cnt++;
  int id[6];std::iota(id,id+6,0);auto fd=[&](int x){while(id[x]!=x)x=id[x];return x;};int n=0;double w[15];for(int m=0;m<15;m++){w[m]=mask>>m&1;if(w[m]){n++;for(int i=0;i<6;i++){int a=fd(i),b=fd(A.m[m][i]);id[a]=b;}}}
  int jd[6];for(int i=0;i<6;i++)jd[i]=fd(i);std::vector<int>co(6);std::iota(co.begin(),co.end(),0);auto f2=[&](int x){while(co[x]!=x)x=co[x];return x;};for(int i=0;i<3;i++)co[f2(jd[2*i])]=f2(jd[2*i+1]);
  std::string rk;for(int r=0;r<6;r++)if(jd[r]==r&&f2(r)==r){int V=0,E=0;for(int q=0;q<6;q++)if(jd[q]==q&&f2(q)==r)V++;for(int i=0;i<3;i++)if(f2(jd[2*i])==r)E++;rk+=(rk.empty()?"":"+")+std::to_string(E-V+1);}
  // oriented (bipartite) test: colours with c(+i)!=c(-i), c(i)!=c(m(i))
  bool ori=true;{int col[6];std::fill(col,col+6,-1);for(int s=0;s<6;s++)if(col[s]<0){col[s]=0;std::vector<int>q{s};while(!q.empty()){int a=q.back();q.pop_back();std::vector<int>nb{a^1};for(int m=0;m<15;m++)if(w[m])nb.push_back(A.m[m][a]);for(int b:nb){if(col[b]<0){col[b]=!col[a];q.push_back(b);}else if(col[b]==col[a])ori=false;}}}}
  double del=1;for(int a=0;a<6;a++)for(int b=a+1;b<6;b++)if(b!=(a^1)){double z=0;for(int m=0;m<15;m++)if(w[m]&&A.m[m][a]!=b)z++;del=std::min(del,z/n);}
  Law L;L.set(w);auto o=survive(L,A,K,W,1000+mask);double s1=o.S[K-3],s2=o.S[K];
  fprintf(f,"%d,%d,%zu,%d,%s,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n",mask,n,orb.size(),ori,rk.c_str(),del,o.S[K-6],s1,s2,*std::min_element(o.ax,o.ax+3),*std::max_element(o.ax,o.ax+3),s2>0?log(s1/s2)/log(8.0):9.99);}
 fclose(f);fprintf(stderr,"orbits=%d t=%.0f\n",cnt,t.s());}
