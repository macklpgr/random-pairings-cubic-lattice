// stdin lines: 15 weights. args: N log2max seed. out: survival at 2^k, k=4,6,.. and by start axis at max; mean R^2 at max of survivors
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
static int M[15][6];int nm=0;
static void gen(int*m){int a=0;while(a<6&&m[a]>=0)a++;if(a==6){for(int i=0;i<6;i++)M[nm][i]=m[i];nm++;return;}
 for(int b=a+1;b<6;b++)if(m[b]<0){m[a]=b;m[b]=a;gen(m);m[a]=m[b]=-1;}}
static inline uint64_t mix(uint64_t h){h^=h>>30;h*=0xbf58476d1ce4e5b9ULL;h^=h>>27;h*=0x94d049bb133111ebULL;h^=h>>31;return h;}
int main(int c,char**v){int m[6]={-1,-1,-1,-1,-1,-1};gen(m);long N=atol(v[1]);int K=atoi(v[2]);uint64_t seed=strtoull(v[3],0,10);
 double w[15];
 for(;;){double t=0;for(int i=0;i<15;i++)if(scanf("%lf",w+i)!=1)return 0;else t+=w[i];
  uint64_t th[15];double cu=0;int ids[15],n=0;for(int i=0;i<15;i++)if(w[i]>0){cu+=w[i]/t;ids[n]=i;th[n++]=cu>=1-1e-15?UINT64_MAX:(uint64_t)(cu*18446744073709549568.0);}th[n-1]=UINT64_MAX;
  long surv[40]={0},ax[3]={0};long minl=0;double r2=0;
  for(long j=0;j<N;j++){uint64_t s=mix(seed*0x9E3779B97F4A7C15ULL+j+12345);int32_t x=0,y=0,z=0;int p0=j%6,p=p0;long T=1L<<K,l=0;
   // leave origin through p0; closed when about to leave origin via p0 again
   for(;;){int d=(p&1)?-1:1;if(p<2)x+=d;else if(p<4)y+=d;else z+=d;int q=p^1;l++;
    uint64_t h=mix(s^mix(((uint64_t)(uint32_t)x|((uint64_t)(uint32_t)y<<32))*0x9E3779B97F4A7C15ULL+(uint64_t)(uint32_t)z*0xD6E8FEB86659FD93ULL));
    int i=0;while(h>th[i])i++;p=M[ids[i]][q];
    if(p==p0&&!x&&!y&&!z)break; if(l>=T)break;}
   int cl=(p==p0&&!x&&!y&&!z);if(cl&&(!minl||l<minl))minl=l;
   for(int k=4;k<=K;k++)if(!cl||l>(1L<<k))surv[k]++;
   if(!cl){ax[p0/2]++;r2+=(double)x*x+(double)y*y+(double)z*z;}}
  printf("minloop %ld surv",minl);for(int k=4;k<=K;k+=2)printf(" %.4f",(double)surv[k]/N);
  printf(" axes %.3f %.3f %.3f R2/n %.3g\n",3.*ax[0]/N,3.*ax[1]/N,3.*ax[2]/N,surv[K]?r2/surv[K]/(1L<<K):0);fflush(stdout);}
}
