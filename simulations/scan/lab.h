// Lazily revealed i.i.d. matching environment. The matching at vertex v is a hash of (seed, v), so no memory is needed.
// Ports: 2i = +e_i, 2i+1 = -e_i. A walker state is (key of vertex, port d it is about to leave by).
#pragma once
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <vector>
#include <string>
#include <chrono>
#include <algorithm>
typedef uint64_t u64; typedef unsigned __int128 u128; typedef int64_t i64;
static const u64 CK[4]={0x9E3779B97F4A7C15ull,0xC2B2AE3D27D4EB4Full,0x165667B19E3779F9ull,0xD6E8FEB86659FD93ull};
static inline u64 mix(u64 z){z^=z>>30;z*=0xbf58476d1ce4e5b9ull;z^=z>>27;z*=0x94d049bb133111ebull;return z^(z>>31);}
static inline u64 mulhi(u64 a,u64 b){return (u64)(((u128)a*b)>>64);}
struct Rng{u64 s;Rng(u64 a):s(mix(a*0x9E3779B97F4A7C15ull+77)){}u64 operator()(){return mix(s+=0x9E3779B97F4A7C15ull);}double u(){return ((*this)()>>11)*(1.0/9007199254740992.0);}int below(int n){return (int)mulhi((*this)(),n);}};
struct Matchings{int P,M;std::vector<std::vector<int>>m; // all perfect matchings of P ports, in lexicographic order
 void rec(std::vector<int>&a){int i=0;while(i<P&&a[i]>=0)i++;if(i==P){m.push_back(a);return;}for(int j=i+1;j<P;j++)if(a[j]<0){a[i]=j;a[j]=i;rec(a);a[i]=a[j]=-1;}}
 Matchings(int p):P(p){std::vector<int>a(P,-1);rec(a);M=m.size();}};
struct Timer{std::chrono::steady_clock::time_point t=std::chrono::steady_clock::now();double s(){return std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();}};
