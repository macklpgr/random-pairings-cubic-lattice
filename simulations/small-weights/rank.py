# exact: which supports confine paths to lower-dimensional pieces?
import itertools, collections
from sympy import Matrix
P=range(6) # port 2i=+i, 2i+1=-i
def pm(l):
    if not l: yield (); return
    a=l[0]
    for b in l[1:]:
        r=[c for c in l if c not in(a,b)]
        for m in pm(r): yield ((a,b),)+m
M=list(pm(list(P))); assert len(M)==15
opp=lambda a,b:a//2==b//2
def e(i,s=1): v=[0,0,0]; v[i]=s; return tuple(v)
def loc(p): i=p//2; return (i,(0,0,0) if p%2==0 else e(i,-1))
from functools import lru_cache
@lru_cache(None)
def comps(pairs):
    # quotient graph on 3 edge classes, voltages
    adj=collections.defaultdict(list)
    for a,b in pairs:
        (i,u),(j,w)=loc(a),loc(b); d=tuple(w[k]-u[k] for k in range(3))
        adj[i].append((j,d)); adj[j].append((i,tuple(-x for x in d)))
    seen={};out=[]
    for s in range(3):
        if s in seen: continue
        seen[s]=(0,0,0); st=[s]; gens=[]; cl=[s]
        while st:
            i=st.pop()
            for j,d in adj[i]:
                t=tuple(seen[i][k]+d[k] for k in range(3))
                if j not in seen: seen[j]=t; st.append(j); cl.append(j)
                else:
                    g=tuple(t[k]-seen[j][k] for k in range(3))
                    if any(g): gens.append(g)
        r=Matrix(gens).rank() if gens else 0
        out.append((tuple(sorted(cl)),r))
    return tuple(out)
stat=collections.Counter(); low=collections.defaultdict(list)
for mask in range(1,1<<15):
    S=[M[k] for k in range(15) if mask>>k&1]
    pairs=frozenset(p for m in S for p in m)
    always=[p for p in S[0] if all(p in m for m in S)]
    d0=any(not opp(*p) for p in always)
    c=comps(pairs); rk=tuple(sorted(r for _,r in c))
    stat[(('delta=0' if d0 else 'delta>0'),len(always),rk)]+=1
    if not d0 and max(rk)<3: low[rk].append(mask)
for k,v in sorted(stat.items()): print(k,v)
print("delta>0, no rank-3 component:")
for rk,l in low.items():
    print(rk,len(l),[ [M[k] for k in range(15) if m>>k&1] for m in l[:3]])
