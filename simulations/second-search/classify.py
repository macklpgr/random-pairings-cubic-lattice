# ports 0..5 = +x,-x,+y,-y,+z,-z ; opposite = p^1
import itertools
from collections import Counter
from math import gcd
def pm(l):
    if not l: yield (); return
    a=l[0]
    for b in l[1:]:
        r=[c for c in l if c not in(a,b)]
        for m in pm(r): yield ((a,b),)+m
M=list(pm(list(range(6)))); assert len(M)==15
vec=lambda p: tuple((1 if p%2==0 else -1) if i==p//2 else 0 for i in range(3))
add=lambda a,b:tuple(x+y for x,y in zip(a,b)); neg=lambda a:tuple(-x for x in a)
def hnf(gens):  # integer row reduce -> (rank, |det| of pivots)
    g=[list(v) for v in gens if any(v)]; r=0; det=1
    for c in range(3):
        while True:
            nz=[i for i in range(r,len(g)) if g[i][c]]
            if not nz: break
            k=min(nz,key=lambda i:abs(g[i][c])); g[r],g[k]=g[k],g[r]
            done=True
            for i in range(r+1,len(g)):
                q=g[i][c]//g[r][c]
                if q: g[i]=[a-q*b for a,b in zip(g[i],g[r])]
                if g[i][c]: done=False
            if done: det*=abs(g[r][c]); r+=1; break
    return r,det
def lat(nodes,arcs): # undirected potential, returns (components:list of (nodes,rank,index))
    adj={n:[] for n in nodes}
    for a,b,v in arcs: adj[a].append((b,v)); adj[b].append((a,neg(v)))
    seen={}; out=[]
    for s in nodes:
        if s in seen: continue
        seen[s]=(0,0,0); st=[s]; comp=[s]; g=[]
        while st:
            a=st.pop()
            for b,v in adj[a]:
                w=add(seen[a],v)
                if b not in seen: seen[b]=w; st.append(b); comp.append(b)
                else: g.append(add(w,neg(seen[b])))
        out.append((frozenset(comp),)+hnf(g))
    return out
base=lambda p: (0,0,0) if p%2==0 else vec(p)   # edge index position of port p at site 0
allpairs=list(itertools.combinations(range(6),2))
def analyse(S):
    ms=[M[i] for i in range(15) if S>>i&1]
    common=set(ms[0]).intersection(*ms[1:]) if len(ms)>1 else set(ms[0])
    P=set(p for m in ms for p in m)
    perp=any(a^1!=b for a,b in common); opp=any(a^1==b for a,b in common)
    med=lat(range(3),[(a//2,b//2,add(base(b),neg(base(a)))) for a,b in P])
    conn=len(med)==1 and med[0][1:]==(3,1)
    arcs=[]
    for a,b in P:
        arcs.append((a^1,b,vec(b))); arcs.append((b^1,a,vec(a)))
    cl=lat(range(6),arcs)  # doubly stochastic => weak comps = strong classes
    return perp,opp,conn,med,cl
if __name__=="__main__":
    C=Counter(); T=Counter(); O=Counter(); rk=Counter(); ex={}
    for S in range(1,1<<15):
        perp,opp,conn,med,cl=analyse(S)
        t=(perp,opp,conn); C[t]+=1; ex.setdefault(t,S)
        anti=[c for c in cl if not any(d^1 in c[0] for d in c[0])]
        kind="ALL" if len(anti)==len(cl) else ("SOME" if anti else "NONE")
        T[(t,kind)]+=1
        rk[(t,kind,tuple(sorted((len(c[0]),c[1]) for c in cl)))]+=1
    print("(perp locked, opp locked, medial connected):count");[print(k,v,[M[i] for i in range(15) if ex[k]>>i&1][:3]) for k,v in C.items()]
    print("monotone:");[print(k,v) for k,v in sorted(T.items(),key=str)]
    print("kinds total",Counter({k:sum(v for a,v in T.items() if a[1]==k) for k in("ALL","SOME","NONE")}))
    print("classes (size,rank of cycle displacement):");[print(k,v) for k,v in sorted(rk.items(),key=str)]
