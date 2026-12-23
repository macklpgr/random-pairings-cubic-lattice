# (b): laws near a sheet model: (p, 1-p, crossing c) on sheet + eps * single noise matching or uniform; report S/delta^(1/6)
from rank_lib import M
import sys
idx={m:i for i,m in enumerate(M)}
A=idx[((0,2),(1,4),(3,5))];B=idx[((0,2),(1,5),(3,4))];C=idx[((0,2),(1,3),(4,5))]
for p,c in ((.5,0),(.5,.2),(.1,0),(.02,0)):
    for n in [-1]+[i for i in range(15) if i not in(A,B,C)]:
        if n>=0 and (p,c)!=(.5,0): continue
        for e in (4,7,10):
            eps=2.0**-e; w=[0]*15
            w[A]+=(1-c)*p*(1-eps);w[B]+=(1-c)*(1-p)*(1-eps);w[C]+=c*(1-eps)
            if n<0: w=[x+eps/15 for x in w]
            else: w[n]+=eps
            d=min(1-sum(w[i] for i in range(15) if q in M[i]) for q in [(a,b) for a in range(6) for b in range(a+1,6) if a//2!=b//2])
            print(f"N{n}_p{p}_c{c}_e{e}_d{d:.6f}",20,3000,*w)
# nearly straight x axis, planar rest
X=idx[((0,1),(2,4),(3,5))];Y=idx[((0,1),(2,5),(3,4))];Z=idx[((0,1),(2,3),(4,5))]
for c in (0,.3):
  for n in [-1]+[i for i in range(15) if i not in(X,Y,Z)]:
    if n>=0 and c: continue
    for e in (3,6,10):
        eps=2.0**-e;w=[0]*15
        w[X]+=(1-c)/2*(1-eps);w[Y]+=(1-c)/2*(1-eps);w[Z]+=c*(1-eps)
        if n<0:w=[x+eps/15 for x in w]
        else:w[n]+=eps
        d=min(1-sum(w[i] for i in range(15) if q in M[i]) for q in [(a,b) for a in range(6) for b in range(a+1,6) if a//2!=b//2])
        print(f"L{n}_c{c}_e{e}_d{d:.6f}",20,3000,*w)
