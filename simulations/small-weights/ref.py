# independent slow check: explicit dictionary environment
import random,sys
from rank_lib import M
def surv(w,n,walks,seed):
    R=random.Random(seed);ok=0
    for _ in range(walks):
        env={};d0=R.randrange(6);x=[0,0,0];d=d0;alive=True
        for _ in range(n):
            x[d//2]+=1-2*(d%2);t=tuple(x)
            if t not in env:
                m=R.choices(M,w)[0];q=[0]*6
                for a,b in m:q[a]=b;q[b]=a
                env[t]=q
            d=env[t][d^1]
            if d==d0 and t==(0,0,0): alive=False;break
        ok+=alive
    return ok/walks
