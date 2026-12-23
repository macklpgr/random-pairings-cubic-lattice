import sys,random,subprocess,math
from classify import M,analyse
seed=int(sys.argv[1]); random.seed(seed)
def delta(w):
    t=sum(w); d=1
    for a in range(6):
        for b in range(a+1,6):
            if a^1!=b: d=min(d,1-sum(x for x,m in zip(w,M) if (a,b) in m)/t)
    return d
def norm(w): t=sum(w); return [x/t for x in w]
def ok(w):
    S=sum(1<<i for i in range(15) if w[i]>0); p,o,c,med,cl=analyse(S); return c and len(cl)==1
def ev(ws,N,K,sd):
    out=subprocess.run(["./walk",str(N),str(K),str(sd)],input="\n".join(" ".join("%.10g"%x for x in w) for w in ws),capture_output=True,text=True).stdout.splitlines()
    r=[]
    for l in out:
        t=l.split(); s=list(map(float,t[3:t.index("axes")])); r.append(s)
    return r
def rnd():
    while 1:
        k=random.choice([2,3,3,4,4,5,6,8,15]); depth=random.choice([1,2,3,4])
        w=[0]*15
        for i in random.sample(range(15),k): w[i]=10**(-depth*random.random())
        if ok(w): return norm(w)
def mut(w):
    while 1:
        v=[x*math.exp(random.gauss(0,.5)) if x>0 and random.random()<.6 else x for x in w]
        r=random.random(); i=random.randrange(15)
        if r<.2: v[i]=0
        elif r<.35: v[i]=10**(-4*random.random())
        if sum(v)<=0: continue
        v=norm(v); v=[x if x>1e-5 else 0 for x in v]
        if sum(v)>0 and ok(v) and delta(v)>2e-4: return v
def show(w): return " ".join("%d:%.4g"%(i,x) for i,x in enumerate(w) if x>0)
mode=sys.argv[2]  # ratio | S (delta>=0.05) 
score=(lambda s,w:s[-1]/delta(w)**(1/6)) if mode=="ratio" else (lambda s,w:s[-1] if delta(w)>=.05 else 9)
pop=[w for w in (rnd() for _ in range(1200)) if delta(w)>2e-4]
r=ev(pop,200,14,seed); P=sorted(zip([score(s,w) for s,w in zip(r,pop)],pop))
print("random stage: quantiles",[round(P[int(q*len(P))][0],3) for q in(0,.01,.1,.5)],flush=True)
P=P[:30]
for g in range(12):
    ch=[mut(random.choice(P)[1]) for _ in range(90)]+[w for _,w in P]
    r=ev(ch,1000,14,seed*1000+g); P=sorted(zip([score(s,w) for s,w in zip(r,ch)],ch))[:30]
    print(g,round(P[0][0],3),round(P[-1][0],3),show(P[0][1]),flush=True)
ch=[w for _,w in P[:10]]
for s,w in zip(ev(ch,4000,18,seed+777),ch): print("final",round(s[-1]/delta(w)**(1/6),3),"delta %.4g"%delta(w),s,show(w),flush=True)
