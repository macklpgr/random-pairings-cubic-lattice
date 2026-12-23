from classify import *
import subprocess
kind={}
for S in range(1,1<<15):
    p,o,c,med,cl=analyse(S)
    kind[S]= c and len(cl)==1
mins=[S for S in kind if kind[S] and not any(kind.get(S&~(1<<i),False) for i in range(15) if S>>i&1)]
# orbits under 48 signed perms
idx={frozenset(m):i for i,m in enumerate(M)}
G=[]
for pr in itertools.permutations(range(3)):
    for s in itertools.product((0,1),repeat=3):
        f=[2*pr[p//2]+((p&1)^s[p//2]) for p in range(6)]
        G.append([idx[frozenset(tuple(sorted((f[a],f[b]))) for a,b in m)] for m in M])
def canon(S): return min(sum(1<<g[i] for i in range(15) if S>>i&1) for g in G)
print("minimal non-oriented supports (iii):",Counter(bin(S).count('1') for S in mins))
reps=sorted(set(map(canon,mins))); print("orbits",len(reps))
print("all (iii) non-oriented orbits:",len(set(canon(S) for S in kind if kind[S])))
inp="\n".join(" ".join(str(S>>i&1) for i in range(15)) for S in reps)
out=subprocess.run(["./walk","20000","16","1"],input=inp,capture_output=True,text=True).stdout.splitlines()
for S,l in zip(reps,out): print(S,[" ".join("+-"[a&1]+"xyz"[a//2]+"+-"[b&1]+"xyz"[b//2] for a,b in M[i]) for i in range(15) if S>>i&1],l)
