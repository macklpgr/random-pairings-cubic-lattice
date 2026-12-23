import itertools,sys
exec(open('rank.py').read().split('stat=')[0])
open('rank_lib.py','w').write("M="+repr(M)+"\n")
idx={m:i for i,m in enumerate(M)}
G=[]
for p in itertools.permutations(range(3)):
    for s in itertools.product((0,1),repeat=3):
        f=lambda a:2*p[a//2]+((a%2)^s[a//2])
        G.append([idx[tuple(sorted(tuple(sorted((f(a),f(b)))) for a,b in m))] for m in M])
def canon(t): return min(tuple(g[i] for i in t) for g in G)
def ok(t): 
    c=comps(frozenset(p for i in t for p in M[i])); return max(r for _,r in c)==3
def orb(k): return sorted({canon(t) for t in itertools.permutations(range(15),k) if ok(t)})
def line(tag,K,W,ws):
    w=[0]*15
    for i,x in ws:w[i]=x
    print(tag,K,W,*w)
mode=sys.argv[1]
if mode=='pairs':
    for t in orb(2):
        for e in (2,5,8,11):
            line(f"P{t[0]}-{t[1]}_e{e}",14+e if e>4 else 18,3000 if e<11 else 1200,[(t[0],1),(t[1],2.0**-e)])
if mode=='trip':
    o=orb(3);print(len(o),file=sys.stderr)
    for t in o:
        for nm,ws in (("aab",(1,1,2**-8)),("abc",(1,2**-5,2**-10)),("abb",(1,2**-8,2**-8))):
            if nm=="aab" and canon((t[1],t[0],t[2]))<t: continue
            if nm=="abb" and canon((t[0],t[2],t[1]))<t: continue
            line(f"T{nm}_{t[0]}-{t[1]}-{t[2]}",20,1500,list(zip(t,ws)))
