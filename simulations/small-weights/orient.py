import itertools
exec(open('rank.py').read().split('stat=')[0])
sup=set()
for s in itertools.product((0,1),repeat=2):
    out={0+0,2+s[0],4+s[1]}
    A=[k for k in range(15) if all((a in out)!=(b in out) for a,b in M[k])]
    assert len(A)==6
    for r in range(1,7):
        for c in itertools.combinations(A,r): sup.add(c)
def three(S): return not any(all(p in M[k] for k in S) for p in M[S[0]])
print(len(sup), sum(three(c) for c in sup))
