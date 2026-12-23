import csv,collections,sys
R=list(csv.DictReader(open(sys.argv[1])))
print("orbits",len(R),"supports",sum(int(r['orbit']) for r in R))
c=collections.defaultdict(list)
for r in R: c[(r['cycle_rank_of_components'],r['oriented'])].append(r)
cols=[k for k in R[0] if k.startswith('S_2')]
for k in sorted(c):
    v=c[k]; print(k,"orbits",len(v),"supports",sum(int(r['orbit']) for r in v),"min S_end %.4f"%min(float(r[cols[2]]) for r in v),"max local exponent %.4f"%max(float(r['local_exponent']) for r in v))
print("\nrank-3 non-oriented, smallest final survival:")
w=[r for r in R if r['cycle_rank_of_components']=='3']
for r in sorted(w,key=lambda r:float(r[cols[2]]))[:12]: print({k:r[k] for k in ('mask','size','oriented','delta_min_nonopposite_pair',*cols,'local_exponent')})
print("largest local exponent:")
for r in sorted(w,key=lambda r:-float(r['local_exponent']))[:12]: print({k:r[k] for k in ('mask','size','oriented','delta_min_nonopposite_pair',*cols,'local_exponent')})
