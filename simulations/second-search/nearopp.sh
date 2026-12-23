law(){ python3 - "$@" <<'P'
import sys
eps=float(sys.argv[1]); w=[0]*15; w[11]=w[14]=(1-eps)/2
ids=[int(i) for i in sys.argv[2].split(",")]
for i in ids: w[i]+=eps/len(ids)
print(*w)
P
}
for s in 12 0 3 12,5 1,2,3,4,5,6,7,8,9,10,12,13; do for e in 0.1 0.01 0.001 0.0003; do echo -n "pert $s eps $e : "; law $e $s | ./walk 1500 20 5; done; done
