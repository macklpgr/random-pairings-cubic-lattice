# Simulations for Section 10

Evidence for the conjectures. Nothing here is used in a proof.

The 15 matchings are numbered 0 to 14 in lexicographic order, with ports 0 to 5 standing for +x, -x, +y, -y, +z, -z. S is the share of paths that have not closed.

| Folder | Contents |
|---|---|
| `scan` | All 32,767 sets of matchings up to symmetry, with equal weights (`scan.cpp`, `supports.csv`). A search over weights (`adv.cpp`, `adversary*.csv`). Laws near a planar model (`slaw.cpp`, `near_*.csv`). The uniform law (`surv.cpp`, `surv_*.csv`) |
| `small-weights` | `rank.py` sorts all sets into the cases of Proposition 10.1. `orient.py` counts the 192 oriented sets of Proposition 10.2. `gen.py`, `near.py` and `run.cpp` test 302 laws with very uneven weights or close to cases (i) and (ii). `ref.py` is a slow independent check of the simulator |
| `second-search` | An independent classification, simulator and search, with logs |

In `small-weights/*-results.txt` the columns are tag, K, number of paths, S after 2^(K-12), 2^(K-8), 2^(K-4) and 2^K steps, then S by starting axis. One law, `P4-13_e11`, was run separately with 800 paths to 2^20 steps and gave S = 1.000. The law with the smallest ratio in the paper, 0.57, is in `adv.txt`. Three runs of 2,500 paths to 2^21 steps gave S = 0.4996, 0.5076 and 0.5068.

The C++ files need C++17, for example `c++ -std=c++17 -O3 run.cpp -o run`. `rank.py` needs SymPy.
