"""Constants and finite checks for "Infinite paths in random pairings of the cubic lattice".

Standard library only, one thread, under a minute.   python3 constants.py
Part 1 decides every numerical inequality used in the proof of Theorem A with
integers and fractions, rounding outward. No floating-point number enters a decision.
Part 2 tests the counting lemmas and the closed examples on small cases, exactly.
Part 2 is a check of the statements. It is not a part of the proof.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, isqrt
import random

DIG = 10**30


def up(x, n=8):
    """Decimal string, rounded up."""
    k = 10**n
    v = -((-Q(x) * k) // 1)
    return f"{v // k}.{v % k:0{n}d}"


def root_up(x):
    x = Q(x)
    n = isqrt(x.numerator * DIG * DIG // x.denominator) + 1
    assert Q(n, DIG) ** 2 > x
    return Q(n, DIG)


def _log12(x):
    """Enclose log x for 1 <= x <= 2 by 2 artanh((x-1)/(x+1)), 40 terms and a geometric tail."""
    z = (x - 1) / (x + 1)
    zz = z.numerator * DIG // z.denominator           # rounded down, error < 1/DIG
    lo, hi, plo, phi = 0, 0, zz, zz + 1
    for k in range(40):
        lo += 2 * plo // (2 * k + 1)
        hi += 2 * phi // (2 * k + 1) + 1
        plo = plo * zz // DIG * zz // DIG
        phi = (phi * (zz + 1) // DIG + 1) * (zz + 1) // DIG + 1
    return Q(lo, DIG), Q(hi, DIG) + Q(2, 81 * 3**81) * Q(9, 8)


LOG2 = _log12(Q(2))


def log(x):
    """(lower, upper) rational bounds for log x."""
    x, e = Q(x), 0
    while x >= 2:
        x, e = x / 2, e + 1
    while x < 1:
        x, e = x * 2, e - 1
    lo, hi = _log12(x)
    return lo + min(e * LOG2[0], e * LOG2[1]), hi + max(e * LOG2[0], e * LOG2[1])


# ---------------------------------------------------------------- parameters
a, q = Q(17, 25), Q(8, 25)              # a site is bad if a direction has >= aK inactive ports
B0 = Q(847, 1000)                       # smallest energy coefficient
rho, gamma = Q(9999, 10000), Q(4889, 100000)
b, theta = 9, Q(224, 1000)              # children per axis, contraction per level
m, h, R = 13200, 80, 2112               # side of a bottom cube, search window, flow length
w = 2 * h + 1
J0 = 30                                 # first height used


def C_up(K):
    return Q(154, 100) * Q(126, 100) * (root_up(6 * K + 1) + 6 * root_up(5 * K + 1))


def local_count():
    # sqrt(2) exp(1/12) < 1.54 and sqrt(pi/2) < 1.26, using pi < 22/7
    assert LOG2[1] / 2 + Q(1, 12) < log(Q(154, 100))[0]
    assert Q(11, 7) < Q(126, 100) ** 2
    print("(4.2), (4.3)  prefactors 1.54 and 1.26: ok")


def certificate():
    """Weights for (5.3) on the grid t_j = a j / 2048."""
    N, unit = 2048, 10**12
    d, u = [], []
    for j in range(N + 1):
        t, p = a * j / N, a * min(j + 1, N) / N
        d.append(max(0, (a * log(a / p)[0] + q * log(q / (1 - p))[0]) / 2 * unit // 1))
        u.append(max(0, q * log(1 / (1 - t))[0] / (4 * B0) * unit // 1))
    assert d[-1] == u[0] == 0 and d == sorted(d, reverse=True) and u == sorted(u)
    S = Q(unit, d[0])                   # running sum of the weights, rounded up
    for j in range(1, N + 1):
        S *= Q(d[j - 1] + u[j], d[j] + u[j])
        S = Q(-((-S * DIG) // 1), DIG)
    assert 1 / S > gamma
    print(f"(5.3)  1/V = {float(1 / S):.10f} > {float(gamma)}")


def currents():
    corr = root_up(12) / b**2 + 2 * root_up(3 * b) / b**3
    lift = root_up(Q(1, b)) + root_up(6) * corr
    assert lift**2 < theta
    print("(6.2)  squared lift norm <", up(lift**2), "< 0.224")
    eta = root_up(3 * b) / b**3
    assert Q(b - 1) + Q((b - 1) * (2 * b - 1), 6 * b) < Q(4 * b, 3)
    T = root_up(Q(52, 14)) + root_up(Q(b, 42) + Q(1, 3 * b)) \
        + 2 * root_up(5) * (Q(4, 14 * b) + Q(1, b * b))
    two = 1 + (root_up(Q(4 * b, 42) + T**2) + eta) ** 2
    assert two < 9
    print("(6.3)  two-child energy <", up(two), "< 9")
    # sqrt(2 theta) and sqrt(theta) enter through 1/(1-x): upper bounds are the safe side
    x, y = root_up(2 * theta), root_up(theta)
    gather = root_up(18) / (1 - x)
    anc = (root_up(3 * b) + 1) * (2 * theta) ** (J0 // 2) / (1 - y)
    assert gather + anc < 13
    print("(6.4)  gathering", up(gather), "+ ancestors", up(anc), "< 13")


def layer():
    part = sum(Q(4 * (2 * l + 3), 3 * (l + 1) * (l + 2) * (l + 3) ** 2) for l in range(100))
    plane = part + (Q(1, 101) + Q(1, 102)) / 2
    assert plane < Q(39, 100) and (Q(3, 4) + plane) / 2 < Q(57, 100)
    print("(7.2)  overlap <", up(plane), "< 0.39")
    p0 = Q(h, h + 2)
    assert 1 - Q(h + 1, (h + 2) * (h + 1) // 2) == p0
    d0 = 2 / (p0 * R * R)
    e0 = Q(5, 2) * m * d0 + Q(4, m)
    assert Q(7, 3) * m * d0 + Q(3, m) <= e0 and Q(1, m * m) < d0 and Q(142, 100) ** 2 > 2
    assert m // 6 - h - 1 >= R + 2 and m // 3 - 2 * h > 2 * (R + 2) and m >= R + 3
    out = []
    for name, E, k, B in (("I", Q(3, 4) / p0**2, 1, B0),
                          ("II", Q(2, 3) + Q(57, 100), 3, Q(1352, 1000)),
                          ("III", 1 + Q(57, 100), 3, Q(1685, 1000))):
        c = E + 2 * e0 + Q(338 * k, m) + 2 * (R + 2) * k * (d0 + Q(142, 100) * 13 / m**2)
        assert c < B
        print(f"(7.4)  type {name}: {up(c)} < {float(B)}")
        out.append((name, k, B))
    return out


def entropy(types):
    H = {"I": m**3, "II": 12 * m * (m * w) ** 3, "III": 18 * m * w**4}
    cap = {"I": Q(731, 1000), "II": Q(187, 1000), "III": Q(2, 1000)}

    def logs(K, C):
        for name, k, B in types:
            f = Q(b**6 * H[name], 2)
            yield name, log(f)[1] + k * (log(1 + C)[1] - K * rho * gamma * B0 / B)

    for name, v in logs(985, C_up(1000)):
        assert v < log(cap[name])[0]
        print(f"(8.1)  type {name}: log of the term {float(v):.6f} < log {float(cap[name])}")
    assert sum(cap.values()) == Q(92, 100)
    # each term decreases in K: 1/(2K) is below the smallest rate
    assert Q(1, 2 * 985) < rho * gamma * B0 / types[-1][2]
    # 20490000 * sum_{j>=30} 0.92^(2^j) < 1/2:  0.92^10 < 1/2 and 2^30 > 1000
    assert Q(92, 100) ** 10 < Q(1, 2) and 10000 * 2049 * Q(100, 8) / 2**100 < Q(1, 2)
    # remark: the same numbers at K = 984
    capa = {"I": Q(77, 100), "II": Q(20, 100), "III": Q(2, 1000)}
    ok = all(v < log(capa[n])[0] for n, v in logs(984, C_up(984)))
    assert ok and sum(capa.values()) < 1
    print("       Z(K) < 0.92 for K >= 985, and Z(984) < 0.972")


# ---------------------------------------------------------------- part 2
def matchings(P):
    if not P:
        yield ()
        return
    for i in range(1, len(P)):
        for r in matchings(P[1:i] + P[i + 1:]):
            yield ((P[0], P[i]),) + r


def det(A):
    A, s, n = [[Q(x) for x in r] for r in A], Q(1), len(A)
    for i in range(n):
        p = next((r for r in range(i, n) if A[r][i]), None)
        if p is None:
            return Q(0)
        if p != i:
            A[i], A[p], s = A[p], A[i], -s
        s *= A[i][i]
        for r in range(i + 1, n):
            c = A[r][i] / A[i][i]
            A[r] = [x - c * y for x, y in zip(A[r], A[i])]
    return s


def inverse(A):
    n, D = len(A), det(A)
    minor = lambda i, j: [r[:j] + r[j + 1:] for k, r in enumerate(A) if k != i]
    return [[(-1) ** (i + j) * det(minor(j, i)) / D for j in range(n)] for i in range(n)]


def small_networks(rounds=250, seed=2026):
    """Lemma 3.1, (3.3), (3.4) and (3.5): all matchings and orientations of random small networks."""
    R_, groups = random.Random(seed), 0
    for _ in range(rounds):
        n = R_.randint(1, 3)
        deg = [R_.choice((2, 4, 4)) for _ in range(n)]
        T = R_.choice((2, 4))
        stubs = [(x, i) for x in range(n) for i in range(deg[x])] + [(-1 - t, 0) for t in range(T)]
        R_.shuffle(stubs)
        mate = {}
        for s, t in zip(stubs[::2], stubs[1::2]):
            mate[s], mate[t] = t, s
        ports = [[(x, i) for i in range(deg[x])] for x in range(n)]
        classes = {}
        for ms in product(*[list(matchings(p)) for p in ports]):
            M = {}
            for s, t in (z for mm in ms for z in mm):
                M[s], M[t] = t, s
            paths, seen = [], set()
            for t in range(T):
                s = (-1 - t, 0)
                if s in seen:
                    continue
                P = []
                while True:
                    r = mate[s]
                    P.append((s, r))
                    if r[0] < 0:
                        break
                    s = M[r]
                seen |= {P[0][0], r}
                paths.append(P)
            for flips in product((0, 1), repeat=len(paths)):
                E = frozenset(e if not f else e[::-1] for f, P in zip(flips, paths) for e in P)
                classes.setdefault(E, []).append(M)
        for E, Ms in classes.items():
            k = {}
            for s, _r in E:
                if s[0] >= 0:
                    k[s[0]] = k.get(s[0], 0) + 1
            V = sorted(k)
            if not V:
                continue
            groups += 1
            L = [[(k[x] if x == y else 0) - sum(s[0] == x and r[0] == y for s, r in E)
                  for y in V] for x in V]
            free = 1
            for x in range(n):
                for j in range(deg[x] - 2 * k.get(x, 0) - 1, 0, -2):
                    free *= j
            count = det(L) * free
            for x in V:
                count *= factorial(k[x] - 1)
            assert count == len(Ms)                                       # Lemma 3.1
            Li, out = inverse(L), {s: r for s, r in E}
            for size in range(1, len(V) + 1):
                for S in combinations(V, size):
                    mean, arms = [[Q(0)] * size for _ in S], Q(0)
                    for M in Ms:
                        F = [[k[x] if x == y else 0 for y in S] for x in S]
                        ell = 0
                        for s in out:
                            if s[0] in S:
                                r = out[s]
                                while r[0] >= 0 and r[0] not in S:
                                    r = out[M[r]]
                                if r[0] < 0:
                                    ell += 2
                                else:
                                    F[S.index(s[0])][S.index(r[0])] -= 1
                        Fi = inverse(F)
                        for i in range(size):
                            for j in range(size):
                                mean[i][j] += Fi[i][j] / len(Ms)
                        assert size * size <= ell * sum(map(sum, Fi))     # (3.5), w = 1
                        arms += Q(1, ell) / len(Ms)
                    idx = [V.index(x) for x in S]
                    for i in range(size):
                        for j in range(size):
                            assert mean[i][j] <= Li[idx[i]][idx[j]]       # (3.3)
                    assert arms <= sum(Li[i][j] for i in idx for j in idx) / size**2
    print(f"small networks: Lemmas 3.1, 3.3 and 3.4 exact on {groups} active graphs, no failure")


def closed_examples():
    e = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    neg = lambda v: tuple(-x for x in v)
    add = lambda u, v: tuple(x + y for x, y in zip(u, v))
    X, Y, Z = e
    mk = lambda *pr: {s: t for x, y in pr for s, t in ((x, y), (y, x))}
    even = mk((X, Y), (neg(X), Z), (neg(Y), neg(Z)))
    odd = mk((X, neg(Y)), (neg(X), Z), (Y, neg(Z)))

    def loop(x, p, rule, cap):
        """Sites on the path leaving x by p, or None if it is still open after cap steps."""
        start, sites, s = (x, p), [], p
        while True:
            sites.append(x)
            x = add(x, s)
            s = rule(x)[neg(s)]
            if (x, s) == start:
                return sites
            if len(sites) > cap:
                return None

    base = lambda x: odd if (x[0] + x[1]) % 2 else even
    for x in ((0, 0, 0), (1, 0, 0)):
        near = set()
        for p in even:
            s = loop(x, p, base, 50)
            assert len(s) == len(set(s)) == 6
            near |= set(s)
        assert len(near) - 1 <= 15
    print("two-colour law: every base path is a hexagon, at most", len(near) - 1, "neighbours")

    ports = [v for u in e for v in (u, neg(u))]
    Ms = [mk(*mm) for mm in matchings(ports)]
    for u in product((0, 1), repeat=3):
        if any(u):
            col = lambda x: sum(s * t for s, t in zip(u, x)) % 2
            reps = [(0, 0, 0), next(v for v in e if col(v))]
            n = sum(all(loop(x, p, lambda y: (A, B)[col(y)], 30) for x in reps for p in ports)
                    for A in Ms for B in Ms)
            assert (n > 0) == (sum(u) % 2 == 0)
            print(f"period 2, u = {u}: {n} closing pairs of matchings")

    # Theorem D: splittings into zero-sum groups
    bcc = [(1, 1, 1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1)]
    assert tuple(map(sum, zip(*bcc))) == (0, 0, 0)
    half = [v for v in product(range(-3, 4), repeat=3) if v > (0, 0, 0)]
    pos = lambda v: v if v > (0, 0, 0) else neg(v)
    R_ = random.Random(1)

    def attempt():
        left, groups = set(half), []
        while left:
            best = None
            for v in R_.sample(sorted(left), min(12, len(left))):     # most constrained first
                c = [(x, pos(add(v, x if s > 0 else neg(x)))) for x in left if x != v
                     for s in (1, -1)]
                c = [t for t in c if t[1] in left and t[1] not in (v, t[0])]
                if best is None or len(c) < len(best[1]):
                    best = (v, c)
            v, c = best
            if not c:
                return None
            g = (v,) + R_.choice(c)
            groups.append(g)
            left -= set(g)
        return groups

    for tries in range(1, 20000):
        g = attempt()
        if g:
            break
    assert g and sorted(v for t in g for v in t) == sorted(half)
    assert all(any(add(add(x, y if s > 0 else neg(y)), z if t > 0 else neg(z)) == (0, 0, 0)
                   for s in (1, -1) for t in (1, -1)) for x, y, z in g)
    print(f"steps in [-3,3]^3: {len(half)} axes split into {len(g)} zero-sum triples",
          f"(attempt {tries}), at most {6 * len(g)} neighbours")
    # c <= (1/3) / (1/2)^(1/6): sixth power is 2/729
    assert Q(374, 1000) ** 6 < Q(2, 729) < Q(375, 1000) ** 6
    print("strong conjecture: (1/3) 2^(1/6) lies between 0.374 and 0.375")


if __name__ == "__main__":
    local_count()
    certificate()
    currents()
    entropy(layer())
    small_networks()
    closed_examples()
    print("all checks passed")
