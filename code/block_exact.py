"""Exact block avoidance probability q_k as a rational function of N = n-1.

The walk of Section 3: the first direction is prescribed, every later
direction is uniform among the d-1 coordinates different from the previous
one, and each step replaces the active coordinate by a uniform different
value.  Given the direction sequence, each coordinate performs a simple
random walk on K_n observed at its update times.  For a coordinate with M
updates we enumerate its equality pattern (a restricted growth string of
length M+1 with no two consecutive entries equal); a pattern with b distinct
values has probability (N)_{b-1}/N^M, where (N)_j is the falling factorial.
The block has no repeated vertex iff the k+1 positions, read off from the
patterns, are distinct.  This gives q_k = R(N)/N^k with a polynomial R.

We check that 1 - q_k = Gamma_k/N^2 + O(N^-3) (no N^0 or N^-1 term), with
Gamma_k = sum_{l=4}^k (k-l+1)(d-1)^{2-l}; since 1/N^2 = 1/n^2 + O(n^-3), this is
the statement that the n^-2 coefficient of 1-q_k is exactly Gamma_k.
Output: data/block_exact_out.txt
"""
import sys
from fractions import Fraction as F


def rgs_no_repeat(length):
    """Restricted growth strings of given length with no equal neighbours."""
    out = []

    def rec(seq, mx):
        if len(seq) == length:
            out.append((tuple(seq), mx+1))
            return
        for v in range(mx+2):
            if v != seq[-1]:
                rec(seq+[v], max(mx, v))
    rec([0], 0)
    return out


def falling_poly(j):
    """Coefficients (low to high) of N(N-1)...(N-j+1)."""
    poly = [F(1)]
    for i in range(j):
        new = [F(0)]*(len(poly)+1)
        for e, co in enumerate(poly):
            new[e+1] += co
            new[e] -= i*co
        poly = new
    return poly


def pmul(a, b):
    out = [F(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i+j] += x*y
    return out


def canonical_directions(k, d):
    """Canonical direction sequences (labels in order of first use) with weights."""
    res = []

    def rec(seq, r):
        if len(seq) == k:
            w = 1
            for i in range(1, r):
                w *= (d-i)
            res.append((tuple(seq), w))
            return
        for v in range(min(r+1, d)):
            if v != seq[-1]:
                rec(seq+[v], max(r, v+1))
    rec([0], 1)
    return res


PAT = {}


def patterns(M):
    if M not in PAT:
        PAT[M] = [(p, falling_poly(b-1)) for p, b in rgs_no_repeat(M+1)]
    return PAT[M]


def q_poly(k, d):
    R = [F(0)]*(k+1)
    total_w = (d-1)**(k-1)
    for dirs, w in canonical_directions(k, d):
        r = max(dirs)+1
        counts = [dirs.count(i) for i in range(r)]
        # label index of each coordinate at each time 0..k
        idx = [[0]*(k+1) for _ in range(r)]
        for t in range(1, k+1):
            for i in range(r):
                idx[i][t] = idx[i][t-1] + (1 if dirs[t-1] == i else 0)
        acc = [F(0)]*(k+1)

        def rec(i, chosen, poly):
            if i == r:
                pos = set()
                for t in range(k+1):
                    pos.add(tuple(chosen[j][idx[j][t]] for j in range(r)))
                if len(pos) == k+1:
                    for e, co in enumerate(poly):
                        acc[e] += co
                return
            for pat, fp in patterns(counts[i]):
                rec(i+1, chosen+[pat], pmul(poly, fp))
        rec(0, [], [F(1)])
        for e, co in enumerate(acc):
            R[e] += F(w, total_w)*co
    return R  # q_k = sum_e R[e] N^e / N^k


def Bk(k, d):
    return sum(F(k-l+1, (d-1)**(l-2)) for l in range(4, k+1))


out = []
for (k, d) in [(4, 4), (5, 3), (5, 4), (5, 7), (6, 4), (6, 7), (7, 4), (7, 7), (8, 5), (8, 7), (9, 7), (10, 7), (11, 7)]:
    R = q_poly(k, d)
    R += [F(0)]*(k+1-len(R))
    # 1 - q_k = (N^k - R(N))/N^k ; coefficient of N^{-j} is that of N^{k-j}
    diff = [-x for x in R]
    diff[k] += 1
    c0, c1, c2, c3 = diff[k], diff[k-1], diff[k-2], diff[k-3]
    assert c0 == 0 and c1 == 0 and c2 == Bk(k, d), (k, d, c0, c1, c2, Bk(k, d))
    # exact value at n = 10^5 and the n^-3 behaviour
    N = 10**5 - 1
    val = sum(diff[e]*F(N)**e for e in range(k+1))/F(N)**k
    n = N+1
    out.append('k=%d d=%d: 1-q_k = Gamma_k/N^2 + (%s)/N^3 + ...,  Gamma_k = %s;  n^2(1-q_k) at n=1e5: %.8f'
               % (k, d, c3, Bk(k, d), float(n*n*val)))
    print(out[-1], flush=True)
with open(sys.argv[1] if len(sys.argv) > 1 else 'data/block_exact_out.txt', 'w') as fh:
    fh.write('\n'.join(out)+'\n')
