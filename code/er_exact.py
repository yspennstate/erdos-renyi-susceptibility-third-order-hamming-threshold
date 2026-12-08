"""Exact expected root-component size S(n,c) of G(n,c/n), compared with f+g/n+h/n^2.

Breadth-first exploration: state (s, a) = (vertices seen, vertices active).
Processing one active vertex reveals X ~ Bin(n-s, c/n) new vertices, so
(s, a) -> (s+X, a-1+X); the component size is s when a reaches 0.
All transition weights are positive, so there is no cancellation; we use
mpmath with 50 digits.  Mass reaching s >= K is dropped; the dropped part of
S is at most (K + 1/(1-rho)) rho^(K-1), rho = c e^(1-c) (Chernoff bound of
Lemma 2.4), and this bound is printed.  Run with python3.13 (mpmath).
Output: data/er_exact_out.txt
"""
import sys
from mpmath import mp, mpf, exp

mp.dps = 50


def S_truncated(n, c, K):
    p = c/n
    q = 1-p
    # dp[s][a]
    dp = [[mpf(0)]*(K+1) for _ in range(K+1)]
    dp[1][1] = mpf(1)
    total = mpf(0)
    for s in range(1, K):
        N = n-s
        pmf = [q**N]
        for x in range(0, K-s-1):
            pmf.append(pmf[-1]*(N-x)/(x+1)*p/q)
        for a in range(s, 0, -1):
            w = dp[s][a]
            if w == 0:
                continue
            for x, px in enumerate(pmf):
                s2 = s+x
                if s2 >= K:
                    break
                dp[s2][a-1+x] += w*px
        total += s*dp[s][0]
    return total


def f(c): return 1/(1-c)
def g(c): return c*(c**3-2*c**2+2*c-2)/(2*(1-c)**4)
def h(c): return c**2*(24+6*c**3-16*c**4+8*c**5-c**6)/(12*(1-c)**7)


out = []
for (num, den, K) in [(1, 7, 60), (1, 4, 90), (1, 3, 130)]:
    c = mpf(num)/den
    rho = c*exp(1-c)
    tail = (K+1/(1-rho))*rho**(K-1)
    out.append('c = %d/%d, K = %d, rigorous truncation bound %.2e, h(c) = %s'
               % (num, den, K, float(tail), mp.nstr(h(c), 12)))
    for n in (500, 2000, 8000, 32000):
        S = S_truncated(n, c, K)
        r2 = n**2*(S-f(c)-g(c)/n)
        r3 = n**3*(S-f(c)-g(c)/n-h(c)/n**2)
        out.append('  n = %6d  n^2(S-f-g/n) = %s   n^3(S-f-g/n-h/n^2) = %s   n^3*tail = %.1e'
                   % (n, mp.nstr(r2, 12), mp.nstr(r3, 10), float(n**3*tail)))
        print(out[-1], flush=True)
print('\n'.join(out))
with open(sys.argv[1] if len(sys.argv) > 1 else 'data/er_exact_out.txt', 'w') as fh:
    fh.write('\n'.join(out)+'\n')
