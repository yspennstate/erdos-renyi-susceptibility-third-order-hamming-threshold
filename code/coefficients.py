"""Symbolic checks for the paper (run with python3.13 and sympy).

1. Counts N(k,s) of connected labelled graphs with k vertices and k-1+s edges,
   computed exactly from the exponential formula, are compared with the
   coefficients of the generating functions W_0, W_1, W_2 of Lemma 2.2.
2. f, g, h of Theorem 1.3 are computed from the moment formula L_s(P) in the proof of Theorem 1.3.
3. g is compared with Theorem 1.2 (1.15) of Federico-van der Hofstad-
   den Hollander-Hulshof after the change of parameter lambda = c(n-1)/n.
4. The equation (d-1)(S-1)=1 is solved order by order for c = 1/d + A/n + B/n^2;
   A and B are compared with a(d) and b(d) of Theorem 1.1.
5. a(d) is compared with the second term of their Theorem 1.1 rewritten in
   powers of 1/n; the bound of Theorem 1.1 is rewritten in powers of 1/m.
6. Gamma_k and its limit; numerical values at d = 7.
Output: data/coefficients_out.txt
"""
import sympy as sp
from fractions import Fraction
from math import comb, factorial

T, c, k, d, n, m, x = sp.symbols('T c k d n m x', positive=True)

# ---------------------------------------------------------------- 1. counts
KMAX = 12
# all graphs: sum_k (1+y)^{C(k,2)} z^k/k!, y marks edges; connected = log.
# Work with polynomials in y (lists of ints) and Fraction coefficients in z.
def polymul(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                out[i+j] += ai*bj
    return out

def polyadd(a, b, s=1):
    out = [0]*max(len(a), len(b))
    for i, ai in enumerate(a):
        out[i] += ai
    for j, bj in enumerate(b):
        out[j] += s*bj
    return out

G = [[comb(comb(kk, 2), e) for e in range(comb(kk, 2)+1)] for kk in range(KMAX+1)]
# connected counts C[k] (polynomial in y) via C_k = G_k - sum_{j<k} C(k-1,j-1) C_j G_{k-j}
Cn = [None]*(KMAX+1)
for kk in range(1, KMAX+1):
    acc = G[kk][:]
    for j in range(1, kk):
        acc = polyadd(acc, [comb(kk-1, j-1)*v for v in polymul(Cn[j], G[kk-j])], -1)
    Cn[kk] = acc

def N(kk, s):
    e = kk-1+s
    return Cn[kk][e] if 0 <= e < len(Cn[kk]) else 0

z = sp.symbols('z')
Tser = sum(sp.Integer(j)**(j-1)*z**j/sp.factorial(j) for j in range(1, KMAX+2))
W = [T - T**2/2,
     (-sp.log(1-T) - T - T**2/2)/2,
     T**4*(6-T)/(24*(1-T)**3)]
lines = []
for s in range(3):
    ser = sp.series(W[s].subs(T, Tser), z, 0, KMAX+1).removeO()
    for kk in range(1, KMAX+1):
        coeff = sp.nsimplify(ser.coeff(z, kk)*sp.factorial(kk))
        assert coeff == N(kk, s), (s, kk, coeff, N(kk, s))
    lines.append('W_%d matches N(k,%d) for k<=%d: %s' % (s, s, KMAX, [N(kk, s) for kk in range(1, KMAX+1)]))
assert all(N(kk, 0) == kk**(kk-2) for kk in range(1, KMAX+1))

# ---------------------------------------------------------------- 2. f, g, h
def moment(s, P):
    """L_s(P) = c^{s-1} sum_k k^2 P(k) N(k,s) z^k/k! at T=c, with D = T/(1-T) d/dT."""
    poly = sp.Poly(sp.expand(k**2*P), k)
    deriv = W[s]
    value = 0
    for i in range(poly.degree()+1):
        value += poly.coeff_monomial(k**i)*deriv
        deriv = sp.simplify(T/(1-T)*sp.diff(deriv, T))
    return sp.factor(sp.simplify(c**(s-1)*value.subs(T, c)))

def AB(s):
    M = (k**2+3*k)/2 - 1 + s
    A = -k*(k-1)/2 - k*c**2/2 + c*M
    B = -k*(k-1)*(2*k-1)/12 - k*c**3/3 + c**2*M/2
    return sp.expand(A), sp.expand(B)

# check A_s, B_s against a direct series of log R
for s in range(3):
    M = (k**2+3*k)/2 - 1 + s
    A, B = AB(s)
    # sum_{i<k} log(1-i/n) to order n^-2, plus (kn-M) log(1-c/n) + ck
    eps = sp.symbols('eps')
    logR = (-(k*(k-1)/2)*eps - (k*(k-1)*(2*k-1)/6)/2*eps**2
            + sp.series((k/eps - M)*sp.log(1-c*eps), eps, 0, 3).removeO() + c*k)
    logR = sp.expand(logR)
    assert sp.simplify(logR.coeff(eps, 1) - A) == 0 and sp.simplify(logR.coeff(eps, 2) - B) == 0
lines.append('A_s, B_s agree with the series of log R for s=0,1,2')

A0, B0 = AB(0)
A1, _ = AB(1)
f = moment(0, sp.Integer(1))
g = sp.factor(moment(0, A0) + moment(1, sp.Integer(1)))
h = sp.factor(moment(0, B0 + A0**2/2) + moment(1, A1) + moment(2, sp.Integer(1)))
f_cl = 1/(1-c)
g_cl = c*(c**3-2*c**2+2*c-2)/(2*(1-c)**4)
h_cl = c**2*(24+6*c**3-16*c**4+8*c**5-c**6)/(12*(1-c)**7)
assert sp.simplify(f-f_cl) == 0 and sp.simplify(g-g_cl) == 0 and sp.simplify(h-h_cl) == 0
lines += ['f = %s' % f, 'g = %s' % g, 'h = %s' % h, 'f, g, h agree with the closed forms of Theorem 1.3']

# table of D^j W_s used in the proof of Theorem 1.3 (D = T/(1-T) d/dT)
table = {(0, 2): T/(1-T), (0, 3): T/(1-T)**3, (0, 4): T*(1+2*T)/(1-T)**5,
         (0, 5): T*(1+8*T+6*T**2)/(1-T)**7, (0, 6): T*(1+22*T+58*T**2+24*T**3)/(1-T)**9,
         (1, 2): T**3*(3-T)/(2*(1-T)**4), (1, 3): T**3*(9-T)/(2*(1-T)**6),
         (1, 4): T**3*(27+23*T-2*T**2)/(2*(1-T)**8),
         (2, 2): T**4*(96-31*T+12*T**2-2*T**3)/(24*(1-T)**7)}
for (s, j), val in table.items():
    der = W[s]
    for _ in range(j):
        der = sp.simplify(T/(1-T)*sp.diff(der, T))
    assert sp.simplify(der - val) == 0, (s, j)
lines.append('table of D^j W_s in the proof of Theorem 1.3 verified (%d entries); D W_0 = T' % len(table))
assert sp.simplify(T/(1-T)*sp.diff(W[0], T) - T) == 0
# hand computation of g displayed in the proof
g_hand = -c/(1-c) - (1+2*c)/(2*(1-c)**4) + (1+3*c-c**2)/(2*(1-c)**3) + c**3*(3-c)/(2*(1-c)**4)
assert sp.simplify(g_hand - g_cl) == 0
lines.append('displayed hand computation of g verified; h(c) ~ (7/4)(1-c)^-7: limit %s'
             % sp.limit(h_cl*(1-c)**7, c, 1))

# ---------------------------------------------------------------- 3. compare with (1.15)
lam = c*(n-1)/n
fvd = 1/(1-lam) - (2*lam**2-lam**4)/(2*(1-lam)**4)/n
ser = sp.series(fvd.subs(n, 1/x), x, 0, 2).removeO()
assert sp.simplify(ser.coeff(x, 0) - f) == 0 and sp.simplify(ser.coeff(x, 1) - g) == 0
lines.append('g agrees with FvdHdHH Theorem 1.2 (1.15) after lambda = c(n-1)/n')

# ---------------------------------------------------------------- 4. solve for a, b
c0 = 1/d
A_, B_ = sp.symbols('A_ B_')
Sx = (f + g*x + h*x**2).subs(c, c0 + A_*x + B_*x**2)
eq = sp.series((d-1)*(Sx-1) - 1, x, 0, 3).removeO()
solA = sp.solve(sp.simplify(eq.coeff(x, 1)), A_)[0]
solB = sp.solve(sp.simplify(eq.coeff(x, 2).subs(A_, solA)), B_)[0]
a_cl = (2*d**3-2*d**2+2*d-1)/(2*d**2*(d-1)**2)
b_cl = (6*d**7-18*d**6+18*d**5-27*d**4+24*d**3-13*d**2+5*d-1)/(6*d**3*(d-1)**5)
assert sp.simplify(solA - a_cl) == 0 and sp.simplify(solB - b_cl) == 0
fp = sp.simplify(sp.diff(f, c).subs(c, c0))
assert sp.simplify(fp - d**2/(d-1)**2) == 0
lines += ['a(d) = %s' % sp.factor(solA), 'b(d) = %s' % sp.factor(solB),
          "f'(1/d) = d^2/(d-1)^2, so zeta_n = 1 + t d^2/((d-1) n^2) + O(n^-3)"]

# ---------------------------------------------------------------- 5. normalisations
mm = d*(n-1)
c2 = (2*d**2-1)/(2*(d-1)**2)
two_term = sp.series((1/mm + c2/mm**2).subs(n, 1/x), x, 0, 4).removeO()
assert sp.simplify(two_term.coeff(x, 1) - 1/d) == 0
assert sp.simplify(two_term.coeff(x, 2) - a_cl) == 0
third_of_two = sp.factor(two_term.coeff(x, 3))
lines.append('n^-3 coefficient of 1/m + c2/m^2: %s' % third_of_two)
beta = b_cl + 1/(d**2*(d-2))
# p = 1/(dn) + a/n^2 + beta/n^3 rewritten in m: n = 1 + m/d
expr = (1/(d*n) + a_cl/n**2 + beta/n**3).subs(n, 1 + 1/(d*x))  # x = 1/m
ser_m = sp.series(expr, x, 0, 4).removeO()
assert sp.simplify(ser_m.coeff(x, 1) - 1) == 0 and sp.simplify(ser_m.coeff(x, 2) - c2) == 0
c3 = sp.factor(ser_m.coeff(x, 3))
c3_cl = -(15*d**5-42*d**4+25*d**3-7*d**2+5*d-2)/(6*(d-2)*(d-1)**5)
assert sp.simplify(c3 - c3_cl) == 0
lines.append('bound in powers of 1/m: liminf m^3[p_c - 1/m - c2/m^2] >= %s' % c3)
# without the self-avoidance gain (the branching-process bound with h)
expr0 = (1/(d*n) + a_cl/n**2 + b_cl/n**3).subs(n, 1 + 1/(d*x))
c3_0 = sp.factor(sp.series(expr0, x, 0, 4).removeO().coeff(x, 3))
lines.append('same without the gain 1/(d^2(d-2)): %s' % c3_0)
lines.append('gain in m-units: d^3/(d^2(d-2)) = d/(d-2); check: %s' %
             sp.simplify(c3 - c3_0 - d/(d-2)))

# ---------------------------------------------------------------- 6. Gamma_k, numbers
for dd in (7, 8, 10, 20):
    rows = []
    rows.append('d=%d: a=%s b=%s gain=%s b+gain=%s = %.10f; n^-3 coeff of two published terms = %s = %.5f; m-bound c3 >= %s = %.4f' % (
        dd, a_cl.subs(d, dd), b_cl.subs(d, dd), sp.Rational(1, dd**2*(dd-2)), beta.subs(d, dd),
        float(beta.subs(d, dd)), third_of_two.subs(d, dd), float(third_of_two.subs(d, dd)),
        c3.subs(d, dd), float(c3.subs(d, dd))))
    lines += rows
print('\n'.join(lines))
dd = 7
Bk = lambda kk, dd: sum(Fraction(kk-l+1)*Fraction(1, (dd-1)**(l-2)) for l in range(4, kk+1))
lim = Fraction(1, (dd-1)*(dd-2))
rows = ['d=7: Gamma_k/k for k=4..12: ' + ', '.join('%.6f' % float(Bk(kk, dd)/kk) for kk in range(4, 13)),
        'limit 1/((d-1)(d-2)) = %s = %.6f' % (lim, float(lim)),
        'Gamma_5 = %s = 2/(d-1)^2 + 1/(d-1)^3 = %s' % (Bk(5, dd), Fraction(2, 36)+Fraction(1, 216)),
        'Gamma_7 = %s = %.8f' % (Bk(7, dd), float(Bk(7, dd)))]
print('\n'.join(rows))
with open('data/coefficients_out.txt', 'w') as fh:
    fh.write('\n'.join(lines + rows) + '\n')
