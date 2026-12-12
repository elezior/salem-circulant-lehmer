"""Exact check of the power lemma (notes, section 5.33) on the known pairs (P, m), m >= 2.

Statement checked.  Let (P, m) produce tau, with weights W_x at the roots x != 1 of S0 = P* + eps x^m P
(W_x = (x-1)^2 N0(x) / (4 x^2 S0'(x)), N0 = P* - eps x^m P).  For j >= 1 put
        c_j = 1/2 + sum_x W_x x^j / (1 - x^j)^2          (undefined if some x^j = 1, x != 1).
Take beta'_n = beta_(j n), rebuild the function F_j (second differences -2 beta'_n, F_j(0) = 1/2, F_j'(0) = 0) and
g_j = (2 F_j - 1)/(2 F_j + 1) = -eps' x^m' P'/P'*.  Then:
   c_j >= 0  =>  P' is a Pisot polynomial (one root outside the unit circle, none on it), m' >= 2, the pair
                 (P', m') produces tau^j, and the mass of F_(P',m') at 1 is c_j;
   c_j < 0   =>  P' has two roots outside the unit circle.

Method A (series): exact rational series, Berlekamp-Massey, certified root counts (FLINT), exact division by the
minimal polynomial of tau^j (characteristic polynomial of the j-th power of a companion matrix).
Method B (algebra): c_j as an exact rational number, by reduction modulo S0/(x-1)^a and the Euler-Jacobi formula.
The two methods share no code beyond the construction of S0.

Usage: python check_powers.py [jmax]     (default 12)
"""
import json
import os
import sys
import time
from fractions import Fraction as Fr

from flint import fmpq_poly, fmpz_mat, fmpz_poly

import moments as M
import salem_m as A

HERE = os.path.dirname(os.path.abspath(__file__))


def fr(q):
    return Fr(int(q.p), int(q.q))


# ---------------------------------------------------------------------------------------------- method B
def exact_c(P, m, jmax):
    k = len(P) - 1
    eps = 1 if P[0] > 0 else -1
    S0 = [0] * (k + m + 1)
    N0 = [0] * (k + m + 1)
    for i, c in enumerate(P[::-1]):
        S0[i] += c
        N0[i] += c
    for i, c in enumerate(P):
        S0[i + m] += eps * c
        N0[i + m] -= eps * c
    S0 = fmpq_poly(S0)
    N0 = fmpq_poly(N0)
    x = fmpq_poly([0, 1])
    xm1 = x - 1
    a = 0
    S1 = S0
    while S1(1) == 0:
        q, r = divmod(S1, xm1)
        assert r == 0
        S1 = q
        a += 1
    assert a <= 1, 'multiple root at 1'
    n = S1.degree()
    assert S1.gcd(S1.derivative()).degree() == 0, 'S1 not squarefree'
    lc = S1[n]
    out = []
    for j in range(1, jmax + 1):
        xj1 = x ** j - 1
        if S1.gcd(xj1).degree() > 0:
            out.append(None)                                   # an atom at a non-trivial j-th root of unity
            continue
        U = xm1 ** (2 - a) * N0 * x ** j
        V = 4 * x ** 2 * xj1 ** 2
        g, s, t = V.xgcd(S1)                                   # s V + t S1 = g (a non-zero constant)
        assert g.degree() == 0
        H = (U * s / g[0]) % S1
        out.append(Fr(1, 2) + fr(H[n - 1] / lc))
    return out, eps, a


# ---------------------------------------------------------------------------------------------- method A
def berlekamp_massey(s):
    C, B = [Fr(1)], [Fr(1)]
    L, mm, b = 0, 1, Fr(1)
    for n in range(len(s)):
        d = s[n]
        for i in range(1, L + 1):
            d += C[i] * s[n - i]
        if d == 0:
            mm += 1
        elif 2 * L <= n:
            T = C[:]
            coef = d / b
            C = C + [Fr(0)] * (len(B) + mm - len(C))
            for i, v in enumerate(B):
                C[i + mm] -= coef * v
            L, B, b, mm = n + 1 - L, T, d, 1
        else:
            coef = d / b
            C = C + [Fr(0)] * (len(B) + mm - len(C))
            for i, v in enumerate(B):
                C[i + mm] -= coef * v
            mm += 1
    return C[:L + 1], L


def rebuilt_pair(betaj, nterms):
    """(m', eps', P' ascending ints) of the function rebuilt from beta'_n, or a string saying why not."""
    psi = [Fr(2), Fr(2) - 2 * betaj[0]]
    for n in range(1, nterms):
        psi.append(2 * psi[n] - psi[n - 1] - 4 * betaj[n])
    a = [p / 2 for p in psi]
    w = [Fr(0)] * len(a)
    for n in range(1, len(a)):
        s = -a[n]
        for i in range(1, n):
            s -= a[i] * w[n - i]
        w[n] = s
    mm = next((i for i, v in enumerate(w) if v != 0), None)
    if mm is None:
        return 'w = 0'
    f = w[mm:]
    C, L0 = berlekamp_massey(f)
    if 2 * L0 + 4 > len(f):
        return 'series too short (L=%d, %d terms)' % (L0, len(f))
    num = [sum(C[i] * f[n - i] for i in range(0, min(n, L0) + 1)) for n in range(L0 + 1)]
    while len(C) > 1 and C[-1] == 0:
        C = C[:-1]
    while len(num) > 1 and num[-1] == 0:
        num = num[:-1]
    if any(c.denominator != 1 for c in C) or any(c.denominator != 1 for c in num):
        return 'not integral'
    e2 = 1 if num[-1] > 0 else -1
    Pn = [int(e2 * c) for c in num]
    if Pn[::-1] != [int(c) for c in C] or Pn[-1] != 1:
        return 'not of the form eps P/P*'
    return mm, e2, Pn


def root_counts(Pn):
    """Certified numbers of roots of the integer polynomial outside / inside / undecided (unit circle)."""
    p = fmpz_poly(Pn)
    out = ins = und = 0
    content, facs = p.factor()
    for q, e in facs:
        if q.degree() == 0:
            continue
        if q.is_cyclotomic():
            und += e * q.degree()
            continue
        o, i, u = A._outside_inside(q)
        out += e * o
        ins += e * i
        und += e * u
    return out, ins, und


def power_minpoly(T, j):
    d = T.degree()
    C = fmpz_mat(d, d)
    for i in range(1, d):
        C[i, i - 1] = 1
    for i in range(d):
        C[i, d - 1] = -int(T[i])
    return (C ** j).charpoly()


def critical_mass(Pn, mm):
    """Mass at 1 of F_(P', m'): 1/(2 (m' - m_c)) if eps' = -1, 0 if eps' = +1 (exact)."""
    k = len(Pn) - 1
    e = 1 if Pn[0] > 0 else -1
    if e == 1:
        return Fr(0)
    P1 = sum(Pn)
    dP1 = sum(i * c for i, c in enumerate(Pn))
    mc = Fr(k) - Fr(2 * dP1, P1)
    return 1 / (2 * (Fr(mm) - mc))


def main():
    jmax = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    pairs = []
    for r in json.load(open(os.path.join(HERE, 'out', 'table_m_ge_3.json'))):
        pairs.append((r['P'], r['m']))
    for name in ('m2_9over8_6over5.json', 'm2_6over5_13over10.json'):
        for r in json.load(open(os.path.join(HERE, 'out', name)))['inside']:
            pairs.append((r['P'], 2))
    print('pairs: %d, powers j = 1..%d' % (len(pairs), jmax))
    t0 = time.time()
    stats = {'good': 0, 'bad': 0, 'blocked': 0, 'zero': 0}
    fails = 0
    two_out = other_out = 0
    for idx, (P, m) in enumerate(pairs):
        cs, eps, a = exact_c(P, m, jmax)
        info = A.salem_of(fmpz_poly(P), m)
        T = info['T']
        dS = len(P) - 1 + m
        nterms = 2 * dS + 20
        beta = M.beta_sequence(P, m, jmax * (nterms + 3) + 3)
        # j = 1: c_1 is the mass at 1 of the pair itself
        assert cs[0] == critical_mass(P, m), ('c_1', P, m, cs[0])
        for j in range(1, jmax + 1):
            c = cs[j - 1]
            if c is None:
                stats['blocked'] += 1
                continue
            res = rebuilt_pair([beta[j * n] for n in range(nterms + 2)], nterms)
            ok = True
            if isinstance(res, str):
                ok = False
                why = res
            else:
                mm, e2, Pn = res
                out, ins, und = root_counts(Pn)
                S2 = [0] * (len(Pn) - 1 + mm + 1)
                for i, v in enumerate(Pn[::-1]):
                    S2[i] += e2_sign(Pn) * v
                for i, v in enumerate(Pn):
                    S2[i + mm] += v
                q, rem = divmod(fmpz_poly(S2), power_minpoly(T, j))
                produces = (rem == 0)
                pisot = (out == 1 and und == 0 and ins == len(Pn) - 2)
                if c >= 0:
                    # w' = x^m' e2 P'/P'* must have e2 = sgn P'(0), as for every pair of the construction
                    ok = pisot and produces and mm >= 2 and critical_mass(Pn, mm) == c \
                        and e2 == e2_sign(Pn)
                    why = 'c=%s but out=%d und=%d produces=%s m=%d mass=%s e2=%d sgn P(0)=%d' % (
                        c, out, und, produces, mm, critical_mass(Pn, mm) if pisot else '-', e2, e2_sign(Pn))
                    stats['zero' if c == 0 else 'good'] += 1
                else:
                    ok = (not pisot) and produces
                    why = 'c=%s but out=%d und=%d produces=%s' % (c, out, und, produces)
                    stats['bad'] += 1
                    if out == 2:
                        two_out += 1
                    else:
                        other_out += 1
            if not ok:
                fails += 1
                print('FAIL pair %d P=%s m=%d j=%d: %s' % (idx, P, m, j, why))
        if (idx + 1) % 100 == 0:
            print('   %d pairs done, %.0f s' % (idx + 1, time.time() - t0), flush=True)
    print('cases with c_j > 0: %d, c_j = 0: %d, c_j < 0: %d (two roots outside: %d, other: %d), blocked by a root '
          'of unity: %d' % (stats['good'], stats['zero'], stats['bad'], two_out, other_out, stats['blocked']))
    print('failures: %d   (%.0f s)' % (fails, time.time() - t0))
    print('POWER LEMMA CHECK PASSED' if fails == 0 else 'POWER LEMMA CHECK FAILED')


def e2_sign(Pn):
    return 1 if Pn[0] > 0 else -1


if __name__ == '__main__':
    main()
