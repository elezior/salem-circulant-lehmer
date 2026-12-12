"""Tables for the proof of the unsigned theorem (12 December 2026). Exact arithmetic only.

phi_w(N, delta, k1, k2) > 0  means: a vertex outside an N-set X of internal weighted
degree <= delta cannot have weight moments (k1, k2) towards X  (local lemma).

K_weighted(N, delta): smallest K such that no window can leave {k2 <= K} in one step,
i.e. every state (s1 + m, s2 + m^2) with 0 <= s1 <= s2 <= K, m >= 1, s2 + m^2 > K
is forbidden.  For m >= 5 the sufficient inequality of the notes is used and asserted.
"""
from fractions import Fraction as Fr
import sys

def phi_w(N, delta, k1, k2):
    b = 2 * N * k1 + N * k2 + k1 * k1 + (2 - delta) * k1
    assert b > 0
    return b * b - 4 * (k1 * k1 + k2 + k1 * k2) * N * (N + 1 + k1)

def rest_states(K):
    """(s1, s2) = moments of integer weights >= 1 with s2 <= K."""
    out = {(0, 0)}
    # partitions of s2 into squares: enumerate multisets of weights
    def rec(maxw, s1, s2):
        out.add((s1, s2))
        for v in range(1, maxw + 1):
            if s2 + v * v <= K:
                rec(v, s1 + v, s2 + v * v)
    rec(K, 0, 0)
    return sorted(out)

def large_m_ok(N, delta, K, m):
    lhs = Fr(N * (m * m - 4))
    rhs = 2 * (K + m) ** 2 + 4 * (K + m) + 4 + 2 * delta * (K + m) * (1 + Fr(2 * (K + m), m * m))
    return lhs > rhs

def K_weighted(N, delta, Kmax=40, M=5):
    for K in range(1, Kmax + 1):
        ok = True
        for (s1, s2) in rest_states(K):
            for m in range(1, M):
                if s2 + m * m > K and phi_w(N, delta, s1 + m, s2 + m * m) <= 0:
                    ok = False; break
            if not ok:
                break
        if ok and all(large_m_ok(N, delta, K, m) for m in range(M, 400)):
            return K
    return None

def K_01(N, delta):
    for K in range(1, N):
        if phi_w(N, delta, K + 1, K + 1) > 0:
            return K
    return None

if __name__ == '__main__':
    tau0 = Fr(203, 200)                      # 1.015
    if len(sys.argv) > 1:
        tau0 = Fr(sys.argv[1])
    eta = Fr(295, 10000)                     # >= 17 - 12*sqrt(2), valid for D1 >= 6
    assert (17 - eta) ** 2 < 288             # 17 - eta < 12*sqrt(2)
    r = 1 / tau0
    print('tau0 =', tau0, float(tau0))
    print(' N1  K1(0/1) K1(w)  4K<N1 |  N2   N   K2(0/1) K2(w)  4K<N')
    for N1 in range(26, 47):
        k01 = K_01(N1, 0); kw = K_weighted(N1, 0)
        # case II: a1 <= N1, w(a1) = 1 needs 2 r^N1 > 1 + eta ; then a2 >= N2
        two = 2 * r ** N1 > 1 + eta
        rem = 1 + eta - r ** N1
        N2 = 1
        while r ** N2 > rem:
            N2 += 1
        N = N2 - 1
        k01b = K_01(N, 2); kwb = K_weighted(N, 2)
        print(f'{N1:3d}  {k01!s:>6} {kw!s:>6}  {str(kw is not None and 4*kw < N1):>5} | {N2:4d} {N:4d} {k01b!s:>7} {kwb!s:>6}  '
              f'{str(kwb is not None and 4*kwb < N):>5}  w(a1)=1:{two}')
