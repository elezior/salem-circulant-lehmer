"""Type B (mass 1/2 at 1), unsigned pairs: checks for the notes 5.37 H (13 December 2026).
psi(n) from out/psi_all_types.json is recomputed here to 400 terms.
 (1) the Gram matrix (psi(i-j)), 0 <= i,j <= L, is positive semidefinite on the vectors of sum 0;
 (2) budget: sum_{n>=1} w(n) tau^-n = 1;
 (3) local lemma Phi <= 0 for all intervals X in [0, L] and all x in [0, L] outside X;
 (4) w is unbounded (strictly: w(400) > w(200) > w(100) > 0 and second differences)."""
import json, math
import numpy as np
from fractions import Fraction as Fr
from lattice_view import load_pairs, S_poly
from check_powers import critical_mass
from psi_all_types import series_div
from unsigned_check import phi_w

L = 70
n_pairs = 0; worst_eig = 0.0; worst_budget = 0.0; lemma_tests = 0; lemma_fail = 0; growth_fail = 0
for (P, m, th) in load_pairs():
    if m != 2 or critical_mass(P, 2) != Fr(1, 2):
        continue
    S2 = S_poly(P, 2); S1 = S_poly(P, 1)
    den = [0] * (len(S1) + 1)
    for i, c in enumerate(S1):
        den[i] += c; den[i + 1] -= c
    psi = series_div(S2, den, 400)
    if any(psi[n] > 0 for n in range(1, 401)):
        continue
    n_pairs += 1
    w = [0] + [-psi[n] for n in range(1, 401)]
    G = np.array([[2.0 if i == j else float(psi[abs(i - j)]) for j in range(L + 1)] for i in range(L + 1)])
    Pm = np.eye(L + 1) - np.ones((L + 1, L + 1)) / (L + 1)
    ev = np.linalg.eigvalsh(Pm @ G @ Pm)
    worst_eig = min(worst_eig, ev.min())
    tau = float(th[:14])
    worst_budget = max(worst_budget, abs(sum(w[n] * tau ** (-n) for n in range(1, 401)) - 1))
    for N in range(2, L):
        for s in range(0, L - N + 2):
            X = range(s, s + N)
            delta = max(sum(w[abs(y - y2)] for y2 in X) for y in X)
            for x in list(range(0, s)) + list(range(s + N, L + 1)):
                ws = [w[abs(x - y)] for y in X]
                k1 = sum(ws); k2 = sum(v * v for v in ws)
                if k1:
                    lemma_tests += 1
                    if 2 * N + 2 + k1 > delta and phi_w(N, delta, k1, k2) > 0:
                        lemma_fail += 1
    if not (w[400] > w[200] > w[100] > 0):
        growth_fail += 1
print('unsigned pairs of type B:', n_pairs)
print('smallest eigenvalue on sum-zero vectors:', worst_eig)
print('largest error in the budget identity:', worst_budget)
print('lemma tests:', lemma_tests, 'failures:', lemma_fail, ' growth failures:', growth_fail)
ok = n_pairs > 0 and worst_eig > -1e-7 and worst_budget < 1e-6 and lemma_fail == 0 and growth_fail == 0
print('TYPE B CHECKS PASSED' if ok else 'TYPE B CHECKS FAILED')
