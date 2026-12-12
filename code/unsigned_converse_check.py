"""Check of Proposition S1 (converse of Theorem 13 of paper 5), 13 December 2026.

For a circulant polynomial Psi = 1 + sum psi(i) z^i + z^q with the positivity property put
    Q(z) = z^q - 2 z^(q-1) + 1 - (1 - z) * sum_{i=1}^{q-1} psi(i) z^(i-1).
Claim: Q = z^(m-2) * C * P with C = gcd(Q, Q*) and P a Pisot polynomial, eps = sign P(0),
S_m = z^m P + eps P*, and  (z - 1) S_(m-1) Psi = S_m (z^q - 1)   (exact identity).
Exact arithmetic (python-flint); numpy only to count the roots of P outside the unit circle.
"""
import json
import numpy as np
from flint import fmpz_poly

def rev(p):
    c = [int(x) for x in p.coeffs()]
    return fmpz_poly(c[::-1])

def run(psi, q, label, stats):
    # psi: list of length q+1 with psi[0] = psi[q] = 1 (coefficients of Psi)
    Psi = fmpz_poly([int(x) for x in psi])
    mid = fmpz_poly([int(psi[i]) for i in range(1, q)])          # sum psi(i) z^(i-1)
    Q = fmpz_poly([1] + [0] * (q - 2) + [-2, 1]) - fmpz_poly([1, -1]) * mid
    m = 2
    while int(Q.coeffs()[0]) == 0:
        Q = fmpz_poly([int(x) for x in Q.coeffs()][1:]); m += 1
    C = Q.gcd(rev(Q))
    P, r = divmod(Q, C)
    assert r == 0
    if int(P.coeffs()[-1]) < 0:
        P = -P
    k = P.degree()
    roots = np.roots([int(x) for x in P.coeffs()][::-1])
    out = sum(1 for z in roots if abs(z) > 1 + 1e-7)
    inside = sum(1 for z in roots if abs(z) < 1 - 1e-9)
    if not (out == 1 and inside == k - 1):
        stats['not_pisot'] += 1; print('NOT PISOT', label, out, inside, k)
    eps = 1 if int(P.coeffs()[0]) > 0 else -1
    z = fmpz_poly([0, 1])
    Pr = rev(P)
    Sm = z ** m * P + eps * Pr
    Sm1 = z ** (m - 1) * P + eps * Pr
    lhs = fmpz_poly([-1, 1]) * Sm1 * Psi
    rhs = Sm * (z ** q - 1)
    if lhs != rhs:
        stats['identity_fail'] += 1; print('IDENTITY FAIL', label)
    stats['m'][m] = stats['m'].get(m, 0) + 1
    stats['eps'][eps] = stats['eps'].get(eps, 0) + 1
    stats['n'] += 1

def main():
    stats = dict(n=0, not_pisot=0, identity_fail=0, m={}, eps={})
    view = json.load(open('out/circulant_view.json'))
    for i, r in enumerate(view):
        run(r['psi'], r['q'], ('view', i), stats)
    print('after the 440 polynomials of the known pairs:', stats)
    c2 = json.load(open('out/circulant_check2.json'))
    for D, lst in c2.items():
        for rec in lst:
            q, half = rec[0], rec[1]
            psi = [0] * (q + 1); psi[0] = psi[q] = 1
            for a in half:
                psi[a] = -1; psi[q - a] = -1
            run(psi, q, ('393', D, q, tuple(half)), stats)
    print('after the 393 polynomials too:', stats)
    ok = stats['not_pisot'] == 0 and stats['identity_fail'] == 0
    print('CONVERSE CHECK PASSED' if ok else 'CONVERSE CHECK FAILED')

if __name__ == '__main__':
    main()
