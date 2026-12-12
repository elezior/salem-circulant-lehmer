"""Checks for the unsigned circulant case (12 December 2026).

Data: out/circulant_view.json (440 polynomials of the known pairs) and
out/circulant_check2.json (the 393 polynomials with at most eight terms).

For every polynomial with all middle coefficients <= 0 (weights w = -psi >= 0):
  S2  q*D2*(D2-4) + (2q+N0)*T <= 2*N0*(N0+2)^2 + 2*N0*(N0+3)*D2      (exact integers)
  S3  2*cosh(q*l/2) >= D1,  l = log(tau)
  L   for every interval X of length N and every x outside X:
      Phi_w(k1,k2) <= 0, where k1, k2 are the first and second moments of the
      weights from x to X and delta is the largest weighted degree inside X.
"""
import json, math, sys

def lam(w, q):
    return [sum(w[a] * math.cos(2 * math.pi * k * a / q) for a in range(1, q)) for k in range(q)]

def root(w, q):
    f = lambda z: z ** q + 1 - sum(w[a] * z ** a for a in range(1, q))
    lo, hi = 1.0, 2.0
    while f(hi) < 0:
        hi *= 2
    for _ in range(200):
        mid = (lo + hi) / 2
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2

def phi_w(N, delta, k1, k2):
    b = 2 * N * k1 + N * k2 + k1 * k1 + (2 - delta) * k1
    if b <= 0:
        return -1
    return b * b - 4 * (k1 * k1 + k2 + k1 * k2) * N * (N + 1 + k1)

def check(w, q, label, stats):
    D1 = sum(w); D2 = sum(x * x for x in w); N0 = D1 - 2
    T = sum(w[a] * w[b] * w[(-a - b) % q] for a in range(q) for b in range(q))
    L = lam(w, q)
    assert max(L[1:]) <= 2 + 1e-9, (label, max(L[1:]))
    # S2
    lhs = q * D2 * (D2 - 4) + (2 * q + N0) * T
    rhs = 2 * N0 * (N0 + 2) ** 2 + 2 * N0 * (N0 + 3) * D2
    if lhs > rhs:
        stats['S2_fail'] += 1; print('S2 FAIL', label)
    if D2 >= 5:
        bound = 4 * D2 + 10 + 36 / (D2 - 4)
        if q > bound + 1e-9:
            stats['S2b_fail'] += 1; print('S2b FAIL', label, q, bound)
        stats['max_ratio'] = max(stats['max_ratio'], q / bound)
    # S3
    tau = root(w, q); l = math.log(tau)
    if 2 * math.cosh(q * l / 2) < D1 - 1e-9:
        stats['S3_fail'] += 1; print('S3 FAIL', label)
    stats['min_tau'] = min(stats['min_tau'], tau)
    # L
    for N in range(2, q):
        # X = [0, N-1]; by the cyclic symmetry this is every interval of length N
        delta = max(sum(w[(y - y2) % q] for y2 in range(N)) for y in range(N))
        for x in range(N, q):
            ws = [w[(x - y) % q] for y in range(N)]
            k1 = sum(ws); k2 = sum(v * v for v in ws)
            stats['L_tests'] += 1
            if k1 and phi_w(N, delta, k1, k2) > 0:
                stats['L_fail'] += 1; print('L FAIL', label, N, x, k1, k2, delta)
    stats['n'] += 1

def main():
    stats = dict(n=0, S2_fail=0, S2b_fail=0, S3_fail=0, L_fail=0, L_tests=0, max_ratio=0.0, min_tau=9.0)
    view = json.load(open('out/circulant_view.json'))
    uns = 0
    for i, r in enumerate(view):
        q = r['q']; psi = r['psi']
        if all(psi[a] <= 0 for a in range(1, q)):
            uns += 1
            w = [0] + [-psi[a] for a in range(1, q)]
            check(w, q, ('view', i), stats)
    print('unsigned polynomials among the 440:', uns)
    c2 = json.load(open('out/circulant_check2.json'))
    n2 = 0
    for D, lst in c2.items():
        for rec in lst:
            q, half = rec[0], rec[1]
            w = [0] * q
            for a in half:
                w[a] = 1; w[q - a] = 1
            assert sum(w) == int(D), (D, rec)
            n2 += 1
            check(w, q, ('393', D, q, tuple(half)), stats)
    print('polynomials from the list of 393:', n2)
    print(stats)
    ok = stats['S2_fail'] == stats['S2b_fail'] == stats['S3_fail'] == stats['L_fail'] == 0
    print('UNSIGNED CHECKS PASSED' if ok else 'UNSIGNED CHECKS FAILED')

if __name__ == '__main__':
    main()
