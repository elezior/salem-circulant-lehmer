"""Exhaustive test of the unsigned theorem for small q (12 December 2026).

For every q <= QMAX and every even function w : Z/q -> {0,..,WMAX}, w(0) = 0, sum >= 3,
with  sum_a w(a) cos(2 pi k a / q) <= 2  for all k != 0, compute the root tau > 1 of
z^q + 1 - sum w(a) z^a  and record the smallest values.  Also checks the bound S2.
Usage: python unsigned_check2.py QMAX WMAX
"""
import sys, itertools, math
import numpy as np

LEHMER = 1.1762808182599175

def root(w, q):
    f = lambda z: z ** q + 1 - sum(w[a] * z ** a for a in range(1, q) if w[a])
    lo, hi = 1.0, 2.0
    while f(hi) < 0:
        hi *= 2
    for _ in range(100):
        mid = (lo + hi) / 2
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2

def main():
    QMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    WMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    total = 0; below = 0; s2fail = 0
    best = []
    for q in range(2, QMAX + 1):
        h = q // 2                      # free positions 1..h
        ks = np.arange(1, q)
        C = np.cos(2 * np.pi * np.outer(ks, np.arange(1, h + 1)) / q)
        mult = np.array([1 if 2 * a == q else 2 for a in range(1, h + 1)], dtype=float)
        Cm = C * mult                   # lambda_k = sum_a mult_a w_a cos(2 pi k a / q)
        cnt = 0
        chunk = []
        def flush(chunk):
            nonlocal cnt, total, below, s2fail, best
            W = np.array(chunk, dtype=float)
            lam = W @ Cm.T
            ok = lam.max(axis=1) <= 2 + 1e-9
            for row in W[ok]:
                w = [0] * q
                for i, a in enumerate(range(1, h + 1)):
                    w[a] = int(row[i]); w[q - a] = int(row[i])
                D1 = sum(w)
                if D1 < 3:
                    continue
                D2 = sum(x * x for x in w)
                if D2 >= 5 and q > 4 * D2 + 10 + 36 / (D2 - 4) + 1e-9:
                    s2fail += 1; print('S2 FAIL', q, w)
                t = root(w, q)
                cnt += 1; total += 1
                if t < LEHMER - 1e-9:
                    below += 1; print('BELOW LEHMER', q, w, t)
                best.append((t, q, D1, tuple(a for a in range(1, h + 1) if w[a]), max(w)))
        for tup in itertools.product(range(WMAX + 1), repeat=h):
            chunk.append(tup)
            if len(chunk) >= 20000:
                flush(chunk); chunk = []
        if chunk:
            flush(chunk)
        best.sort(); best = best[:12]
        print(f'q={q:3d}  polynomials: {cnt}', flush=True)
    print('total', total, ' below Lehmer:', below, ' S2 failures:', s2fail)
    for b in best:
        print(b)
    print('EXHAUSTIVE CHECK PASSED' if below == 0 and s2fail == 0 else 'EXHAUSTIVE CHECK FAILED')

if __name__ == '__main__':
    main()
