"""Independent check of the local lemma (C of notes 5.37) straight from the definition.
For random subsets X, vertices x outside X and random beta >= 0, build f = g - (sum g) delta_x with
g = n - beta 1_X and compare Q(f) (computed from the quadratic form) with the formula used in the proof.
Also checks the two expansions of Phi on random integers."""
import json, random
import numpy as np
random.seed(20261213)

def phi_a(N, d, k1, k2):
    b = 2*N*k1 + N*k2 + k1*k1 + (2-d)*k1
    return b*b - 4*N*(N+1+k1)*(k1*k1 + k2 + k1*k2)
def phi_b(N, d, k1, k2):
    return N*N*k2*(k2-4) - N*(2*k1*k1*k2 + 4*k1*k2 + 4*k2 - 4*k1*k1 + 2*d*k1*(2*k1+k2)) + k1*k1*(k1+2-d)**2
for _ in range(100000):
    N, d, k1, k2 = random.randint(1, 80), random.randint(0, 6), random.randint(0, 60), random.randint(0, 200)
    assert phi_a(N, d, k1, k2) == phi_b(N, d, k1, k2)
print('expansion of Phi: 100000 random integer tests passed')

def polys():
    for r in json.load(open('out/circulant_view.json')):
        q, psi = r['q'], r['psi']
        if all(psi[a] <= 0 for a in range(1, q)):
            yield q, [0] + [-psi[a] for a in range(1, q)]
    for D, lst in json.load(open('out/circulant_check2.json')).items():
        for rec in lst:
            q = rec[0]; w = [0]*q
            for a in rec[1]:
                w[a] = 1; w[q-a] = 1
            yield q, w
tests = 0; worst_low = 0.0; worst_up = 0.0; npol = 0
for q, w in polys():
    npol += 1
    W = np.array([[w[(i-j) % q] for j in range(q)] for i in range(q)], dtype=float)
    for _ in range(40):
        N = random.randint(1, q-1)
        X = random.sample(range(q), N)
        x = random.choice([v for v in range(q) if v not in X])
        n = np.array([w[(x-y) % q] for y in X], dtype=float)
        k1 = n.sum(); k2 = (n*n).sum()
        WX = W[np.ix_(X, X)]
        delta = WX.sum(axis=1).max()
        beta = random.random()*2
        g = n - beta
        f = np.zeros(q); f[X] = g; f[x] = -g.sum()
        Qf = 2*(f*f).sum() - f @ W @ f
        E = (k1*k1 + k2 + k1*k2) - beta*(2*N*k1 + N*k2 + k1*k1 + (2-delta)*k1) + beta*beta*N*(N+1+k1)
        worst_low = min(worst_low, Qf)            # must be >= 0
        worst_up = max(worst_up, Qf/2 - E)        # must be <= 0
        tests += 1
print('polynomials', npol, 'tests', tests, 'min Q(f) =', worst_low, ' max Q(f)/2 - E =', worst_up)
print('DIRECT LEMMA CHECK PASSED' if worst_low > -1e-7 and worst_up < 1e-7 else 'DIRECT LEMMA CHECK FAILED')
