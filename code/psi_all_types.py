"""psi(n) = <v0, V^n v0> for all known pairs with exponent 2, of every type (13 December 2026).
1 + sum psi(n) x^n = S_2(x) / ((1 - x) S_1(x)).  Type A: mass c > 1/2, B: c = 1/2, C: c < 1/2.
Counts the pairs with psi(n) <= 0 for all 1 <= n <= NMAX ("unsigned")."""
import json, sys, collections
from fractions import Fraction as Fr
from lattice_view import load_pairs, S_poly
from check_powers import critical_mass

def series_div(num, den, n):
    """coefficients 0..n of num/den, den[0] = +-1, integers."""
    out = []
    num = list(num) + [0] * (n + 1)
    d0 = den[0]
    assert d0 in (1, -1)
    for i in range(n + 1):
        c = num[i] * d0          # 1/d0 = d0
        out.append(c)
        for j, dj in enumerate(den):
            if i + j <= n + len(den) and i + j < len(num):
                num[i + j] -= c * dj
    return out

def main():
    NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    rows = []
    for (P, m, th) in load_pairs():
        if m != 2:
            continue
        S2 = S_poly(P, 2); S1 = S_poly(P, 1)
        den = [0] * (len(S1) + 1)
        for i, c in enumerate(S1):
            den[i] += c; den[i + 1] -= c
        psi = series_div(S2, den, NMAX)
        assert psi[0] == 1
        c = critical_mass(P, 2)
        typ = 'A' if c > Fr(1, 2) else ('B' if c == Fr(1, 2) else 'C')
        pos = [n for n in range(1, NMAX + 1) if psi[n] > 0]
        rows.append(dict(P=P, tau=th[:10], typ=typ, c=str(c), unsigned=(len(pos) == 0), npos=len(pos),
                         lastpos=(pos[-1] if pos else 0), maxpsi=max(psi[1:]), psi=psi[:61]))
    cnt = collections.Counter((r['typ'], r['unsigned']) for r in rows)
    print('pairs with m = 2:', len(rows))
    for k in sorted(cnt):
        print(k, cnt[k])
    for typ in 'BC':
        print('type', typ, ': last index with psi > 0 (first 400 terms):',
              sorted(r['lastpos'] for r in rows if r['typ'] == typ))
    for r in [r for r in rows if r['typ'] in 'BC'][:6]:
        print(r['typ'], r['tau'], 'c', r['c'], 'psi[1..40]:', r['psi'][1:41])
    json.dump(rows, open('out/psi_all_types.json', 'w'))

if __name__ == '__main__':
    main()
