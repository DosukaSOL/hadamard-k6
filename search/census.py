"""Census of small index-6 structures for open orders 4n, n = 6m + 5.

For every open n = 5 (mod 6), every K0 = product of cyclic prime-power factors of order m and every multiplier
group U (products of cyclic subgroups of the factors' unit groups, and cyclic diagonal subgroups) with at most
TMAX orbits on K0, list the type-3 coset-sum patterns that satisfy  sum r_f^2 = 4n  with all coset sums attainable.
Prints one line per live (structure, pattern): list sizes and the cost of the exact join.
"""
import itertools, math, sys, json
from collections import Counter, defaultdict

TMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 12

def factor(m):
    f, p = [], 2
    while p * p <= m:
        e = 0
        while m % p == 0: m //= p; e += 1
        if e: f.append(p ** e)
        p += 1
    if m > 1: f.append(m)
    return f

def units(q): return [u for u in range(1, q) if math.gcd(u, q) == 1] if q > 1 else [1]

def gen_group(gens, ms):
    one = tuple(1 for _ in ms); seen = {one}; todo = [one]
    while todo:
        x = todo.pop()
        for g in gens:
            y = tuple((a * b) % q for a, b, q in zip(x, g, ms))
            if y not in seen: seen.add(y); todo.append(y)
    return frozenset(seen)

def orbit_sizes(group, ms):
    elems = list(itertools.product(*[range(q) for q in ms])); seen = set(); sizes = []
    for e in elems:
        if e in seen: continue
        orb = {tuple((a * b) % q for a, b, q in zip(e, g, ms)) for g in group}
        seen |= orb; sizes.append(len(orb))
    return sorted(sizes)

def sum_counts(sizes):
    c = Counter({0: 1})
    for w in sizes:
        d = Counter()
        for s, k in c.items(): d[s + w] += k; d[s - w] += k
        c = d
    return c

def structures(m):
    ms = factor(m) if m > 1 else [1]
    A = list(itertools.product(*[units(q) for q in ms]))
    groups = {}
    for a in A:                                   # cyclic subgroups
        g = gen_group([a], ms)
        groups.setdefault(g, [a])
    per = []
    for i, q in enumerate(ms):                    # products of cyclic subgroups of the factors
        subs = {}
        for u in units(q):
            a = tuple(u if j == i else 1 for j in range(len(ms)))
            subs.setdefault(gen_group([a], ms), a)
        per.append(list(subs.items()))
    for combo in itertools.product(*per):
        gens = [a for (_, a) in combo]
        g = gen_group(gens, ms)
        groups.setdefault(g, gens)
    return ms, groups

def patterns(n, N):
    """all (blocks) with sum of squares of row sums = 4n; a block = (kind, c, rowsum, coset sums, list size)."""
    vals = sorted(N)
    X = [('X', c, 6*c, [c]*6, N[c]**6) for c in vals]
    Y, Z, W = [], [], []
    for c in vals:
        if c + 2 in N:
            lo, hi = N[c], N[c+2]
            Y.append(('Y2', c, 6*c+4, [c+2, c, c, c+2, c, c], lo**4 * hi**2))
            Y.append(('Y4', c, 6*c+8, [c, c+2, c+2, c, c+2, c+2], lo**2 * hi**4))
            Z.append(('Z2', c, 6*c+4, [c, c+2, c+2, c, c, c], lo**4 * hi**2))
            Z.append(('Z4', c, 6*c+8, [c+2, c, c, c+2, c+2, c+2], lo**2 * hi**4))
            W.append(('W', c, 6*c+6, [c+2, c, c, c, c+2, c+2], lo**3 * hi**3))
    out = []
    byY = defaultdict(list)
    for y in Y: byY[y[2]**2].append(y)
    for x in X:
        if x[1] < 0: continue                     # global sign
        for w in W:
            rem = 4*n - x[2]**2 - w[2]**2
            if rem < 0: continue
            for z in Z:
                r2 = rem - z[2]**2
                if r2 in byY:
                    for y in byY[r2]: out.append((x, y, z, w))
    return out

def main():
    ns = [int(x) for x in open(sys.argv[1]).read().split()]
    for n in ns:
        if n % 6 != 5: continue
        m = (n - 5) // 6
        ms, groups = structures(m)
        for g, gens in sorted(groups.items(), key=lambda kv: -len(kv[0])):
            sizes = orbit_sizes(g, ms)
            t = len(sizes)
            if t > TMAX: continue
            N = sum_counts(sizes)
            for blocks in patterns(n, N):
                L = sorted(b[4] for b in blocks)
                cost = L[0] * L[3] + L[1] * L[2]
                print(json.dumps({'n': n, 'order': 4*n, 'ms': ms, 'U': len(g), 'gens': gens, 't': t, 'sizes': sizes,
                                  'blocks': [(b[0], b[1], b[2]) for b in blocks], 'sums': [b[3] for b in blocks],
                                  'lists': [b[4] for b in blocks], 'log2space': round(sum(math.log2(b[4]) for b in blocks), 1),
                                  'log10cost': round(math.log10(cost), 1)}), flush=True)

main()
