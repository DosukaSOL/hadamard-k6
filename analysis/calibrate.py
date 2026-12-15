import json, math, sys, itertools
import numpy as np

import importlib.util
spec = importlib.util.spec_from_file_location('est', 'search/estimate.py'); est = importlib.util.module_from_spec(spec); spec.loader.exec_module(est)
from collections import Counter, defaultdict
def sum_counts(sizes):
    c = Counter({0: 1})
    for w in sizes:
        d = Counter()
        for s, k in c.items(): d[s + w] += k; d[s - w] += k
        c = d
    return c
def patterns(n, N):
    vals = sorted(N); X = [('X', c, 6*c, [c]*6, N[c]**6) for c in vals]; Y, Z, W = [], [], []
    for c in vals:
        if c + 2 in N:
            lo, hi = N[c], N[c+2]
            Y += [('Y2', c, 6*c+4, [c+2, c, c, c+2, c, c], lo**4*hi**2), ('Y4', c, 6*c+8, [c, c+2, c+2, c, c+2, c+2], lo**2*hi**4)]
            Z += [('Z2', c, 6*c+4, [c, c+2, c+2, c, c, c], lo**4*hi**2), ('Z4', c, 6*c+8, [c+2, c, c, c+2, c+2, c+2], lo**2*hi**4)]
            W += [('W', c, 6*c+6, [c+2, c, c, c, c+2, c+2], lo**3*hi**3)]
    out = []
    for x in X:
        if x[1] < 0: continue
        for w in W:
            for z in Z:
                for y in Y:
                    if x[2]**2 + y[2]**2 + z[2]**2 + w[2]**2 == 4*n: out.append((x, y, z, w))
    return out
rng = np.random.default_rng(5)
S = int(sys.argv[1])
def run(n, ms, gens, only=None, top=6):
    M, orb, sizes, cls = est.build(ms, gens)
    N = sum_counts(sizes.tolist())
    pats = patterns(n, N)
    print('n', n, 'ms', ms, 'gens', gens, 'orbits/coset', len(sizes), 'admissible patterns', len(pats), flush=True)
    res = []
    for blocks in pats:
        sums = [b[3] for b in blocks]
        if only is not None and sorted(map(tuple, sums)) != sorted(map(tuple, only)): continue
        r = dict(ms=ms, gens=gens, sums=sums, log2space=sum(math.log2(b[4]) for b in blocks))
        e = est.estimate(r, S, rng)
        res.append((e['log2E'] if e['log2E'] is not None else -1e9, [(b[0], b[1], b[2]) for b in blocks], round(r['log2space'], 1), e))
    res.sort(key=lambda x: -x[0])
    for x in res[:top]: print('  ', x[1], 'space 2^%s' % x[2], x[3], flush=True)
    return res
# calibration: the structure and coset sums of the published order-2396 solution
H = [[-1]*6, [9,7,7,9,7,7], [-1,-3,-3,-1,-1,-1], [-3,-1,-1,-1,-3,-3]]
run(599, [9, 11], [[8, 1], [1, 3]], only=H)
run(599, [9, 11], [[8, 1], [1, 3]], top=4)
# order 2876: the analogous structure over Z_7 x Z_17
run(719, [7, 17], [[2, 1], [1, 4]], top=6)
