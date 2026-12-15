"""Heuristic estimate of the number of solutions in a census row (structure + coset-sum pattern).

Samples S sequences from each block list, takes their PAF values on every lag class, and multiplies over the
independent lag classes the probability that the four blocks' values add up to the target (exact convolution of
the four empirical distributions).  Classes are treated as independent, so this is a ranking tool, not a count.
A class in which the target is unreachable on the sampled lattice gives estimate 0 ("dead", heuristic).

usage: estimate.py census.jsonl out.jsonl max_log10cost [S]
"""
import itertools, json, math, sys
import numpy as np

def build(ms, gens):
    M = int(np.prod(ms))
    elems = list(itertools.product(*[range(q) for q in ms])); idx = {e: i for i, e in enumerate(elems)}
    par = list(range(M))
    def find(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for e in elems:
        for g in gens:
            a, b = find(idx[e]), find(idx[tuple((x*y) % q for x, y, q in zip(e, g, ms))])
            if a != b: par[max(a, b)] = min(a, b)
    roots = sorted({find(i) for i in range(M)}); oid = {r_: i for i, r_ in enumerate(roots)}
    orb = np.array([oid[find(i)] for i in range(M)]); sizes = np.bincount(orb)
    # lag classes on G = Z2 x Z3 x K0 under <U, -1>
    V = 6 * M; par2 = list(range(V))
    def find2(x):
        while par2[x] != x: par2[x] = par2[par2[x]]; x = par2[x]
        return x
    def uni(a, b):
        a, b = find2(a), find2(b)
        if a != b: par2[max(a, b)] = min(a, b)
    for q in range(6):
        nq = 3 * (q // 3) + (3 - q % 3) % 3
        for e in elems:
            x = q * M + idx[e]
            for g in gens: uni(x, q * M + idx[tuple((a*b) % m_ for a, b, m_ in zip(e, g, ms))])
            uni(x, nq * M + idx[tuple((-a) % m_ for a, m_ in zip(e, ms))])
    cls = np.array([find2(x) for x in range(V)])
    return M, orb, sizes, cls

def choices(sizes, target):
    t = len(sizes); out = []
    for mask in range(1 << t):
        s = sum(sizes[o] if (mask >> o) & 1 else -sizes[o] for o in range(t))
        if s == target: out.append(mask)
    return out

def estimate(r, S, rng):
    ms = r['ms']; M, orb, sizes, cls = build(ms, r['gens'])
    t = len(sizes); shape = (2, 3) + tuple(ms)
    reps = sorted(set(cls.tolist()) - {int(cls[0])})
    # independent classes: drop pure-Q lags (K0 part zero) and one class of the S-fibre
    indep = [c for c in reps if c % M != 0]
    sfib = [c for c in indep if c < M]
    if sfib: indep.remove(max(sfib, key=lambda c: int((cls == c).sum())))
    vals = []
    for f in range(4):
        ch = [choices(sizes, s) for s in r['sums'][f]]
        if any(len(c) == 0 for c in ch): return None
        seqs = np.empty((S, 6, M), dtype=np.float64)
        for q in range(6):
            pick = rng.integers(0, len(ch[q]), size=S)
            masks = np.array(ch[q])[pick]
            seqs[:, q, :] = np.where((masks[:, None] >> orb[None, :]) & 1, 1.0, -1.0)
        F = np.fft.fftn(seqs.reshape((S,) + shape), axes=tuple(range(1, len(shape) + 1)))
        paf = np.rint(np.fft.ifftn(np.abs(F) ** 2, axes=tuple(range(1, len(shape) + 1))).real).astype(np.int64).reshape(S, 6 * M)
        vals.append(paf[:, indep])
    logp = 0.0; dead = 0
    for j, c in enumerate(indep):
        T = -20 if c < M else 4
        dist = {0: 1.0}
        for f in range(4):
            u, cnt = np.unique(vals[f][:, j], return_counts=True)
            nd = {}
            for a, pa in dist.items():
                for b, k in zip(u.tolist(), cnt.tolist()):
                    nd[a + b] = nd.get(a + b, 0.0) + pa * k / S
            dist = nd
        p = dist.get(T, 0.0)
        if p == 0.0:
            # reachable on the lattice?
            base = sum(int(vals[f][0, j]) for f in range(4)); g = 0
            for f in range(4):
                for x in np.unique(vals[f][:, j]).tolist(): g = math.gcd(g, x - int(vals[f][0, j]))
            if g == 0 or (T - base) % g != 0: dead += 1; continue
            p = 1.0 / (S ** 4)          # reachable but in the far tail
        logp += math.log2(p)
    return dict(classes=len(indep), dead_classes=dead, log2E=None if dead else round(r['log2space'] + logp, 1), log2P=round(logp, 1))

if __name__ == '__main__':
    rows = [json.loads(l) for l in open(sys.argv[1])]
    maxc = float(sys.argv[3]); S = int(sys.argv[4]) if len(sys.argv) > 4 else 400
    rng = np.random.default_rng(1)
    out = open(sys.argv[2], 'w')
    for r in sorted([r for r in rows if r['log10cost'] <= maxc], key=lambda r: r['log10cost']):
        e = estimate(r, S, rng)
        if e is None: continue
        r.update(e); out.write(json.dumps(r) + '\n'); out.flush()
