# Which type-3 coset-sum patterns get a border from Hanson's by a block-wise signed permutation of E's columns?
import json, itertools, sys, time
import numpy as np
d = json.load(open('data/hanson_2396_certificate.json'))
K = np.array(d['K']); E = np.array(d['E'])
Q = [(a, b) for a in range(2) for b in range(3)]
idx = {q: i for i, q in enumerate(Q)}
sub = np.array([[idx[((y[0]-x[0]) % 2, (y[1]-x[1]) % 3)] for y in Q] for x in Q])
neg = [idx[((-q[0]) % 2, (-q[1]) % 3)] for q in Q]
R = np.zeros((6, 6), dtype=int); R[np.arange(6), neg] = 1
def Mbar(xs):
    A, B, C, D = [np.array(x)[sub] for x in xs]
    BR, CR, DR = B@R, C@R, D@R; BtR, CtR, DtR = B.T@R, C.T@R, D.T@R
    return np.block([[A, BR, CR, DR], [-BR, A, DtR, -CtR], [-CR, -DtR, A, BtR], [-DR, CtR, -BtR, A]])
P = json.load(open('analysis/qpatterns.json'))
specs = [tuple(s) for s in P['specs']]
iF = specs.index((0,0,0,0,0)); iY = specs.index((16,16,0,0,0)); iZ = specs.index((4,4,16,4,4)); iW = specs.index((0,0,4,16,16))
pats = list(itertools.product(P['single'][str(iF)], P['single'][str(iY)], P['single'][str(iZ)], P['single'][str(iW)]))
Ms = np.array([Mbar(p) for p in pats], dtype=np.float32)          # 432 x 24 x 24
# per-block column maps: q -> eps*q + g (eps=+-1 on Z_3 part), sign s
maps = []
for g in Q:
    for eps in (1, -1):
        perm = [idx[((q[0]+g[0]) % 2, (eps*q[1]+g[1]) % 3)] for q in Q]
        for s in (1, -1):
            maps.append((perm, s))
use_eps = len(sys.argv) > 1
if not use_eps: maps = [m for i, m in enumerate(maps) if (i // 2) % 2 == 0]
print('per-block maps', len(maps), 'patterns', len(pats))
Eb = [E[:, 6*i:6*i+6] for i in range(4)]
Ebm = [[(Eb[i][:, perm] * s) for (perm, s) in maps] for i in range(4)]
found = {}
t0 = time.time()
Kf = K.astype(np.float32)
for m0 in range(len(maps)):
    for m1 in range(len(maps)):
        # batch over m2, m3
        Es = np.array([np.hstack([Ebm[0][m0], Ebm[1][m1], Ebm[2][m2], Ebm[3][m3]]) for m2 in range(len(maps)) for m3 in range(len(maps))], dtype=np.float32)
        G = np.einsum('bre,rk->bek', Es, Kf)                       # (E'^T K): b x 24 x 20
        num = np.einsum('pij,bjk->pbik', Ms, G)                    # 432 x b x 24 x 20
        ok = np.all(np.abs(np.abs(num) - 20) < 0.5, axis=(2, 3))
        for p, b in zip(*np.nonzero(ok)):
            found.setdefault(int(p), (m0, m1, int(b) // len(maps), int(b) % len(maps)))
    if m0 % 4 == 0: print(m0, len(found), round(time.time()-t0), flush=True)
out = [{'pattern': pats[p], 'maps': [maps[m] for m in ms]} for p, ms in sorted(found.items())]
json.dump(out, open('analysis/border_equiv%s.json' % ('_eps' if use_eps else ''), 'w'))
print('patterns with a border:', len(out), 'of', len(pats))
