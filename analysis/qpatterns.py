# Enumerate all "nontrivial parts" of index-6 coset-sum patterns: four functions y_f : Z_2 x Z_3 -> even integers
# (taken modulo constants) with sum_f |yhat_f(chi)|^2 = 20 at each of the 5 nontrivial characters of Q.
import itertools, json, sys
import numpy as np
Q = [(a, b) for a in range(2) for b in range(3)]           # index j = 3a + b
w = np.exp(2j*np.pi/3)
chars = [(s, t) for s in range(2) for t in range(3) if (s, t) != (0, 0)]
def spec(y):
    out = []
    for (s, t) in chars:
        z = sum(y[3*a+b] * (-1)**(s*a) * w**(t*b) for a, b in Q)
        out.append(round(abs(z)**2))
    return tuple(out)
# canonical representative modulo constants: min entry = 0 (entries even, deviations small)
vals = [0, 2, 4, 6]
single = {}
for y in itertools.product(vals, repeat=6):
    if min(y) != 0: continue
    sp = spec(y)
    if max(sp) <= 20: single.setdefault(sp, []).append(y)
print('distinct spectra', len(single), 'patterns', sum(len(v) for v in single.values()))
specs = sorted(single)
sols = []
import collections
pairs = collections.defaultdict(list)
for i, s1 in enumerate(specs):
    for j in range(i, len(specs)):
        pairs[tuple(a+b for a, b in zip(s1, specs[j]))].append((i, j))
tgt = (20,)*5
seen = set()
for p, lst in pairs.items():
    q = tuple(20-a for a in p)
    if q in pairs:
        for (i, j) in lst:
            for (k, l) in pairs[q]:
                key = tuple(sorted((i, j, k, l)))
                seen.add(key)
print('spectrum multisets summing to 20:', len(seen))
for key in sorted(seen):
    print([specs[i] for i in key], [len(single[specs[i]]) for i in key])
json.dump({'specs': [list(s) for s in specs], 'single': {str(i): single[s] for i, s in enumerate(specs)}, 'combos': sorted(seen)}, open('analysis/qpatterns.json', 'w'))
# Hanson's
H = {'X': [-1]*6, 'Y': [9,7,7,9,7,7], 'Z': [-1,-3,-3,-1,-1,-1], 'W': [-3,-1,-1,-1,-3,-3]}
for k_, v in H.items(): print(k_, spec(v))
