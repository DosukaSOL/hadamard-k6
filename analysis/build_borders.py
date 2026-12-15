"""Build data/borders_type3.json from analysis/border_equiv.json (run qpatterns.py and border_equiv.py first)."""
import json, numpy as np
d = json.load(open('data/hanson_2396_certificate.json'))
K = np.array(d['K']); E = np.array(d['E'])
eq = json.load(open('analysis/border_equiv.json'))
out = {'K': K.tolist(),
       'source': 'K and the base E are from R. Hanson, A Hadamard Matrix of Order 2396 (2026), CC BY 4.0, '
                 'doi:10.5281/zenodo.24761030; the 432 variants are block-wise signed column permutations of E '
                 'found in this repository',
       'patterns': []}
row = lambda r: ''.join('+' if x > 0 else '-' for x in r)
for item in eq:
    Ep = np.hstack([E[:, 6*i:6*i+6][:, perm] * s for i, (perm, s) in enumerate(item['maps'])])
    out['patterns'].append({'pattern': item['pattern'], 'E': [row(r) for r in Ep]})
json.dump(out, open('data/borders_type3.json', 'w'))
print(len(out['patterns']), 'borders written')
