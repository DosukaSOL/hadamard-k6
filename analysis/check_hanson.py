"""Rebuild the published order-2396 matrix (Hanson 2026) with this repository's assembler and verify it."""
import hashlib, json, os, sys
import numpy as np
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path.insert(0, os.path.join(ROOT, 'verify'))
from theorem7 import assemble, is_hadamard
d = json.load(open(os.path.join(ROOT, 'data', 'hanson_2396_certificate.json')))
cert = dict(dims=d['dims'], coset=d['coset_ids'], X=d['X'], Y=d['Y'], Z=d['Z'], W=d['W'], K=d['K'], E=d['E'])
H = assemble(cert)
print('order', H.shape[0], 'Hadamard:', is_hadamard(H))
print('sha256 of uint8(H > 0):', hashlib.sha256((H > 0).astype(np.uint8).tobytes()).hexdigest())
coset = np.array(d['coset_ids'])
for name in 'XYZW':
    s = np.array(d[name]); print(name, 'row sum', int(s.sum()), 'coset sums', [int(s[coset == j].sum()) for j in range(6)])
