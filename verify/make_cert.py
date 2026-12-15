"""Turn four sequences found by search/engine into a full certificate and verify the Hadamard matrix.

usage: make_cert.py m1[,m2,..] "<4 sequences of +/->" out.json [matrix.txt]
The sequences live on G = Z_2 x Z_3 x Z_m1 x ..., elements in lexicographic order.
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from theorem7 import assemble, is_hadamard

HERE = os.path.dirname(os.path.abspath(__file__))
B = json.load(open(os.path.join(HERE, '..', 'data', 'borders_type3.json')))
PAT = {tuple(map(tuple, p['pattern'])): p['E'] for p in B['patterns']}


def main():
    ms = [int(x) for x in sys.argv[1].split(',')]
    M = int(np.prod(ms))
    seqs = [np.array([1 if c == '+' else -1 for c in s]) for s in sys.argv[2].split()]
    assert len(seqs) == 4 and all(len(s) == 6 * M for s in seqs)
    comp = [tuple(int(s[q*M:(q+1)*M].sum()) for q in range(6)) for s in seqs]
    norm = [tuple(x - min(c) for x in c) for c in comp]
    # try every assignment of the four blocks to the roles (X, Y, Z, W)
    import itertools
    for perm in itertools.permutations(range(4)):
        key = tuple(norm[i] for i in perm)
        if key in PAT:
            E = [[1 if c == '+' else -1 for c in row] for row in PAT[key]]
            cert = {'dims': [2, 3] + ms, 'coset': [q for q in range(6) for _ in range(M)],
                    'X': seqs[perm[0]].tolist(), 'Y': seqs[perm[1]].tolist(), 'Z': seqs[perm[2]].tolist(), 'W': seqs[perm[3]].tolist(),
                    'K': B['K'], 'E': E}
            H = assemble(cert)
            ok = is_hadamard(H)
            n = H.shape[0]
            print(f'coset sums {[comp[i] for i in perm]}')
            print(f'order {n}: H H^T = {n} I -> {ok}')
            if ok:
                json.dump(cert, open(sys.argv[3], 'w'))
                if len(sys.argv) > 4:
                    with open(sys.argv[4], 'w') as fh:
                        for row in H: fh.write(''.join('+' if x > 0 else '-' for x in row) + '\n')
            return 0 if ok else 1
    print('no border for these coset sums', comp)
    return 1


if __name__ == '__main__':
    sys.exit(main())
