"""Check that a text file of n lines of n characters (+ and -) is a Hadamard matrix.  Exact integer arithmetic."""
import sys
import numpy as np
rows = [l.strip() for l in open(sys.argv[1]) if l.strip()]
n = len(rows)
assert all(len(r) == n and set(r) <= {'+', '-'} for r in rows), 'not an n x n +/- matrix'
H = np.array([[1 if c == '+' else -1 for c in r] for r in rows], dtype=np.int64)
ok = bool(np.array_equal(H @ H.T, n * np.eye(n, dtype=np.int64)))
print(f'order {n}: H H^T = {n} I -> {ok}')
sys.exit(0 if ok else 1)
