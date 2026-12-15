"""Bordered Goethals-Seidel assembler (Theorem 7 of Egan, Kotsireas, London, O Cathain,
arXiv:2610.27175v2), written from the statement in Hanson, "A Hadamard Matrix of Order 2396".

A certificate is a JSON object with
  dims : list of cyclic factor orders of G (G = Z_d0 x Z_d1 x ...), elements in lexicographic order
  coset: list of length |G| giving the coset number (0..k-1) of each element w.r.t. the subgroup S
  X,Y,Z,W : +-1 lists of length |G|
  K : (4(k-1)) x (4(k-1)) +-1 matrix,  E : (4(k-1)) x 4k +-1 matrix
F is recomputed from F = -(1/b) Mbar E^T K with b = 4(k-1), and must come out +-1.

Everything is exact integer arithmetic (numpy int64).
"""
import itertools
import json
import sys

import numpy as np


def group_tables(dims):
    elems = list(itertools.product(*[range(d) for d in dims]))
    index = {e: i for i, e in enumerate(elems)}
    v = len(elems)
    neg = np.array([index[tuple((-x) % d for x, d in zip(e, dims))] for e in elems])
    # sub[x, y] = index of (y - x)
    sub = np.empty((v, v), dtype=np.int32)
    arr = np.array(elems)
    for i, e in enumerate(elems):
        diff = (arr - np.array(e)) % np.array(dims)
        # mixed radix index
        idx = np.zeros(v, dtype=np.int64)
        for j, d in enumerate(dims):
            idx = idx * d + diff[:, j]
        sub[i] = idx
    return elems, neg, sub


def assemble(cert):
    dims = cert["dims"]
    coset = np.array(cert["coset"])
    k = int(coset.max()) + 1
    b = 4 * (k - 1)
    elems, neg, sub = group_tables(dims)
    v = len(elems)
    seqs = [np.array(cert[name], dtype=np.int64) for name in "XYZW"]
    for s in seqs:
        assert s.shape == (v,) and set(np.unique(s)) <= {-1, 1}
    dev = [s[sub] for s in seqs]  # [f]_{x,y} = f(y - x)
    Rm = np.zeros((v, v), dtype=np.int64)
    Rm[np.arange(v), neg] = 1
    A, B, C, D = dev
    BR, CR, DR = B @ Rm, C @ Rm, D @ Rm
    BtR, CtR, DtR = B.T @ Rm, C.T @ Rm, D.T @ Rm
    M = np.block([
        [A, BR, CR, DR],
        [-BR, A, DtR, -CtR],
        [-CR, -DtR, A, BtR],
        [-DR, CtR, -BtR, A],
    ])
    PiS = np.zeros((v, k), dtype=np.int64)
    PiS[np.arange(v), coset] = 1
    Pi = np.kron(np.eye(4, dtype=np.int64), PiS)
    K = np.array(cert["K"], dtype=np.int64)
    E = np.array(cert["E"], dtype=np.int64)
    assert K.shape == (b, b) and E.shape == (b, 4 * k)
    ssize = v // k
    num = Pi.T @ M @ Pi @ E.T @ K  # = -b*|S| * F
    den = b * ssize
    if not np.all(np.abs(num) == den):
        raise ValueError("border F is not +-1: the coset sums do not fit this border")
    F = -(num // den)
    H = np.block([[K, E @ Pi.T], [Pi @ F, M]])
    return H


def is_hadamard(H):
    n = H.shape[0]
    if H.shape != (n, n) or not np.all(np.abs(H) == 1):
        return False
    G = H.astype(np.int64) @ H.astype(np.int64).T
    return bool(np.array_equal(G, n * np.eye(n, dtype=np.int64)))


if __name__ == "__main__":
    cert = json.load(open(sys.argv[1]))
    H = assemble(cert)
    n = H.shape[0]
    ok = is_hadamard(H)
    print(f"order {n}: H H^T = {n} I  ->  {ok}")
    if ok and len(sys.argv) > 2:
        with open(sys.argv[2], "w") as fh:
            for row in H:
                fh.write("".join("+" if x > 0 else "-" for x in row) + "\n")
    sys.exit(0 if ok else 1)
