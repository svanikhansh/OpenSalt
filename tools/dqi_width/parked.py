"""Qubits untouched in [A, B): last touch before A and first touch after B (op indices)."""
import sys, numpy as np, kmbfmt
def touches(path):
    d = kmbfmt.read(path); ops = d['cols'][1]; a = (ops >> 4) & 3; C = d['cols']
    i3 = np.flatnonzero(a == 3); i2 = np.flatnonzero(a == 2); i1 = np.flatnonzero(a == 1)
    idx = np.concatenate([i3, i3, i3, i2, i2, i1]); q = np.concatenate([C[2], C[3], C[4], C[5], C[6], C[7]]).astype(np.int64)
    o = np.lexsort((idx, q)); return q[o], idx[o], d['nq'], ops
def parked(path, A, B):
    q, idx, nq, ops = touches(path)
    out = []
    for x in range(nq):
        s, e = np.searchsorted(q, [x, x + 1]); k = idx[s:e]
        i = np.searchsorted(k, A); j = np.searchsorted(k, B)
        if i == j:
            out.append((x, int(k[i - 1]) if i else -1, int(k[j]) if j < len(k) else -1))
    return out
if __name__ == '__main__':
    A, B = int(sys.argv[2]), int(sys.argv[3])
    for x, lt, ft in parked(sys.argv[1], A, B): print(x, lt, ft)
