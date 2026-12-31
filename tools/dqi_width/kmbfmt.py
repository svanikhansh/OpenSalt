"""Minimal KMB reader: header sizes, register sections, column streams (layout from Atakan Aldemir's parser)."""
import struct, numpy as np

def channels(op):
    a = [1] + [[], [7], [5, 6], [2, 3, 4]][op >> 4 & 3]
    return a + ([8] if op & 64 else []) + ([9] if op & 128 else [])

def read(path, cols=range(1, 12)):
    with open(path, 'rb') as f:
        h = f.read(104)
        ver, nq, nb, nreg = struct.unpack_from('<4I', h, 16)
        sizes = struct.unpack_from('<9Q', h, 32)
        regs = []
        for _ in range(nreg):
            t, n = struct.unpack('<QQ', f.read(16)); regs.append(f.read(n))
        cols_out = {}
        for j in range(1, 12):
            t, n = struct.unpack('<QQ', f.read(16)); assert t == j, (t, j)
            data = f.read(n)
            if j in cols:
                cols_out[j] = np.frombuffer(data, dtype=np.uint8 if j == 1 else np.uint32) if j <= 9 else data
        return dict(ver=ver, nq=nq, nb=nb, nreg=nreg, sizes=sizes, regs=regs, cols=cols_out)


def offsets(ops):
    """Per-op start index into each operand column (channels 2..9), as int64 arrays."""
    a = (ops >> 4) & 3
    has = {2: a == 3, 5: a == 2, 7: a == 1, 8: (ops & 64) > 0, 9: (ops & 128) > 0}
    return {j: np.concatenate([[0], np.cumsum(m)])[:-1].astype(np.int64) for j, m in has.items()}, has


def write_subset(src, idx, out):
    """Write a KMB holding only the ops at positions idx (same registers)."""
    d = read(src)
    ops = d['cols'][1]; off, has = offsets(ops)
    idx = np.asarray(idx)
    sub = ops[idx]
    cols = {1: sub}
    for j, base in ((2, 2), (3, 2), (4, 2), (5, 5), (6, 5), (7, 7), (8, 8), (9, 9)):
        m = has[base][idx]
        cols[j] = d['cols'][j][off[base][idx][m]]
    with open(src, 'rb') as f:
        h = bytearray(f.read(104))
    sizes = [len(sub), len(cols[2]), len(cols[5]), len(cols[7]), len(cols[8]), len(cols[9]), 0, 0, 0]
    struct.pack_into('<9Q', h, 32, *sizes)
    with open(out, 'wb') as g:
        g.write(h)
        for r in d['regs']:
            g.write(struct.pack('<QQ', 0, len(r))); g.write(r)
        for j in range(1, 12):
            b = cols[j].tobytes() if j <= 9 else d['cols'][j]
            g.write(struct.pack('<QQ', j, len(b))); g.write(b)
