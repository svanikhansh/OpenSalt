"""Find 'fresh AND -> linear fan-out -> HMR' patterns (rewritable without the fresh qubit)."""
import sys, numpy as np, kmbfmt, collections
def load(path):
    d = kmbfmt.read(path); ops = d['cols'][1]; off, has = kmbfmt.offsets(ops); C = d['cols']
    depth = np.cumsum((ops == 129).astype(np.int64) - (ops == 1).astype(np.int64))
    depth = np.concatenate([[0], depth[:-1]])          # condition depth when op k executes
    return d, ops, off, C, depth
def operands(ops, off, C, k):
    o = int(ops[k]); a = (o >> 4) & 3; r = []
    if a == 3: i = off[2][k]; r = [int(C[2][i]), int(C[3][i]), int(C[4][i])]
    elif a == 2: i = off[5][k]; r = [int(C[5][i]), int(C[6][i])]
    elif a == 1: r = [int(C[7][off[7][k]])]
    b = int(C[8][off[8][k]]) if o & 64 else None
    c = int(C[9][off[9][k]]) if o & 128 else None
    return o, r, b, c
def touch_lists(d, ops, off, C):
    a = (ops >> 4) & 3
    i3 = np.flatnonzero(a == 3); i2 = np.flatnonzero(a == 2); i1 = np.flatnonzero(a == 1)
    idx = np.concatenate([i3, i3, i3, i2, i2, i1]); q = np.concatenate([C[2], C[3], C[4], C[5], C[6], C[7]]).astype(np.int64)
    o = np.lexsort((idx, q)); q, idx = q[o], idx[o]
    starts = np.searchsorted(q, np.arange(d['nq'] + 1))
    return idx, starts
def classify(path, fresh_path):
    d, ops, off, C, depth = load(path)
    idx, starts = touch_lists(d, ops, off, C)
    def tlist(x): return idx[starts[x]:starts[x + 1]]
    ccx = np.flatnonzero(ops == 49) ; fresh = np.fromfile(fresh_path, dtype=np.uint8).astype(bool)
    assert len(ccx) == len(fresh) or len(fresh) == (ops & 127 == 49).sum()
    allccx = np.flatnonzero((ops & 127) == 49)
    cands = allccx[fresh]
    stats = collections.Counter(); good = []
    for k in cands:
        k = int(k); o, (ca, cb, t), _, cond = operands(ops, off, C, k)
        if o != 49 or depth[k]: stats['conditional ccx'] += 1; continue
        tl = tlist(t); j = np.searchsorted(tl, k) + 1
        uses = []; end = None; bad = None
        while j < len(tl):
            u = int(tl[j]); ou, ru, bu, cu = operands(ops, off, C, u); name = ou & 127
            if name == 80 and ru[0] == t:
                if ou & 128 or depth[u]: bad = 'conditional hmr'
                end = (u, bu); break
            if ou & 128 or depth[u]: bad = 'conditional use'; break
            if name == 33 and ru[0] == t: uses.append(('CX', ru[1]))
            elif name == 32: uses.append(('CZ', ru[1] if ru[0] == t else ru[0]))
            elif name == 16: uses.append(('Z', None))
            elif name in (48, 49, 50) and t in ru[:2] if name != 50 else t == ru[0]: bad = 'toffoli control'; break
            else: bad = f'other use {name}'; break
            j += 1
        if bad: stats[bad] += 1; continue
        if end is None: stats['no hmr'] += 1; continue
        targets = [x for n, x in uses if n == 'CX']
        if not targets: stats['no fan-out target'] += 1; continue
        stats['clean pattern'] += 1; good.append((k, t, end[0], end[1], len(targets)))
    return stats, good
if __name__ == '__main__':
    stats, good = classify(sys.argv[1], sys.argv[2])
    for k, v in stats.most_common(): print(f'{v:7d} {k}')
    np.save('fanout_good.npy', np.array(good, dtype=np.int64))
