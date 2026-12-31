"""Rewrite 'fresh AND -> linear fan-out -> HMR + CZ debt' so the AND lands in its first fan-out target (no helper).
usage: rewrite_fanout.py in.kmb fresh.bin out.kmb [max_patterns]"""
import sys, struct, numpy as np, kmbfmt, fanout
CX, CZ, Z, CCX, HMR = 33, 32, 16, 49, 80
def main(src, fresh_path, out, limit=None):
    d, ops, off, C, depth = fanout.load(src)
    idx, starts = fanout.touch_lists(d, ops, off, C)
    tl = lambda x: idx[starts[x]:starts[x + 1]]
    def untouched(x, a, b):          # no op touches qubit x strictly inside (a, b)
        l = tl(x); i = np.searchsorted(l, a, 'right'); return i >= len(l) or l[i] >= b
    # bit readers (condition column) and writers (ch8) per bit
    o9 = np.flatnonzero(ops & 128); b9 = C[9][off[9][o9]].astype(np.int64)
    o8 = np.flatnonzero(ops & 64); b8 = C[8][off[8][o8]].astype(np.int64)
    r_ord = np.lexsort((o9, b9)); rb, ro = b9[r_ord], o9[r_ord]
    w_ord = np.lexsort((o8, b8)); wb, wo = b8[w_ord], o8[w_ord]
    def bit_reads(b, a, e):
        s, t = np.searchsorted(rb, [b, b + 1]); r = ro[s:t]; return r[(r > a) & (r < e)]
    def next_write(b, a):
        s, t = np.searchsorted(wb, [b, b + 1]); w = wo[s:t]; w = w[w > a]; return int(w[0]) if len(w) else len(ops)
    allccx = np.flatnonzero((ops & 127) == CCX); fresh = np.fromfile(fresh_path, dtype=np.uint8).astype(bool)
    used_q = {}; edits = {}; ins = {}; dele = set(); n_ok = 0; why = {}
    def rej(s): why[s] = why.get(s, 0) + 1
    for k in allccx[fresh]:
        k = int(k)
        o, (a, b, t), _, _ = fanout.operands(ops, off, C, k)
        if o != CCX or depth[k]: continue
        l = tl(t); j = np.searchsorted(l, k) + 1; uses = []; h = None
        while j < len(l):
            u = int(l[j]); ou, ru, bu, cu = fanout.operands(ops, off, C, u)
            if ou & 128 or depth[u]: break
            if ou == HMR and ru[0] == t: h = (u, bu); break
            if ou == CX and ru[0] == t: uses.append((u, 'CX', ru[1]))
            elif ou == CZ: uses.append((u, 'CZ', ru[1] if ru[0] == t else ru[0]))
            elif ou == Z: uses.append((u, 'Z', None))
            else: break
            j += 1
        if h is None: continue
        hk, r = h
        tg = [(u, x) for u, n, x in uses if n == 'CX']
        if not tg: continue
        # debt: exactly one reader of r before r's next write, and it is CZ a b if r
        nw = next_write(r, hk); rd = bit_reads(r, hk, nw)
        if len(rd) != 1: rej('bit reads'); continue
        dk = int(rd[0]); od, rdq, _, cd = fanout.operands(ops, off, C, dk)
        if od != (CZ | 128) or set(rdq) != {a, b} or depth[dk]: rej('debt form'); continue
        if not (untouched(a, k, dk) and untouched(b, k, dk)): rej('controls move'); continue
        # T1: a fan-out target untouched in (k, hk] except by its own fan-out CX
        T1 = None
        for u1, x in tg:
            if x in (a, b) or any(n == 'CZ' and y == x for _, n, y in uses): continue
            lx = tl(x); inside = lx[(lx > k) & (lx <= hk)]
            if list(inside) == [u1]: T1 = (u1, x); break
        if T1 is None: rej('no T1'); continue
        u1, x1 = T1
        okp = True; comp = []
        for u, n, x in uses:
            if u == u1: continue
            if n == 'CX':
                if x in (a, b) or not untouched(x, k, u): okp = False; break
                comp.append((CX, [x1, x]))
            elif n == 'CZ':
                if x == x1 or not untouched(x, k, u): okp = False; break
                comp.append((CZ, [x1, x]))
            else: comp.append((Z, [x1]))
        if not okp: rej('use moves'); continue
        qs = {a, b, t, x1} | {x for _, _, x in uses if x is not None}
        span = (k, dk)
        if any(q in used_q and not (used_q[q][1] < span[0] or used_q[q][0] > span[1]) for q in qs) or any(e in edits or e in dele or e in ins for e in [k, hk, dk] + [u for u, _, _ in uses]):
            rej('overlap'); continue
        for q in qs:
            lo, hi = used_q.get(q, (span[0], span[1])); used_q[q] = (min(lo, span[0]), max(hi, span[1])) if q in used_q else span
        ins[k] = comp
        edits[k] = (CCX, [a, b, x1])
        for u, n, x in uses:
            if u == u1: dele.add(u)
            elif n == 'CX': edits[u] = (CX, [x1, x])
            elif n == 'CZ': edits[u] = (CZ, [x1, x])
            else: edits[u] = (Z, [x1])
        dele.add(hk); dele.add(dk)
        n_ok += 1
        if limit and n_ok >= limit: break
    print('patterns rewritten', n_ok, 'rejections', why)
    write(src, d, ops, off, C, edits, ins, dele, out)
def write(src, d, ops, off, C, edits, ins, dele, out):
    B = {2: 2, 3: 2, 4: 2, 5: 5, 6: 5, 7: 7, 8: 8, 9: 9}
    pos = sorted(set(edits) | set(ins) | dele)
    cols = {j: [] for j in range(1, 10)}
    def add_row(o, qs, b8=None, b9=None):
        row = [o] + qs + ([b8] if o & 64 else []) + ([b9] if o & 128 else [])
        for j, v in zip(kmbfmt.channels(o), row):
            cols[j].append(np.array([v], dtype=np.uint8 if j == 1 else np.uint32))
    prev = 0
    def copy(a, e):                     # unchanged ops [a, e)
        if e <= a: return
        cols[1].append(ops[a:e])
        for j in range(2, 10):
            base = B[j]; m = off[base]
            lo = m[a]; hi = m[e] if e < len(ops) else len(C[j])
            cols[j].append(C[j][lo:hi])
    for p in pos:
        copy(prev, p)
        for o, qs in ins.get(p, []): add_row(o, qs)
        if p in dele: pass
        elif p in edits: o, qs = edits[p]; add_row(o, qs)
        else: copy(p, p + 1)
        prev = p + 1
    copy(prev, len(ops))
    cat = {j: np.concatenate(cols[j]) for j in cols}
    h = bytearray(open(src, 'rb').read(104))
    struct.pack_into('<9Q', h, 32, len(cat[1]), len(cat[2]), len(cat[5]), len(cat[7]), len(cat[8]), len(cat[9]), 0, 0, 0)
    with open(out, 'wb') as g:
        g.write(h)
        for r in d['regs']: g.write(struct.pack('<QQ', 0, len(r))); g.write(r)
        for j in range(1, 12):
            bts = cat[j].tobytes() if j <= 9 else d['cols'][j]
            g.write(struct.pack('<QQ', j, len(bts))); g.write(bts)
if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else None)
