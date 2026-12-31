"""Host a linear-form helper on one of its own constituents: for a zero->zero lifetime of qubit t that starts and ends
with runs of CX x->t, pick c in both runs (unconditional) that is untouched in between; rename t -> c inside the
lifetime and drop the two CX c->t.   usage: rewrite_rename.py in.kmb intervals.bin out.kmb"""
import sys, numpy as np, fanout, rewrite_fanout as RF
CX, X = 33, 17
def main(src, ivp, out):
    d, ops, off, C, depth = fanout.load(src)
    idx, starts = fanout.touch_lists(d, ops, off, C)
    tl = lambda x: idx[starts[x]:starts[x + 1]]
    iv = np.fromfile(ivp, dtype=np.int64).reshape(-1, 3)
    iv = iv[iv[:, 0] >= 0]
    busy = {}     # c -> list of (s, e) already hosting
    edits = {}; dele = set(); n = 0; why = {}
    def rej(s): why[s] = why.get(s, 0) + 1
    for t, s, e in iv:
        t, s, e = int(t), int(s), int(e)
        l = tl(t); lt = l[(l >= s) & (l <= e)]
        if len(lt) < 3: rej('short'); continue
        def run(seq):
            xs = {}; ok_ops = []
            for u in seq:
                u = int(u); o, r, b, c = fanout.operands(ops, off, C, u)
                if (o & 127) == CX and r[1] == t: xs.setdefault(r[0], []).append((u, o == CX and not depth[u])); ok_ops.append(u)
                elif (o & 127) == X and r[0] == t: ok_ops.append(u)
                else: break
            return xs, ok_ops
        bs, bops = run(lt); be, eops = run(lt[::-1])
        if not bops or not eops or bops[-1] >= eops[-1]: rej('no runs'); continue
        host = None
        for c in bs:
            if c not in be or c == t: continue
            sc = [x for x in bs[c] if x[1]]; ec = [x for x in be[c] if x[1]]
            if len(bs[c]) != 1 or len(be[c]) != 1 or not sc or not ec: continue
            u0, u1 = sc[0][0], ec[0][0]
            lc = tl(c); inside = lc[(lc >= s) & (lc <= e)]
            if sorted(inside.tolist()) != sorted({u0, u1}): continue
            if any(not (e2 < s or s2 > e) for s2, e2 in busy.get(c, [])): continue
            host = (c, u0, u1); break
        if host is None: rej('no host'); continue
        c, u0, u1 = host
        if any(int(u) in edits or int(u) in dele for u in lt): rej('overlap'); continue
        for u in lt:
            u = int(u)
            if u in (u0, u1): dele.add(u); continue
            o, r, b, cb = fanout.operands(ops, off, C, u)
            edits[u] = (o, [c if q == t else q for q in r], b, cb)
        busy.setdefault(c, []).append((s, e)); n += 1
    print('lifetimes rehosted', n, 'of', len(iv), why)
    write(src, d, ops, off, C, edits, dele, out)
def write(src, d, ops, off, C, edits, dele, out):
    import struct, kmbfmt
    B = {2: 2, 3: 2, 4: 2, 5: 5, 6: 5, 7: 7, 8: 8, 9: 9}
    cols = {j: [] for j in range(1, 10)}
    def add_row(o, qs, b8, b9):
        row = [o] + qs + ([b8] if o & 64 else []) + ([b9] if o & 128 else [])
        for j, v in zip(kmbfmt.channels(o), row): cols[j].append(np.array([v], dtype=np.uint8 if j == 1 else np.uint32))
    def copy(a, e):
        if e <= a: return
        cols[1].append(ops[a:e])
        for j in range(2, 10):
            m = off[B[j]]; lo = m[a]; hi = m[e] if e < len(ops) else len(C[j]); cols[j].append(C[j][lo:hi])
    prev = 0
    for p in sorted(set(edits) | dele):
        copy(prev, p)
        if p in edits: add_row(*edits[p])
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
    main(*sys.argv[1:4])
