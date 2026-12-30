# Licensed under the Apache License, Version 2.0.
# Original circuit builder: Syed Asad Ali. Decoder: Atakan Aldemir's one-square decoder 14a1e38b ("QCC: One Square,
# Two XOR Networks" V2, rebuilt by stage_dqi_square), on Atakan Aldemir, maoxin123, Mingkang Yan and the other
# authors named in its notices.
# Two-parity cache and conditional borrowing: Atakan Aldemir, "QCC: Measure Early, Fix the Phase Later" V3 (public
# Kaggle notebook, Dec 30 2026, Apache-2.0), code cells 11, 13, 15, 17, 18 and 19, unchanged except that the
# notebook-level lines (input paths, the final asserts and prints) are gathered in ``build`` below.
"""Atakan Aldemir's Measure Early V3 decoder: 14a1e38b -> 6bf5eecb.

In four branches of the decoder (each enabled by a measurement, so half the shots), six of the 87 return products
feed just two output directions. Two parities are saved before the 18 readouts, the six products are skipped on the
way back, and the phase check borrows eleven inputs as temporary targets (conditional borrowing). Per active branch
116.5 -> 111.5 Toffoli equivalents: about -10 per shot (315,389.23 -> 315,380.24 at the default salt). Four binary
windows of the KMB column streams are replaced at pinned offsets; every window is proved (all branch outcomes, a
negative control, 54 phase identities) before it is written.
"""
import hashlib
from pathlib import Path

SOURCE_SHA = '14a1e38bfd50f7a4811ba277e61e4e604234504aa2fbf2d8ebe1d3aa17d02b3b'
CACHE_SHA = '6bf5eecb491d29e0a861a9cf8788a453a083e89dee8dcc5522af141db72d2ea5'
blocks = None

# ---- Atakan Aldemir, Measure Early V3, code cell 11 ----
from collections import Counter
from functools import reduce
from operator import xor
import struct, hashlib, sys

def rank_basis(vectors):
    space = {}
    for x in vectors:
        while x and x.bit_length() in space:
            x ^= space[x.bit_length()]
        if x:
            space[x.bit_length()] = x
    return space

def bits(x):
    while x:
        yield ((x & -x).bit_length() - 1)
        x &= x - 1

def channels(op):
    a = [1] + [[], [7], [5, 6], [2, 3, 4]][op >> 4 & 3]
    return a + ([8] if op & 64 else []) + ([9] if op & 128 else [])

def pack_rows(rows):
    streams = {i: bytearray() for i in range(1, 10)}
    for row in rows:
        assert len(row) == len(channels(row[0]))
        for i, x in zip(channels(row[0]), row):
            streams[i].extend(struct.pack('<B' if i == 1 else '<I', x))
    return streams

def fields(f):
    h = f.read(104)
    assert struct.unpack_from('<4I', h, 16) == (2, 900, 106024, 4165)
    for _ in range(4165):
        t, n = struct.unpack('<QQ', f.read(16))
        assert not t
        f.seek(n, 1)
    b = {}
    for i in range(1, 10):
        t, n = struct.unpack('<QQ', f.read(16))
        assert t == i
        b[i] = f.tell()
        f.seek(n, 1)
    return b
def load_window(f, positions, span, offset):
    lo, hi = span
    f.seek(positions[1] + lo)
    opcodes = f.read(hi - lo)
    counts = [0] * 10
    for op, n in Counter(opcodes).items():
        for j in channels(op):
            counts[j] += n
    readers = {}
    for j in range(2,10):
        f.seek(positions[j] + 4*offset[j])
        readers[j] = iter(memoryview(f.read(4*counts[j])).cast('I'))
    return span, offset, [[op] + [next(readers[j]) for j in channels(op)[1:]] for op in opcodes]

layout = [[(153134945, 153172945), [0, 153134945, 254229, 254229, 254229, 35598267, 35598267, 261808, 54754181, 58926263]], [(154250769, 154288769), [0, 154250769, 259907, 259907, 259907, 36515977, 36515977, 275675, 54778229, 59098981]], [(157535883, 157573883), [0, 157535883, 269341, 269341, 269341, 38975310, 38975310, 317543, 54859523, 59607886]], [(157956969, 157994969), [0, 157956969, 272170, 272170, 272170, 39345702, 39345702, 321518, 54864842, 59649284]]]
anchors = [a[0] + 19000 for a, off in layout]
def get(k):
    (lo, hi), off, raw = blocks[k]
    i = 19000
    l = i
    while raw[l][0] != 17:
        l -= 1
    while raw[l - 1][0] == 17:
        l -= 1
    a = l
    while raw[a][0] == 17:
        a += 1
    r = i
    while raw[r][0] != 17:
        r += 1
    ids = [g[1] for g in raw[l:a]]
    clean = set((x[3] for x in raw[a:r] if x[0] == 49))
    assert set(ids) == set((z[1] for z in raw[r:r + len(ids)]))
    return (raw, l, a, r, r + len(ids), ids, clean)


# ---- cell 13 ----
def make_tree(k):
    w, l, a, r, z, L, C = get(k)
    Q = list(dict.fromkeys(L))
    neg = {x for x in Q if L.count(x) % 2}
    j = next((i for i in range(z, len(w)) if w[i][0] == 80))
    h = w[j:j + 24]
    assert all((o == 80 for o, *p in h))
    hm = {x: y for _, x, y in h}
    assert set(hm) == set(Q)
    stop = j + 24
    sign = {x: [] for x in Q}
    post = []
    for row in w[z:j]:
        op, x, y = row
        if x in hm or y in hm:
            assert op == 33 and x not in hm and (y in hm)
            sign[y].append(x)
        else:
            post.append(row)
    assert w[z:j] == [g for g in w[z:j] if g[2] in hm] + post
    Q = sorted(Q, key=lambda q: q not in neg)
    pool = sorted(C)[2:]
    out = []
    tmp = 106023

    def emit(*u):
        out.append(list(u))

    def ladder(V, F):
        t = V[0]
        g = []
        for v, target in zip(V[1:], F):
            emit(49, t, v, target)
            g.append((t, v, target))
            t = target
        assert len(g) + 1 == len(V)
        return g

    def erase(gates):
        for x, y, t in reversed(gates):
            emit(80, t, tmp)
            emit(160, x, y, tmp)

    def drop(q):
        for x in sign[q]:
            emit(33, x, q)
        emit(80, q, hm[q])
    for q in sorted(neg):
        emit(17, q)
    H = []
    o = 0
    # Group sizes, then the number of controls lent by each group.
    sizes = [5, 4, 3, 2]
    take = [3, 3, 3, 2]
    regs = [hm[q] for q in Q[14:18]]
    for n, d, b in zip(sizes, take, regs):
        block = Q[o:o + n]
        o += n
        t = ladder(block, pool)
        erase(t[:-1])
        v = t[-1][-1]
        pool.remove(v)
        H.append((block, v, b, block[:d]))
    A, B, G, J = H
    assert not pool
    D = [u for _, _, _, L in reversed(H) for u in L]
    assert len(D) == 11 and set(D) <= neg
    for q in D:
        emit(17, q)
    raw = Q[o:]
    J0, J1, C0, C1, C2, B0, B1, B2, A0, A1, A2 = D
    g = [(raw[2 * i], raw[2 * i + 1], D[i]) for i in range(5)]
    g += [(J0, J1, B0), (C0, C1, B1), (C2, G[1], B2), (B0, B1, A0), (B2, J[1], A1), (A0, A1, A2)]
    for x, y, q in g:
        emit(49, x, y, q)
    emit(48, A2, B[1], A[1])

    def measure_pair(pair):
        for V, v, b, T in pair:
            emit(80, v, b)
            pool.append(v)

    def pay(group, steps):
        V, v, b, T = group
        assert set(T) == {q for layer in steps for _, _, q in layer}
        emit(129, b)
        for layer in steps:
            for x, y, q in layer:
                emit(49, x, y, q)
        for q in T:
            emit(17, q)
        if len(V) == 2:
            emit(32, *V)
        else:
            t = ladder(V[:-2], pool)
            emit(48, t[-1][2] if t else V[0], *V[-2:])
            erase(t)
        for q in T:
            emit(17, q)
        emit(1)
        emit(66, b)
        for layer in steps:
            for x, y, q in layer:
                drop(q)
            emit(129, b)
            for x, y, q in layer:
                emit(160, x, y, hm[q])
            emit(1)
    measure_pair([A, B])
    pay(A, [g[10:], g[8:10]])
    pay(B, [g[5:8]])
    measure_pair([G, J])
    pay(G, [g[2:5]])
    pay(J, [g[:2]])
    for q in sorted(neg - set(D)):
        emit(17, q)
    for _, q, b in h:
        if q not in D:
            drop(q)
    out.extend(post)
    assert all((v < 900 for g in out for v in g[1:1 + (g[0] >> 4 & 3)]))
    assert not any(set(g[1:1+(g[0] >> 4 & 3)]) & (C-set(pool)) for g in out)
    return (w[l:stop], out, Q, hm, set(pool), (anchors[k] + l - 19000, anchors[k] + stop - 19000), D)


# ---- cell 15 ----
def mult(x, y):
    w = set()
    for u in x:
        for v in y:
            w.symmetric_difference_update((u | v,))
    return w

def compare(rows, hm, C, flags, skip=None):
    i = 0
    cond = [True]
    b = {}
    count = 0
    states = [{1 << q} if q not in C else set() for q in range(900)]
    phase = set()
    names = {}
    next_id = 2000
    H = Counter()
    for j, (op, *u) in enumerate(rows):
        if op == 129:
            assert len(cond) == 1 and b[u[0]] in [set(), {0}]
            cond.append(bool(b[u[0]]))
            continue
        if op == 1:
            cond.pop()
            continue
        if not cond[-1]:
            continue
        if op in (49, 48):
            count += 1
        if op == 17:
            states[u[0]] ^= {0}
        elif op == 33:
            states[u[1]] ^= states[u[0]]
        elif op == 34:
            states[u[0]], states[u[1]] = (states[u[1]], states[u[0]])
        elif op == 49:
            states[u[2]] ^= mult(states[u[0]], states[u[1]])
        elif op == 48:
            phase ^= mult(mult(states[u[0]], states[u[1]]), states[u[2]])
        elif op == 32:
            phase ^= mult(states[u[0]], states[u[1]])
        elif op == 80:
            q, f = u
            if q in hm:
                assert f == hm[q]
                H[q] += 1
                v = {1 << 900 + q}
            elif f != 106023:
                v = {0} if flags >> i & 1 else set()
                i += 1
            else:
                v = {1 << next_id}
                next_id += 1
            phase ^= mult(states[q], v)
            states[q] = set()
            b[f] = v
        elif op == 66:
            b[u[0]] ^= {0}
        elif op == 160:
            if j != skip:
                phase ^= mult(mult(states[u[0]], states[u[1]]), b[u[2]])
        else:
            raise ValueError(op)
    assert set(H) == set(hm) and set(H.values()) == {1}
    assert all((b[f] == {1 << 900 + q} for q, f in hm.items())) and len(cond) == 1
    assert all((not states[q] for q in C))
    return ((states, phase), count, i)

def certify(k, fn=make_tree):
    orig, new, Q, hm, C, where, D = fn(k)
    amounts = []
    ref = None
    details = []
    for rows in (orig, new):
        raw, l, a, r, z, L, cc = get(k)
        C = cc
        pre = [[17, q] for q in Q if L.count(q) % 2]
        val, n, p = compare(pre + rows, hm, C, 0)
        if ref is None:
            ref = val
        length = 1 << p
        cc = []
        for b in range(length):
            outcome, c, t = compare(pre + rows, hm, C, b)
            assert t == p
            assert outcome == ref, (k, b, t, len(outcome[1] ^ ref[1]), sum((x != y for x, y in zip(outcome[0], ref[0]))))
            cc.append(c)
        amounts.append(sum(cc) / length)
        details.append(dict(paths=length, counts=cc))
    fault = next((j for j, g in enumerate(new) if g[0] == 160 and g[3] == hm[D[-1]]))
    bad = compare(pre + new, hm, C, 0, skip=fault + len(pre))[0]
    assert bad[0] == ref[0] and bad[1] != ref[1]
    return dict(k=k, lo=where[0], end=where[1], borrow=D, means=amounts, details=details, symbolic_monomials=len(ref[1]), wrong_without_one_cz=len(bad[1] ^ ref[1]), ops=[len(orig), len(new)])



# ---- cell 17 ----
from operator import or_

def share(rows, phase=False):
    data = [tuple(v) for v in rows]
    assert len(set(data)) == len(data)
    dims = 2 if phase else 3
    space = [reduce(or_, (x[d] for x in data), 0) for d in range(dims)]
    assert sum((x.bit_count() for x in space)) == reduce(or_, space, 0).bit_count()

    def saved(i, j):
        return sum((max(0, (data[i][d] & data[j][d]).bit_count() - 1) for d in range(dims)))
    n = len(data)
    weights = [[saved(i, j) if i != j else 0 for j in range(n)] for i in range(n)]
    labels = list(range(n))
    links = [[] for _ in data]
    edges = sorted(((-weights[i][j], i, j) for i in range(n) for j in range(i)))
    for _, i, j in edges:
        if labels[i] == labels[j] or max(len(links[i]), len(links[j])) >= 2:
            continue
        links[i].append(j)
        links[j].append(i)
        a, b = (labels[i], labels[j])
        labels = [a if x == b else x for x in labels]
    i = next((i for i, g in enumerate(links) if len(g) < 2))
    order = []
    while True:
        order.append(i)
        q = [x for x in links[i] if x not in order]
        if not q:
            break
        i = q[0]
    assert len(order) == n

    def schedule(d):
        masks = [data[i][d] for i in order]
        best = [(0, [])]
        for j, m in enumerate(masks):
            common = m
            cost = 2 * (m.bit_count() - 1)
            choices = []
            for i in range(j, -1, -1):
                if i < j:
                    common &= masks[i]
                    if not common:
                        break
                    cost += 2 * (masks[i].bit_count() - (masks[i] & masks[i + 1]).bit_count())
                p = next(bits(common))
                choices.append((best[i][0] + cost, best[i][1] + [p] * (j - i + 1)))
            best.append(min(choices))
        return best[-1]
    runs = [schedule(d) for d in range(dims)]
    result = []
    prev = [(0, 0)] * dims
    for idx in range(n + 1):
        now = []
        for d in range(dims):
            p, M = prev[d]
            q, N = (runs[d][1][idx], data[order[idx]][d]) if idx < n else (0, 0)
            now.append((q, N))
            changes = [(p, M ^ N)] if p == q else [(p, M), (q, N)]
            for a, x in changes:
                for b in bits(x):
                    if b != a:
                        result.append([33, a, b] if d == 2 else [33, b, a])
        if idx < n:
            if phase:
                result.append([160, now[0][0], now[1][0], data[order[idx]][2]])
            else:
                result.append([49] + [x[0] for x in now])
        prev = now
    assert len(result) == n + sum((x[0] for x in runs))
    return result

def check_phase(data, seq):
    V = [1 << i for i in range(900)]
    g = []
    for op, x, y, *u in seq:
        if op == 33:
            V[y] ^= V[x]
        else:
            assert op == 160
            g.append((V[x], V[y], u[0]))
    assert sorted(g) == sorted(data) and V == [1 << i for i in range(900)]

def lay(k):
    w, l, a, r, z, L, C = get(k)
    E = next((i for i in range(l - 1, 0, -1) if w[i][0] == 129)) + 1
    H = [i for i in range(E, l) if w[i][0] == 80]
    assert len(H) == 18
    F = [i for i in range(z, len(w)) if w[i][0] == 49][:87]
    U = [i for i in range(F[-1], len(w)) if w[i][0] == 80][0]
    return (w, l, z, E, H, F, U, C)

def par(x, B):
    return reduce(xor, (B[i] for i in bits(x)), 0)

def solver(V):
    b = {}

    def decode(u, v=0):
        while u and u.bit_length() in b:
            t, s = b[u.bit_length()]
            u ^= t
            v ^= s
        return (u, v)
    for i, w in enumerate(V):
        x, m = decode(w, 1 << i)
        if x:
            b[x.bit_length()] = (x, m)

    def exact(x):
        u, v = decode(x)
        assert u == 0, ('miss', list(bits(u))[:10])
        return v
    return exact

def front(k):
    w, l, z, E, H, F, U, C = lay(k)
    i = next((t for t in range(F[0], 0, -1) if w[t][0] not in (33, 34, 49))) + 1
    j = next((t for t in range(F[-1], U) if w[t][0] == 160))
    D = [w[t][1] for t in H]
    X, Y = sorted(C)[:2]
    assert set(D) == {row[1] for row in w[z:z + 24] if row[0] == 80} - ({row[1] for row in w[z:z + 24] if row[0] == 80} - set(D))
    assert not any((set(C) & set(g[1:1 + (g[0] >> 4 & 3)]) for g in w[H[0]:l] + w[z:j]))
    V = [1 << t for t in range(900)]
    M = []
    for op, x, y, *u in w[i:j]:
        if op == 33:
            V[y] ^= V[x]
        elif op == 34:
            V[x], V[y] = (V[y], V[x])
        else:
            assert op == 49
            M.append([V[x], V[y]])
            V[u[0]] ^= 1 << 900 + len(M) - 1
    assert len(M) == 87
    R = [sum((1 << q for q, v in enumerate(V) if v >> 900 + t & 1)) for t in range(87)]
    assert len(rank_basis(R[:6])) == 2 and all((V[x] == 1 << x for x in range(900) if x not in D))
    SD = sum((1 << x for x in D))
    assert all((not (x | y) & SD for x, y in M))
    assert all((not r & ~SD for r in R))
    # Pick pivot rows whose restrictions to the first six columns are independent.
    a, b = next(((a, b) for a in D for b in D if V[a] >> 900 & 63 and V[b] >> 900 & 63 and (V[a] ^ V[b]) >> 900 & 63))

    def coord(r):
        return (r >> a & 1) + 2 * (r >> b & 1)
    Z = {coord(r): r for r in R[:6]}
    Z[0] = 0
    assert len(Z) == 4 and Z[1] ^ Z[2] == Z[3] and all((Z[coord(r)] == r for r in R[:6]))
    # Save both parities before the original 18 readouts.
    head = [[33, a, X], [33, b, Y]]
    out = []
    for (x, y), r in zip(M[6:], R[6:]):
        u = r ^ Z[coord(r)]
        assert u and (not coord(u))
        out.append((x, y, u))
    out = share(out)
    for q, idx in [(X, 1), (Y, 2)]:
        out += [[33, q, p] for p in bits(Z[idx])]
    out.extend([[33, a, X], [33, b, Y]])
    for q in D:
        mask = (V[q] ^ 1 << q) % (1 << 900)
        assert mask & SD == 0
        out += [[33, v, q] for v in bits(mask)]
    # Compare every output in the independent-product basis.
    V2 = [1 << t if t not in D else 0 for t in range(900)]
    V2[X] = V[a] >> 900 << 900
    V2[Y] = V[b] >> 900 << 900
    for op, x, y, *u in out:
        if op == 33:
            V2[y] ^= V2[x]
        else:
            g = [V2[x], V2[y]]
            assert g in M[6:]
            V2[u[0]] ^= 1 << 900 + M.index(g)
    for q in range(900):
        assert V2[q] == (0 if q in (X, Y) else V[q] ^ (1 << q if q in D else 0)), q
    return ([(H[0], H[0], head), (i, j, out)], dict(pre=[a, b], kept=[X, Y], ranks=[len(rank_basis(R)), len(rank_basis(R[:6]))], removed=6, remaining=81))

def lift(x, y):
    z = 0
    for i in bits(x):
        z ^= y << 900 * i
    return z

def verify(k):
    w, l, z, E, H, F, U, C = lay(k)
    D = [w[t][1] for t in H]
    G = {w[t][2]: 1 << i for i, t in enumerate(H)}
    V = [1 << i for i in range(900)]
    products = []
    masks = [0] * 18
    for t in range(H[0], U):
        if l <= t < z:
            continue
        op, *p = w[t]
        if op == 33:
            V[p[1]] ^= V[p[0]]
        elif op == 34:
            V[p[0]], V[p[1]] = (V[p[1]], V[p[0]])
        elif op == 49:
            products.append((V[p[0]], V[p[1]]))
            V[p[2]] ^= 1 << 900 + len(products) - 1
        elif op == 80:
            V[p[0]] = 0
        elif op == 64:
            G[p[0]] = 0
        elif op == 194:
            G[p[0]] ^= G[p[1]]
        elif op == 160:
            if t < l:
                x, y, f = p
                for q in bits(G[f]):
                    masks[q] ^= lift(V[x], V[y])
        else:
            raise AssertionError(op)
    out = []
    for q, d in enumerate(D):
        ans = 0
        for j in bits(V[d] >> 1098):
            ans ^= lift(*products[198 + j])
        out.append((masks[q] ^ ans).bit_count())
    return out


# ---- cell 18 ----
def site():
    w, l, a, r, z, L, C = get(2)
    P = [i for i in range(l) if w[i][0] == 49][-198:]
    F = [i for i in range(z, len(w)) if w[i][0] == 49]
    ix = [i for i in range(z, F[0]) if w[i][0] == 80][24:]
    U = [w[t][1] for t in ix]
    A = [1 << x for x in range(900)]
    M = []
    for i in range(P[0] - 120, F[87]):
        if i == l:
            before = A[:]
        if i == ix[0]:
            mid = A[:]
        if i == F[0]:
            late = A[:]
        if l <= i < z:
            continue
        op, *u = w[i]
        if op == 33:
            A[u[1]] ^= A[u[0]]
        elif op == 34:
            A[u[0]], A[u[1]] = (A[u[1]], A[u[0]])
        elif op == 49:
            M.append([A[u[0]], A[u[1]]])
            A[u[2]] ^= 1 << 900 + len(M) - 1
        elif op == 80:
            A[u[0]] = 0
    return (w, l, z, P, F, ix, U, C, mid, late, M)

def middle():
    w, l, z, P, F, ix, U, C, mid, late, M = site()
    X, Y = sorted(C)[:2]
    T = U + [X, Y]
    start = next((i for i in range(z, ix[0] + 1) if set(w[i][1:1 + (w[i][0] >> 4 & 3)]) & set(T)))
    assert start == ix[0] - 1
    mid[w[start][2]] ^= mid[w[start][1]]
    assert M[12:18] == M[198:204]
    assert not any((set(w[i][1:3]) & set(C) for i in range(P[0], l)))
    # Factor the first 18 product columns through eight physical wires.
    col = [sum((1 << q for q, x in enumerate(mid) if q not in T and x >> 900 + t & 1)) for t in range(18)]
    B = []
    for v in col:
        if len(rank_basis(B + [v])) > len(B):
            B.append(v)
    assert len(B) == 8 and len(rank_basis(col[:12])) == 6
    co = solver(B)
    coeff = [co(r) for r in col]
    assert all((par(c, B) == r for c, r in zip(coeff, col)))
    available = [x if q not in T and x.bit_length() <= 900 else 0 for q, x in enumerate(mid)]
    lookup = solver(available)
    pair = [(lookup(x), lookup(y)) for x, y in M[:18]]
    new = []
    for idx, g in enumerate(w[P[0] - 1:P[17] + 1], P[0] - 1):
        if g[0] == 33 and g[2] in U:
            continue
        assert not set(g[1:]) & set(T)
        if g[0] == 49:
            update = [[33, g[3], T[b]] for b in bits(coeff[P.index(idx)])]
            new += update + [g] + update[::-1]
        else:
            new.append(g)
    between = w[P[17] + 1:l]
    assert not any((set(g[1:]) & set(T) for g in between))
    out = []
    ff = {w[t][2] for t in ix}
    # Discharge the eight cached parities with one CZ for each participating product.
    for idx, q in enumerate(T):
        out.extend([[33, q, v] for v in bits(B[idx])])
        f = w[ix[idx]][2] if idx < 6 else 106023
        out.append([80, q, f])
        czs = [(x, y, f) for (x, y), m in zip(pair, coeff) if m >> idx & 1]
        seq = share(czs, True)
        check_phase(czs, seq)
        out += seq
    for g in w[start:F[5] + 1]:
        if g[0] == 80:
            assert g[1] in T
            continue
        if g[0] == 33 and g[1] in T:
            continue
        if g[0] == 160:
            assert g[3] in ff
            continue
        if g[0] == 49:
            continue
        assert g[0] in (33, 34) and (not set(g[1:]) & set(T))
        out.append(g)
    assert all((not (g[0] in (160, 129, 144, 161) and g[-1] in ff) for g in w[F[5] + 1:]))
    return ([(P[0] - 1, P[17] + 1, new), (start, F[5] + 1, out)], dict(kept=T, ranks=[6, len(B)], removed=6, remaining=81))

def assemble(k):
    cert = certify(k, make_tree)
    assert cert['means'] == [29.5, 30.5]
    w, l, a, r, z, L, C = get(k)
    orig, new, *_ = make_tree(k)
    mods, m = middle() if k == 2 else front(k)
    edits = sorted(mods + [(l, l + len(orig), new)])
    low = edits[0][0]
    high = edits[-1][1]
    post = []
    i = low
    for p, b, x in edits:
        assert i <= p <= b
        post += w[i:p] + x
        i = b
    assert i == high
    pre = w[low:high]
    assert not any((q >= 900 for g in post for q in g[1:1 + (g[0] >> 4 & 3)]))
    m.update(phase=cert, begin=anchors[k] + low - 19000, end=anchors[k] + high - 19000, ops=[len(pre), len(post)], active_gain=5)
    return (pre, post, m)


# ---- cell 19 ----
def compile_decoder(original, out):
    edits = []
    meta = []
    for k in range(4):
        ar, w, m = assemble(k)
        meta.append(m)
        (a, _), off, raw = blocks[k]
        i = m['begin'] - a
        j = m['end'] - a
        assert ar == raw[i:j]
        p = pack_rows(raw[:i])
        off = [0] + [off[q] + len(p[q]) // (1 if q == 1 else 4) for q in range(1, 10)]
        one = pack_rows(ar)
        two = pack_rows(w)
        edits.append((off, one, two))
    with original.open('rb') as f, out.open('xb') as dst:
        h = bytearray(f.read(104))
        sizes = list(struct.unpack_from('<4I9Q', h, 16))
        assert sizes[:6] == [2, 900, 106024, 4165, 165356207, 317264]

        def diff(j):
            return sum((len(after[j]) - len(before[j]) for off, before, after in edits))
        for i, col in enumerate([1, 2, 5, 7, 8, 9], 4):
            sizes[i] += diff(col) // (1 if col == 1 else 4)
        struct.pack_into('<4I9Q', h, 16, *sizes)
        dst.write(h)

        def move(n):
            assert n >= 0
            while n:
                b = f.read(min(n, 1 << 20))
                assert b
                dst.write(b)
                n -= len(b)
        for _ in range(4165):
            b = f.read(16)
            dst.write(b)
            tag, n = struct.unpack('<QQ', b)
            assert tag == 0
            move(n)
        for j in range(1, 12):
            tag, n = struct.unpack('<QQ', f.read(16))
            assert tag == j
            dst.write(struct.pack('<QQ', tag, n + diff(j) if j <= 9 else n))
            prev = 0
            if j <= 9:
                for off, before, after in edits:
                    if not before[j] and (not after[j]):
                        continue
                    pos = off[j] * (1 if j == 1 else 4)
                    move(pos - prev)
                    assert f.read(len(before[j])) == before[j]
                    dst.write(after[j])
                    prev = pos + len(before[j])
            move(n - prev)
        assert not f.read(1)
    with out.open('rb') as f:
        sha = hashlib.file_digest(f, 'sha256').hexdigest()
    return (sha, meta, sizes)


# ---- end of Atakan Aldemir's code ----
def build(src, out):
    """Write the cached decoder to ``out`` from 14a1e38b at ``src``. Returns (sha256, audit rows, header sizes)."""
    global blocks
    src, out = Path(src), Path(out)
    assert sys.byteorder == 'little'
    with src.open('rb') as fd:
        got = hashlib.file_digest(fd, 'sha256').hexdigest()
        if got != SOURCE_SHA:
            raise ValueError(f'dqi_cache needs the one-square decoder {SOURCE_SHA[:8]}, got {got[:8]}')
        fd.seek(0)
        positions = fields(fd)
        blocks = [load_window(fd, positions, a, off) for a, off in layout]
    try:
        proofs = [certify(k, make_tree) for k in range(4)]
        assert all(x['means'] == [29.5, 30.5] for x in proofs)   # branch checks and negative controls
        for parallel in (0, 1, 3):
            assert verify(parallel) == [0] * 18                   # 54 phase identities
        if out.exists():
            out.unlink()
        decoder_hash, audit_rows, fields_after = compile_decoder(src, out)
    finally:
        blocks = None
    assert fields_after[1:3] == [900, 106024] and fields_after[4:6] == [165350091, 317248]
    assert all(row['remaining'] == 81 and row['active_gain'] == 5 for row in audit_rows)
    return decoder_hash, audit_rows, fields_after


def cmd_dqi_cache(a):
    """Atakan Aldemir's two-parity cache on the one-square decoder (src: 14a1e38b) -> out (6bf5eecb)."""
    s, rows, _ = build(a['src'], a['out'])
    return dict(out=a['out'], sha256=s, expected=CACHE_SHA, match=s == CACHE_SHA,
                windows=[dict(begin=r['begin'], end=r['end'], removed=r['removed']) for r in rows],
                predicted_saving=sum(r['active_gain'] * .5 for r in rows))
