# Licensed under the Apache License, Version 2.0.
# Original circuit builder: Syed Asad Ali. Inverse: lijiancheng123 V30 (064a11bf), carry reuse by Kydyrbek
# Kozykorpesh (kozykappa) V36 and Atakan Aldemir V6 (6e067667, rebuilt by stage_invsqrt_parity).
# Cyclic routing and paired phase corrections: Atakan Aldemir, "QCC: Phase Checks and Shorter XOR Networks" V13
# (public Kaggle notebook, Dec 26 2026, Apache-2.0). The text rewrite below is a port of his cell 28 (functions make,
# direct, compress, early and their helpers), unchanged in behaviour so the notebook can rebuild the file.
"""Atakan Aldemir's V13 inverse square root: 6e067667 -> d8e29bcb (-1/32 expected Toffoli per shot).

Three changes on the 6e067667 tape, all at 36 qubits, 33 rotations and 5.5 T gates:

* the routing of each five-wire group (seven conditional swaps in V6) is replaced by a cyclic map built from four
  conditional updates x -> x xor u (v.x) per slot, one CCX each, in the threshold basis 512, 4, 24, 34, 72, 136, 256,
  which costs 5.75 expected Toffolis to clear instead of 5.78125;
* the first and third carries of one adder are measured in a changed basis (P1 xor P3, P3) and the two sign
  corrections are synthesised directly;
* two T gates are moved together, and identical adjacent X/CX pairs that touch no other wire in between cancel.

Expected cost per shot: 1,388.28125 -> 1,388.25 Toffolis; 33,754 -> 32,297 instructions. The rewrite uses HMR and
classically conditioned Z/CZ only (measurement-based uncompute); it resets no garbage.
``cmd_invsqrt_v13`` refuses any source but 6e067667 and reports whether the output matches d8e29bcb.
"""
import hashlib
from io import BytesIO
from itertools import combinations
from pathlib import Path

SOURCE_SHA = '6e0676676da03e4dd5aa00085e496712939177bc9697b1f2d52e1d374e8bb47b'
V13_SHA = 'd8e29bcba579f09432a39267e1884ea504ae3cc0fd3b713d5a1956dbf39b4de2'


# ------------------------------------------------------------------------------------------------ GF(2) helpers

class Span:
    """Incremental GF(2) basis over Python ints; remembers which tagged vectors make up each basis element."""

    def __init__(self):
        self.M = {}
        self.L = []

    def reduce(self, v):
        k = 0
        while v and (item := self.M.get(v.bit_length())):
            v ^= item[0]
            k ^= item[1]
        return v, k

    def add(self, v, t):
        v, k = self.reduce(v)
        if v:
            self.M[v.bit_length()] = (v, k ^ (1 << len(self.L)))
            self.L.append(t)

    def sol(self, v):
        v, k = self.reduce(v)
        if v:
            return None
        out = []
        while k:
            bit = k & -k
            out.append(self.L[bit.bit_length() - 1])
            k ^= bit
        return out


def rref(vec):
    p = {}
    for n in vec:
        for k in sorted(p, reverse=True):
            if n & k:
                n ^= p[k]
        if not n:
            continue
        k = 1 << (n.bit_length() - 1)
        for h, g in p.items():
            if g & k:
                p[h] ^= n
        p[k] = n
    return tuple(p[k] for k in sorted(p))


def step(x):
    a = 0
    while x:
        b = x & -x
        x ^= b
        a ^= b * 2 - 1
    return a


def product(a, b):
    s = step(a) & step(b)
    return s ^ (s >> 1)


# The mask is a GF(2) sum of nested thresholds R1..R10 (R_i = 1 when the input is below 4^i).
INVERSE_FRAME = {24: 512, 25: 4, 26: 24, 27: 34, 28: 72, 29: 136, 30: 256}


def qxor(x, y):
    return f'CX q{x} q{y}'


def cc(a, b, t):
    return f'CCX q{a} q{b} q{t}'


def comb(A, v):
    B = Span()
    for j, u in A.items():
        B.add(u, j)
    ans = B.sol(v)
    assert ans is not None, (A, v)
    return ans


def parity(A, v, t):
    assert t not in A
    return [qxor(j, t) for j in comb(A, v)]


def change(A, B):
    """Row-reduce two independent frames to the same canonical physical positions."""
    def reduce_frame(H):
        z = dict(H)
        out = []
        for i, v in enumerate(rref(H.values())):
            reg = 22 + i
            w = comb(z, v)
            j = next(k for k in w if k >= reg)
            for t in w:
                if t != j:
                    out.append(qxor(t, j))
                    z[j] ^= z[t]
            if j != reg:
                out.extend([qxor(j, reg), qxor(reg, j), qxor(j, reg)])
                z[j], z[reg] = z.get(reg, 0), z[j]
                if not z[j]:
                    del z[j]
        return out
    assert rref(A.values()) == rref(B.values())
    return reduce_frame(A) + reduce_frame(B)[::-1]


def signal(A, v):
    B = Span()
    for j, h in A.items():
        B.add(h, f'Z q{j}')
    for (j, a), (k, b) in combinations(A.items(), 2):
        B.add(product(a, b), f'CZ q{j} q{k}')
    r = B.sol(v)
    assert r is not None, (A, v)
    return r


def form(A, a, b, j):
    assert not ({j, 34, 35} & A.keys())
    x = parity(A, a, 34) + parity(A, b, 35)
    return x + [cc(34, 35, j)] + x[::-1]


# ------------------------------------------------------------------------------------------------ tape pieces

def start(seq):
    A = {22: 1022, 23: 340, 24: 546, 29: 4}
    out = []
    for j, (a, b, both) in enumerate([(136, 336, 216), (216, 546, 192), (256, 546, 290)], 25):
        out += form(A, a, b, j)
        A[j] = both
    out += change(A, INVERSE_FRAME)
    for bit, v in [(6, 8), (3, 258 ^ 4 ^ 288 ^ product(258, 4))]:
        out += [s + f' if b{bit}' for s in signal(INVERSE_FRAME, v)]
    out += seq[32829:32955]
    return out


def trans(o, u, v, s):
    """Conjugate a controlled CNOT with invertible, ancilla-free binary maps: x -> x xor u (v.x) when s is set."""
    i = (u & -u).bit_length() - 1
    x = [qxor(o[i], o[k]) for k in range(4) if i != k and u >> k & 1]
    v ^= ((u & v).bit_count() % 2 ^ ((v >> i) & 1)) << i
    assert v and not v >> i & 1
    j = (v & -v).bit_length() - 1
    x += [qxor(o[k], o[j]) for k in range(4) if j != k and v >> k & 1]
    return x + [cc(s, o[j], o[i])] + x[::-1]


def four(seq):
    out = []
    for k, h in [(33053, 340), (33062, 682), (33066, 1022)]:
        x = parity(INVERSE_FRAME, h, 33)
        out += x + seq[k:k + (4 if k == 33066 else 2)] + x[::-1]
    return out


def three(t=(0, 2, 1), w=(874, 438, 732), side=0):
    o = []
    a = side
    b = 2 + side
    for f, h in zip(t, w):
        x = parity(INVERSE_FRAME, h, 33)
        o += x + [[cc(33, b, a), cc(33, a, b), f'CSWAP q33 q{a} q{b}'][f]] + x[::-1]
    return o


def compress(seq):
    """Cancel two identical X/CX operations only when neither operand was touched between them.
    Never cross a branch boundary or a measurement."""
    o = []
    last = {}
    for row in seq:
        op, *args = row.split()
        if op not in ('CX', 'X', 'CCX', 'CSWAP', 'SWAP', 'Z', 'CZ', 'CCZ'):
            last.clear()
        else:
            wires = [w for w in args if w.startswith('q')]
            j = last.get(wires[0])
            if op in ('CX', 'X') and j is not None and o[j] == row and all(last.get(w) == j for w in wires):
                o[j] = None
                for w in wires:
                    last.pop(w, None)
                continue
            for w in wires:
                last[w] = len(o)
        o.append(row)
    return [s for s in o if s is not None]


def squeeze(o):
    while True:
        p = compress(o)
        if p == o:
            return o
        o = p


def masks(words):
    return [sum(1 << (k + 1) for k in range(9) if (words[k] ^ words[k + 1]) >> j & 1) for j in range(7)]


SW = [(9, 15), (7, 3), (11, 14), (15, 6), (2, 1), (10, 4), (14, 12)]
POWERS = [52, 81, 15, 51, 0, 101, 89, 106, 51, 0]
INITIAL = {22: 512, 23: 256, 24: 64, 25: 4, 26: 128, 27: 32, 28: 16, 29: 8, 32: 2}


def route_inverse(forward):
    reg = INITIAL if forward else INVERSE_FRAME
    control = masks([37] + POWERS[1:] if forward else POWERS)
    o = []
    for i in (reversed(range(7)) if forward else range(7)):
        if (forward and i == 0) or (not forward and i == 1):
            y = [qxor(1, 13), qxor(3, 13), ('X q13' if forward else qxor(25, 13))]
            o += y + ['Z_POW q13 0.25'] + y[::-1]
        z = parity(reg, control[i], 33)
        o += z
        for side in ([1] if forward else [1, 0]):
            o += trans([j + side for j in [12, 14, 16, 18]], *SW[i], 33)
        o += z[::-1]
    return o


def sign1(i, t):
    a = 2 * i
    b = a + 1
    return [f'X q{a}', f'X q{b}', f'CCZ q{t} q{a} q{b}', f'X q{b}', f'X q{a}']


def cond(m, ops):
    return [f'PUSH_CONDITION if b{m}'] + ops + ['POP_CONDITION']


def tail(seq):
    a = dict(INVERSE_FRAME)
    o = form(a, 34, 76, 31)
    a[31] = product(34, 76)
    b = {24: 512, 25: 34, 26: 4, 27: 8, 28: 16, 29: 64, 30: 128, 31: 256}
    o += change(a, b)
    for j in range(3):
        o += [f'HMR q{25 + j} b{994 + j}'] + cond(994 + j, sign1(2 + j, 26 + j))
    o += ['HMR q28 b997']
    # The R5 sign needs R6. Compute it once, also paying the outstanding R6 sign.
    mid = ['X q12', 'X q13', cc(29, 12, 32), cc(32, 13, 33), 'Z q33 if b994']
    mid += sign1(5, 33) + ['HMR q33 b1001', 'CZ q32 q13 if b1001',
                           'HMR q32 b1002', 'CZ q29 q12 if b1002', 'X q13', 'X q12']
    o += cond(997, mid) + ['BIT_INVERT b997'] + cond(997, cond(994, sign1(6, 29))) + ['BIT_INVERT b997']
    for j in range(3):
        o += [f'HMR q{29 + j} b{998 + j}'] + cond(998 + j, sign1(7 + j, [30, 31, 24][j]))
    return o + seq[33850:]


def direct(seq):
    """Change the measurement basis of carries A and C and synthesise the two signs directly. Locations refer to the
    23-line-header V6 tape (6e067667). B and D are the immediate successors of A and C."""
    assert seq[22053] == 'PUSH_CONDITION if b1033'
    assert seq[22191] == 'POP_CONDITION'
    assert seq[22055] == 'HMR q27 b668' and seq[22080] == 'HMR q27 b669'
    assert seq[22147] == 'HMR q35 b673' and seq[22169] == 'HMR q28 b675'
    # Leave A on q27 while forming C in q33 and D in q35.
    b = [s.replace('q27', 'q33') for s in seq[22061:22079]]
    # Measure P1 xor P3 and P3. The correction is m1 P1 xor (m1 xor m3) P3.
    b += ['CX q32 q27', 'CX q28 q33', 'CX q33 q27', 'HMR q27 b668', 'HMR q33 b669',
          'BIT_INVERT b669 if b668', 'PUSH_CONDITION if b668', 'CX q6 q29', 'CX q32 q6',
          'CZ q6 q29', 'CX q32 q6', 'CX q6 q29', 'POP_CONDITION', 'PUSH_CONDITION if b669',
          'CX q8 q31', 'CX q28 q8', 'CZ q8 q31', 'CX q28 q8', 'CX q8 q31', 'POP_CONDITION']
    b += seq[22086:22148]

    def sign(x, y, c, u, v, m):
        # p = u xor v. The correction is u*p xor c*!p xor (x+c)(x+y)*!p.
        return [f'PUSH_CONDITION if b{m}', f'CX q{u} q{v}', f'CZ q{u} q{v}', f'X q{v}',
                f'CZ q{c} q{v}', f'CX q{x} q{y}', f'CX q{c} q{x}', f'CCZ q{x} q{y} q{v}',
                f'CX q{c} q{x}', f'CX q{x} q{y}', f'X q{v}', f'CX q{u} q{v}', 'POP_CONDITION']
    b += sign(8, 31, 28, 9, 0, 673) + ['HMR q28 b675'] + sign(6, 29, 32, 7, 30, 675)
    return seq[:22054] + b + seq[22191:]


def make(seq, upgrade=True):
    """The V13 tape from the 6e067667 tape (kmx lines, as kickmix writes them)."""
    s = direct(seq) if upgrade else seq
    i = len(s) - (len(seq) - 32762)
    assert s[i:] == seq[32762:]
    assert s[232] == 'Z_POW q1 0.25' and s[414:418] == [qxor(j, 31) for j in range(13, 20, 2)]
    return squeeze(s[:229] + s[236:414] + route_inverse(True) + s[501:i] + start(seq) + route_inverse(False)
                   + four(seq) + three() + three(side=1) + seq[33126:33236] + tail(seq))


# ------------------------------------------------------------------------------------------------ command

def _sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def build(src, out):
    """Write the V13 rewrite of ``src`` (6e067667) to ``out``; return (sha256, qubits, instructions)."""
    import kickmix as km
    buf = BytesIO()
    km.Circuit.from_file(str(src), format='kmb').to_file(buf, format='kmx')
    seq = buf.getvalue().decode().splitlines()
    revised = make(seq)
    assert not any(line.split()[0] == 'R' for line in revised)   # no reset of garbage
    c = km.Circuit.from_file(BytesIO(('\n'.join(revised) + '\n').encode()), format='kmx')
    c.to_file(str(out), format='kmb')
    return _sha(out), c.num_qubits, len(c)


def cmd_invsqrt_v13(a):
    src, out = Path(a['src']), Path(a['out'])
    sha_in = _sha(src)
    if sha_in != SOURCE_SHA:
        raise ValueError(f'invsqrt_v13 needs the carry-reuse inverse {SOURCE_SHA[:8]}, got {sha_in[:8]}')
    s, nq, n = build(src, out)
    res = dict(out=str(out), sha256=s, expected=V13_SHA, match=(s == V13_SHA), num_qubits=nq, instructions=n,
               bytes=out.stat().st_size)
    if a.get('charge', True):
        from stage_invsqrt_parity import charge
        before, after = charge(src), charge(out)
        res.update(charge_before=before, charge_after=after, toffoli_saved=before[0] - after[0])
    return res
