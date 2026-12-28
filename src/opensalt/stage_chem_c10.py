# Licensed under the Apache License, Version 2.0.
# Original circuit builder: Syed Asad Ali (chemistry loader compiler). Loaders: Vladislav Lavrentev V22 (with Moran
# Zavdi's V20 rewrites). C10 rebuild of the loaders: Borrun, "VQCC C10 | 33.97035 | 20 Fewer Toffoli Gates" (public
# Kaggle notebook, Dec 26-27 2026, Apache-2.0): its generator cells (16-17, 24-25, 31-35), angle-word table and saved
# construction records (cells 18-19) carried unchanged. Choice of loaders 5, 10, 14: Kaliden Aiarys and Atakan Aldemir.
# Loader 13: youich wada, "VQCC 33.98422 | V33 Quotient 3-Group DFTHC" (public Kaggle notebook, Dec 27 2026,
# Apache-2.0): his three-overlapping-group plan for table 13 (in PLAN_JSON under youich/13, unchanged), compiled by Borrun's code.
# Loader 9: youich wada, "VQCC 33.98608 | V33 Dual 3-Group DFTHC" (public Kaggle notebook, Dec 28 2026, Apache-2.0):
# his plan for table 9 (under youich/9, unchanged), same compiler.
"""Borrun's C10 chemistry loaders 5, 10 and 14 (one CCX fewer per pass each than Kirill Tymchishin's).

Table 10 (and 14): rows of the main column get their products from shared XOR offsets on the controls of the final
products ((u + [j=s])(v + [j=p]) = uv + v[j=s] + u[j=p]: an address cannot select two columns), so 40 rows share
one control change: 199 -> 198 CCX. Table 5: one mixed cubic term (s + f)(t + g) with two sparse high-bit flags
replaces a cubic in the three low address bits: 239 -> 238 CCX. Every emitted loader is checked on all 1,219 addresses
in both directions (words, address, clean workspace) and on every measurement sign (``verify_lines``), and its KMB
must match C10 byte for byte. Same angle words, so the chemistry table is unchanged.
"""
import base64
import hashlib
import io
import json
import lzma
from collections import Counter
from pathlib import Path

C10_PICK = (5, 9, 10, 13, 14)
# youich wada's V33 plan for table 13: 77-row quotient, three overlapping groups (sizes 18, 18, 12): 199 -> 198 CCX.
K13_SHA = 'ff1d1871ae3f2b200e8a6c2d08100ce31899e86adb071454ce5d457bd42274f1'

# youich wada's V33 plan for table 9 (G131, same notebook): three overlapping groups (19, 20, 12): 198 -> 197 CCX.
K9_SHA = '4e5a7d8cd1648eae779125d7a28fbf351f5aec8e0fe26482109d4467a1b4244b'

N, WIDTH, BATCHES = 1219, 7, 15
MASK = (1 << N) - 1
C10 = "069b605b964efc7bf711312bd70c5df727b9418913c0d226bab02cce1df670e9"
E1073 = "2690bd502d7d97de9c66267aa1e75659bcf08a39ed426c4c5d69763c0cc8794d"
V22 = "85b1cc00c4fbdf6d940e17301e1134a7d1c2fd70ae6633552d822cbaa8565d7e"
WORD_SHA = "bc0a9fc40cfa83f9869a94c826c8e4093e705d1ae534f73d9aea3eb95b94bb71"
EDITED = (2, 3, 4, 5, 6, 8, 9, 10, 12, 14)

def sha(data):
    return hashlib.sha256(data).hexdigest()

def stream_sha(file):
    h = hashlib.sha256()
    for chunk in iter(lambda: file.read(1 << 20), b""):
        h.update(chunk)
    return h.hexdigest()

def bits(mask):
    """Yield set-bit positions from least to most significant."""
    while mask:
        one = mask & -mask
        yield one.bit_length() - 1
        mask ^= one

def combine(coeffs, vectors):
    out = 0
    for i in bits(coeffs):
        out ^= vectors[i]
    return out

def eliminate(columns):
    """Binary elimination. Record which original columns yield each pivot."""
    pivots, dependencies = {}, []
    for i, value in enumerate(columns):
        coeff = 1 << i
        while value:
            j = value.bit_length() - 1
            if j not in pivots:
                pivots[j] = (value, coeff)
                break
            row, annot = pivots[j]
            value ^= row
            coeff ^= annot
        else:
            dependencies.append(coeff)
    return pivots, dependencies

def span(columns):
    return eliminate(columns)[0]

def solve(pivots, value):
    out = 0
    while value:
        j = value.bit_length() - 1
        if j not in pivots:
            raise ValueError("The target is outside the specified binary span.")
        row, coeff = pivots[j]
        value ^= row
        out ^= coeff
    return out

def column(values):
    return sum(int(v) << i for i, v in enumerate(values))

SELECTION = [column((i >> bit) & 1 for i in range(N)) for bit in range(11)]

def table_columns(raw):
    """Bit a of each integer holds the value at address a."""
    assert len(raw) == N * 75 and max(raw) < 128 and sha(raw) == WORD_SHA
    words = []
    for k in range(BATCHES):
        words.append([column((v >> bit) & 1 for v in raw[5*k+w::75])
                      for w in range(5) for bit in range(7)])
    return words

def endpoints(words, k):
    a = words[k-1] if k else [0] * 35
    b = words[k]
    return a, b

def inputs(words, k):
    a, b = endpoints(words, k)
    inv = [a[t] ^ a[t+1] for t in range(5, 35, 7)]
    assert inv == [b[t] ^ b[t+1] for t in range(5, 35, 7)]
    return SELECTION + [MASK] + inv

def unpack_data(expected_sha, text):
    packed = base64.b64decode(text, validate=True)
    if sha(packed) != expected_sha:
        raise ValueError("The embedded data failed the checksum.")
    return lzma.decompress(packed)

# The angle words are not embedded: they are the chemistry table's own ``angle_words`` (1,219 x 75 seven-bit words),
# read from its submission.npz and checked against WORD_SHA (Borrun's RAW_WORDS).
def words_from_npz(npz):
    import numpy as np
    with np.load(npz, allow_pickle=False) as z:
        raw = z['angle_words'].astype('uint8').tobytes()
    if sha(raw) != WORD_SHA:
        raise ValueError('the angle words differ from C10 (the loaders would not fit this table)')
    return raw

# Data only. Borrun's C10 construction records for the loaders still taken from C10 (light tables 10 and 14, the
# cubic table 5), his counts and member hashes, and youich wada's plans for tables 9 and 13 (under "youich"). The
# records for tables 2, 3, 4, 6, 8, 9 and 12 are left out: C22 (stage_chem_c22) and youich wada supersede them.
PLAN_JSON = unpack_data("ef9d2df6bae91089f18ebc204085f60f998f57df59abed817d2d317943d3d39e",
    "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")

def address_mask(j, rows):
    return sum(1 << (16*i+j) for i in bits(rows))

def choose_sparse(basis, target):
    """Solve [j=s] * b = target. Only the selected column needs to match."""
    j, = {i % 16 for i in bits(target)}
    mask = column(i % 16 == j for i in range(N))
    v = solve(span([x & mask for x in basis]), target)
    b = combine(v, basis)
    assert mask & b == target
    return mask, b, 0

def group_plan(cert, table_inputs):
    basis = list(table_inputs)
    products = []
    for coeffs in cert["core"]:
        a, b, offset = (combine(m, basis) for m in coeffs)
        basis.append((a & b) ^ offset)
        products.append((a, b, offset))
    assert len(basis) == 91
    side = [address_mask(j, rows) for j, rows in cert["aux"]]
    controls = [combine(v, basis + side) for v in cert["controls"]]
    products.extend(choose_sparse(basis, v) for v in side)
    for rows, toggles in cert["groups"]:
        matched = address_mask(cert["s"], rows)
        products.append(choose_sparse(basis, matched))
        for i in bits(toggles):
            controls[i] ^= matched
    return products, list(zip(controls[::2], controls[1::2]))

def cubic_context(words, plan):
    """Expand 153 high-bit rows. Use only the three valid addresses in the last row."""
    prev, curr = endpoints(words, 5)
    def dup(x):
        return x | (x << N)
    def expand(v):
        return dup(column((v >> (i // 8)) & 1 for i in range(N)))
    initial = [dup(x) for x in SELECTION]
    initial += [a | (b << N) for a, b in zip(prev, curr)] + [dup(MASK)]
    logical = initial[:]
    for u, v in plan["product"]:
        logical.append(combine(u, logical) & combine(v, logical))
    assert len(logical) == 47 + 142 + 1 + 95
    pairs = plan["first"] + [p for _, extra, _ in plan["route"] for p in extra]
    assert len(pairs) == 142
    mixed = logical[47+142] ^ expand(plan["translate"])
    physical = initial + [mixed] + [expand(a & b) for a, b in pairs] + logical[47+143:]
    pivots = span(physical)
    assert len(pivots) == len(physical)
    outputs = [solve(pivots, dup(a ^ b)) for a, b in zip(prev, curr)]
    assert all(outputs[j] == outputs[j+1] for j in range(5, 35, 7))
    return logical, outputs

def low_controls(coeff):
    assert not (coeff >> 46) & 1
    wires = coeff & ((1 << 46) - 1)
    for j in range(16, 46, 7):
        if (wires >> (j+1)) & 1:
            wires ^= 1 << j
    assert not any((wires >> j) & 1 for j in range(11, 46) if (j-11) % 7 != 6)
    return wires | (((coeff >> 47) & 1) << 46)

def high_rows(packed):
    return column((packed >> (8*i)) & 1 for i in range(153))

def header():
    lines = []
    for r in range(6):
        wires = range(11) if not r else range(11+7*(r-1), 11+7*r)
        lines.extend(f"APPEND_TO_REGISTER q{i} r{r}" for i in wires)
        label = "selection" if not r else f"word_{r-1}"
        lines.append(f'REGISTER r{r} "{label}"')
    return lines

class Loader:
    """Apply reversible linear transforms and restore both controls immediately after the product."""
    def __init__(self):
        self.lines = header()

    def cx(self, a, b):
        assert a != b
        self.lines.append(f"CX q{a} q{b}")

    def xor(self, term, target):
        constant, mask = term
        if constant:
            self.lines.append(f"X q{target}")
        for bit in bits(mask):
            self.cx(bit, target)

    def product(self, u, v, target):
        assert u and v and u != v and 0 <= target < 128
        assert (u | v) < 2**128 and not ((u | v) >> target) & 1
        start = len(self.lines)
        i = next(bits(u))
        self.xor((0, u ^ (1 << i)), i)
        flip = (v >> i) & 1
        if flip:
            v ^= u
        j = next(bits(v))
        self.xor((0, v ^ (1 << j)), j)
        prep = self.lines[start:]
        self.lines.append(f"CCX q{i} q{j} q{target}")
        if flip:
            self.cx(i, target)  # u(v XOR u) = uv XOR u
        self.lines.extend(reversed(prep))

    def fanout(self, sinks, generate):
        assert sinks
        for t in sinks[1:]:
            self.cx(sinks[0], t)
        generate(sinks[0])
        for t in sinks[1:]:
            self.cx(sinks[0], t)

    def parity_frame(self):
        for q in range(16, 46, 7):
            self.cx(q, q+1)

    def phase(self, i, j, m):
        op = f"Z q{i}" if i == j else f"CZ q{i} q{j}"
        self.lines.append(f"{op} if b{m}")

    def measure(self, line, m):
        self.lines.append(f"HMR q{line} b{m}")

    def text(self):
        return "\n".join(self.lines) + "\n"

def affine_product(circuit, a, b, offset, wire):
    ca, u = a
    cb, v = b
    ct, t = offset
    circuit.product(u, v, wire)
    extra = (ct ^ (ca & cb), t ^ (v if ca else 0) ^ (u if cb else 0))
    circuit.xor(extra, wire)
    return u, v, extra

def erase_product(circuit, u, v, extra, wire, tag):
    """Expand (XOR u)(XOR v) XOR extra into conditional Z or CZ gates."""
    assert extra[0] == 0
    pairs = {(i, i) for i in bits(extra[1])}
    for i in bits(u):
        for j in bits(v):
            pairs ^= {(min(i, j), max(i, j))}
    circuit.measure(wire, tag)
    for i, j in sorted(pairs):
        circuit.phase(i, j, tag)

def compile_grouped(words, k, plan):
    c = Loader()
    c.parity_frame()
    basis = inputs(words, k)
    products, terms = group_plan(plan, basis)
    wires = list(range(11)) + [None] + list(range(17, 46, 7)) + list(range(46, 128))
    def decode(mask):
        return (mask >> 11) & 1, sum(1 << wires[i] for i in bits(mask & ~(1 << 11)))
    cleanup = []
    for i, (a, b, off) in enumerate(products):
        pivots = span(basis)
        if ((a & b) ^ off) & 1:
            off ^= MASK
        args = [decode(solve(pivots, x)) for x in (a, b, off)]
        cleanup.append(affine_product(c, *args, 46+i))
        basis.append((a & b) ^ off)

    before, after = endpoints(words, k)
    pivots = span(basis)
    extended = span(basis + [a & b for a, b in terms])
    coeffs = [solve(extended, l ^ r) for l, r in zip(before, after)]
    assert all(coeffs[i] == coeffs[i+1] for i in range(5, 35, 7))
    for j, mask in enumerate(coeffs):
        if j % 7 != 6:
            c.xor(decode(mask & ((1 << len(basis)) - 1)), 11+j)
    for i, (a, b) in enumerate(terms):
        sinks = [11+j for j, m in enumerate(coeffs) if j % 7 != 6 and (m >> (len(basis)+i)) & 1]
        if sinks:
            x, y = [decode(solve(pivots, t)) for t in (a, b)]
            c.fanout(sinks, lambda t: affine_product(c, x, y, (0, 0), t))
    for i in reversed(range(len(cleanup))):
        erase_product(c, *cleanup[i], 46+i, i)
    c.parity_frame()
    return c

class HighRows:
    """Track workspace. Preserve dependent signals and check phase cleanup before dropping a column."""
    def __init__(self, loader, outputs):
        self.c = loader
        self.outputs = outputs
        self.live = {j+3: column((i >> j) & 1 for i in range(153)) for j in range(8)}
        self.n_product = self.tag = 0
        self.mixed = False

    def code(self, value):
        regs = list(self.live)
        mask = solve(span(self.live.values()), value)
        return sum(1 << regs[i] for i in bits(mask))

    def send(self, index, reg):
        for j, c in enumerate(self.outputs):
            if j % 7 != 6 and (c >> index) & 1:
                self.c.cx(reg, 11+j)

    def add(self, a, b):
        t = next(q for q in range(46 + int(self.mixed), 128) if q not in self.live)
        self.c.product(self.code(a), self.code(b), t)
        self.live[t] = a & b
        self.send(48 + self.n_product, t)
        self.n_product += 1

    def cancel(self, value, regs):
        pairs = [(x, y) for i, x in enumerate(regs) for y in regs[:i+1]]
        pivots = span([self.live[x] & self.live[y] for x, y in pairs])
        match = solve(pivots, value)
        for j in bits(match):
            self.c.phase(*pairs[j], self.tag)

    def release(self, q):
        value = self.live.pop(q)
        self.c.measure(q, self.tag)
        remaining = list(self.live)
        compact = remaining[:22] + remaining[-3:] if len(remaining) >= 25 else remaining
        try:
            self.cancel(value, compact)
        except ValueError:
            self.cancel(value, remaining)
        self.tag += 1

    def keep(self, needs):
        while len(self.live) > len(needs):
            regs = list(self.live)
            masks = [self.code(t) for t in needs]
            _, deps = eliminate([column((m >> q) & 1 for m in masks) for q in regs])
            relation = deps[0]
            last = relation.bit_length() - 1
            src = regs[last]
            assert src >= 46
            for i in bits(relation ^ (1 << last)):
                dst = regs[i]
                self.c.cx(src, dst)
                self.live[dst] ^= self.live[src]
            self.release(src)
        available = span(self.live.values())
        for t in needs:
            solve(available, t)

    def reserve_mixed(self):
        if 46 in self.live:
            t = next(i for i in range(47, 128) if i not in self.live)
            self.c.lines.append(f"SWAP q46 q{t}")
            self.live[t] = self.live.pop(46)
        self.mixed = True

def compile_cubic(words, plan):
    c = Loader()
    c.parity_frame()
    logical, out = cubic_context(words, plan)
    store = HighRows(c, out)
    shift = plan["translate"]
    local = (1 << 47) - 1
    def decode(value):
        uses_mixed = (value >> (47+142)) & 1
        direct = low_controls((value & local) | (uses_mixed << 47))
        packed = combine((value >> 47) & ((1 << 142) - 1), logical[47:])
        row = high_rows(packed) ^ (shift if uses_mixed else 0)
        return direct ^ store.code(row)

    def controls():
        return [decode(v) for v in plan["product"][142]]

    def terminal(j):
        t = 143+j
        dest = [i+11 for i, y in enumerate(out) if i % 7 != 6 and y >> (47+t) & 1]
        x, y = [decode(v) for v in plan["product"][t]]
        c.fanout(dest, lambda q: c.product(x, y, q))

    for i, mask in enumerate(out):
        if i % 7 != 6:
            c.xor(((mask >> 46) & 1, low_controls(mask & ((1 << 46) - 1))), 11+i)
    for a, b in plan["first"]:
        store.add(a, b)
    for j in plan["sequence"]:
        terminal(j)

    for needs, new, j in plan["route"]:
        if new:
            store.keep(needs)
            if j == -1:
                store.reserve_mixed()
            for a, b in new:
                store.add(a, b)
        if j == -1:
            assert 46 not in store.live
            c.product(*controls(), 46)
            c.xor((0, store.code(shift)), 46)
            store.send(47, 46)
        else:
            terminal(j)

    u, v = controls()
    c.measure(46, store.tag)
    store.cancel(shift, list(store.live)[:25])
    for i in bits(u):
        for j in bits(v):
            c.phase(i, j, store.tag)
    store.tag += 1
    cleanup = plan["cleanup"]
    for width in reversed(range(8, len(cleanup)+1)):
        store.keep(cleanup[:width])
    assert store.n_product == 142 and store.tag == 143
    c.parity_frame()
    return c

def verify_lines(words, k, text, omit_first=False):
    """Check this gate set. The first 1,219 bits run forward and the next 1,219 in reverse."""
    before, after = endpoints(words, k)
    def state(a, b):
        sel = [x | (x << N) for x in SELECTION]
        return sel + [x | (y << N) for x, y in zip(a, b)] + [0] * 82

    q = state(before, after)
    full = (1 << (2*N)) - 1
    coeffs, labels, counts = [], {}, Counter()
    lines = text.splitlines()
    registers = header()
    assert lines[:len(registers)] == registers
    skipped = False
    for line in lines[len(registers):]:
        op, *args = line.split()
        counts[op] += 1
        def wire(i):
            x = int(args[i][1:])
            assert args[i][0] == "q" and 0 <= x < 128
            return x
        a = wire(0)
        if op in ("Z", "CZ"):
            assert args[-2] == "if" and len(args) == (3 if op == "Z" else 4)
            v = q[a] if op == "Z" else q[a] & q[wire(1)]
            if omit_first and not skipped and v:
                skipped = True
                continue
            coeffs[labels[args[-1]]] ^= v
            continue
        assert "if" not in args
        if op == "X":
            q[a] ^= full
        elif op == "CX":
            q[wire(1)] ^= q[a]
        elif op == "CCX":
            q[wire(2)] ^= q[a] & q[wire(1)]
        elif op == "SWAP":
            b = wire(1)
            q[a], q[b] = q[b], q[a]
        elif op == "HMR":
            labels[args[1]] = len(coeffs)
            coeffs.append(q[a])
            q[a] = 0
        else:
            raise ValueError(op)
    assert q == state(after, before), f"Table {k} has a word, address or workspace mismatch."
    phase = 0
    for coeff in coeffs:
        phase |= coeff
    if omit_first:
        assert skipped and phase
    else:
        assert not phase, f"Table {k} has a nonzero phase coefficient."
    return counts["CCX"], counts["HMR"], phase.bit_count()

def _compile(k, words, cert):
    if k == 13:
        return compile_grouped(words, 13, cert['youich']['13'])
    if k == 9:
        return compile_grouped(words, 9, cert['youich']['9'])
    if k == 5:
        return compile_cubic(words, cert["heavy"])
    return compile_grouped(words, k, cert["light"][str(k)])


def build(out_dir, words_raw, picks=C10_PICK):
    """Write angle_k_{k}.kmb for each k in picks; ``words_raw`` is the table's angle words (``words_from_npz``).
    Return {k: dict(sha256, match, ccx, hmr, phase_errors)}."""
    import kickmix as km
    words = table_columns(words_raw)
    cert = json.loads(PLAN_JSON)
    original, target = cert["info"]["quantities"]
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    res = {}
    for k in picks:
        text = _compile(k, words, cert).text()
        ccx, hmr, bad = verify_lines(words, k, text)
        assert bad == 0 and ccx == {13: 198, 9: 197}.get(k, target[k]) and (k in (9, 13) or target[k] == original[k] - 1)
        buf = io.BytesIO()
        km.Circuit(text).to_file(buf, format="kmb")
        data = buf.getvalue()
        p = out_dir / f"angle_k_{k}.kmb"
        p.write_bytes(data)
        want = {13: K13_SHA, 9: K9_SHA}.get(k) or cert["info"]["members"][f"dfthcsos/angle_k_{k}.kmb"]
        res[k] = dict(sha256=sha(data), expected=want, match=sha(data) == want, ccx=ccx, hmr=hmr, phase_errors=bad)
    return res


def cmd_chem_c10(a):
    """Rebuild C10 loaders into a copy of a chemistry folder (``src``: submission.npz + 15 loaders) at ``out``.
    Refuses a table whose angle words are not C10's."""
    import shutil
    src, out = Path(a['src']), Path(a['out'])
    raw = words_from_npz(src / 'submission.npz')
    if out.exists():
        shutil.rmtree(out)
    shutil.copytree(src, out)
    picks = tuple(a.get('picks', C10_PICK))
    res = build(out, raw, picks)
    return dict(out=str(out), loaders={str(k): v for k, v in res.items()},
                match=all(v['match'] for v in res.values()))
