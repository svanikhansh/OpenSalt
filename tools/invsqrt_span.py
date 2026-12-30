"""Span audit of an invsqrt circuit (analysis only; nothing here edits a submission).

For every Toffoli-like op, on the shots where it acts (all legal x, one measurement stream per x):
  CCX a b t : is a*b an XOR of the live wires other than t (plus a constant)?  Then the CCX is CX/X gates.
  CCZ a b c : is a*b*c a quadratic form of the live wires?                      Then the CCZ is NEG/Z/CZ gates.
A candidate is solved on a sample of active shots, then checked on every active shot, then re-checked with a
second measurement seed. Hits are exact on the reachable states that were simulated; the official verifier has the
last word. On Atakan Aldemir's 9b6fc658 (Dec 30): 0 hits on all x (on x <= 4096 alone: 92 chance matches).

    python tools/invsqrt_span.py CIRCUIT [--seeds 0 1] [--sample 8192] [--quadratic-ccx]
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src' / 'opensalt'))
import stage_invsqrt as S  # noqa: E402

FULL = np.uint64(0xFFFFFFFFFFFFFFFF)


def to_int(bits):
    return int.from_bytes(np.packbits(bits, bitorder='little').tobytes(), 'little')


def solve(vecs, target):
    """GF(2): coefficients (bit mask over vecs) with XOR = target, or None."""
    piv = {}
    for i, v in enumerate(vecs):
        c = 1 << i
        while v:
            h = v.bit_length() - 1
            if h not in piv:
                piv[h] = (v, c)
                break
            pv, pc = piv[h]
            v ^= pv
            c ^= pc
    out = 0
    t = target
    while t:
        h = t.bit_length() - 1
        if h not in piv:
            return None
        pv, pc = piv[h]
        t ^= pv
        out ^= pc
    return out


class Audit:
    def __init__(self, sample, quad_ccx):
        self.sample = sample
        self.quad_ccx = quad_ccx
        self.hits = {}
        self.k = None
        self.rng = np.random.default_rng(12345)

    def facts(self, o, q, act, nq):
        if o.name not in ('CCX', 'CCZ'):
            return {}
        k = self.k
        a = np.unpackbits(act.view(np.uint8), bitorder='little').astype(bool)
        idx = np.flatnonzero(a)
        if len(idx) == 0:
            return {}
        if len(idx) > self.sample:
            idx = np.sort(self.rng.choice(idx, self.sample, replace=False))
        words, bitpos = idx // 64, (idx % 64).astype(np.uint64)
        bits = ((q[:, words] >> bitpos) & np.uint64(1)).astype(bool)    # (nq, s)
        qs = o.qs
        if o.name == 'CCX':
            prod = bits[qs[0]] & bits[qs[1]]
            wires = [w for w in range(nq) if w != qs[2]]
            terms = [('1',)] + [(w,) for w in wires]
            if self.quad_ccx:
                terms += [(u, v) for i, u in enumerate(wires) for v in wires[i + 1:]]
        else:
            prod = bits[qs[0]] & bits[qs[1]] & bits[qs[2]]
            wires = list(range(nq))
            terms = [('1',)] + [(w,) for w in wires] + [(u, v) for i, u in enumerate(wires) for v in wires[i + 1:]]
        ones = np.ones(len(idx), bool)

        def term_bits(t):
            if t == ('1',):
                return ones
            r = bits[t[0]]
            for w in t[1:]:
                r = r & bits[w]
            return r
        vecs = [to_int(term_bits(t)) for t in terms]
        sol = solve(vecs, to_int(prod))
        if sol is None:
            return {}
        used = [terms[i] for i in range(len(terms)) if sol >> i & 1]
        # exact check on every active shot
        comb = np.zeros_like(act)
        for t in used:
            if t == ('1',):
                comb ^= FULL
            else:
                p = q[t[0]].copy()
                for w in t[1:]:
                    p &= q[w]
                comb ^= p
        full = q[qs[0]] & q[qs[1]]
        if o.name == 'CCZ':
            full = full & q[qs[2]]
        if ((comb ^ full) & act).any():
            return {}
        cnt = int(np.unpackbits(act.view(np.uint8)).sum())
        self.hits[k] = dict(op=o.text(), terms=[list(map(str, t)) for t in used], active=cnt)
        return {}


def run(path, seed, sample, quad_ccx):
    prog = S.Prog.load(path)
    aud = Audit(sample, quad_ccx)
    orig = S._toffoli_facts
    # simulate() calls _toffoli_facts(o, q, act, nq) right before each Toffoli-like op; track the op index.
    ops = prog.ops
    pos = {id(o): k for k, o in enumerate(ops)}

    def hook(o, q, act, nq):
        aud.k = pos[id(o)]
        return aud.facts(o, q, act, nq)
    S._toffoli_facts = hook
    try:
        tr = S.simulate(prog, seed=seed, analyse=True)
    finally:
        S._toffoli_facts = orig
    return prog, tr, aud.hits


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('circuit')
    ap.add_argument('--seeds', type=int, nargs='+', default=[0, 1])
    ap.add_argument('--sample', type=int, default=8192)
    ap.add_argument('--quadratic-ccx', action='store_true')
    a = ap.parse_args()
    t0 = time.time()
    found = None
    for s in a.seeds:
        prog, tr, hits = run(a.circuit, s, a.sample, a.quadratic_ccx)
        print(json.dumps(dict(seed=s, toff_mean=tr.toff_mean, ok=tr.ok_restore, dirty=tr.dirty, hits=len(hits),
                              seconds=round(time.time() - t0, 1))), flush=True)
        found = hits if found is None else {k: v for k, v in found.items() if k in hits and hits[k]['terms'] == v['terms']}
    total = 0.0
    for k, h in sorted(found.items()):
        rate = h['active'] / S.MAX_X
        total += rate
        print(json.dumps(dict(k=k, rate=round(rate, 6), **h)))
    print(json.dumps(dict(summary=True, hits=len(found), expected_toffoli_saved=round(total, 6))))


if __name__ == '__main__':
    main()
