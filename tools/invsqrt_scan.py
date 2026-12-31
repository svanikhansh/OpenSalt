"""Scan an invsqrt circuit for Toffoli-like gates that could be cheaper (analysis only; edits nothing).

Two checks at every executed CCX / CCZ, on a sample of legal x with one HMR outcome stream:

  span       The gate's product (a AND b, for CCZ any pair of its three wires) equals, on every shot where the gate
             runs, the XOR of a set of current wires (plus possibly 1). A CCX is then a CNOT network and a CCZ a set
             of CZs: free gates. The peephole in stage_invsqrt already covers the one-wire case; this finds sets of
             two or more wires.
  recompute  A CCX into a clean target computes a value some wire held earlier and lost (erased by HMR, a CCX
             uncompute or any other overwrite). Keeping the old copy alive would save this Toffoli, so for each
             one we report three kinds of host wire for the kept value, each of which makes the edit free:
               free     zero and untouched across the gap;
               movable  holding dead data that an unconditional HMR erases with nothing touching the wire in
                        between (move that HMR to the start of the gap; its phase correction stays put);
               linear   untouched across the gap, and its value is the XOR of other wires both at the start and
                        at the end (clear it with CNOTs, rebuild it with CNOTs).
             With none of the three, the recompute needs a real rewrite (another value evicted, or an algebraic
             change such as Atakan Aldemir's nested-majority sign expansion).

Sample hits are candidates only: every edit must pass the exact model on all 3,133,452 x (stage_invsqrt.evaluate)
before it counts. Run twice with different --seed to drop matches that depend on one HMR outcome stream.

Usage:
  python tools/invsqrt_scan.py CIRCUIT [--stride 97] [--seed 0] [--top 40] [--json out.json]
"""
from __future__ import annotations

import argparse
import bisect
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src' / 'opensalt'))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import stage_invsqrt as S  # noqa: E402
from invsqrt_audit import simulate  # noqa: E402


def as_int(plane):
    return int.from_bytes(plane.tobytes(), 'little')


def in_span(target, vecs):
    """Return the set of indices of vecs whose XOR equals target, or None (GF(2) elimination on Python ints)."""
    basis = {}   # pivot bit -> (vector, index mask)
    for i, v in enumerate(vecs):
        m = 1 << i
        while v:
            p = v.bit_length() - 1
            if p not in basis:
                basis[p] = (v, m)
                break
            bv, bm = basis[p]
            v ^= bv
            m ^= bm
    t, m = target, 0
    while t:
        p = t.bit_length() - 1
        if p not in basis:
            return None
        bv, bm = basis[p]
        t ^= bv
        m ^= bm
    return [i for i in range(len(vecs)) if m >> i & 1]


def static_maps(ops):
    """Condition depth before each op, and for each classical bit the sorted op indices that read or write it."""
    depth, d, bit_uses = [], 0, {}
    for k, o in enumerate(ops):
        depth.append(d)
        if o.name == 'PUSH_CONDITION':
            d += 1
        elif o.name == 'POP_CONDITION':
            d -= 1
        for b in list(o.bs) + ([o.cond] if o.cond is not None else []):
            bit_uses.setdefault(b, []).append(k)
    return depth, bit_uses


def movable_hmr(ops, touches, depth, bit_uses, e, k, xq):
    """Wires that hold dead data across [e, k): untouched from e until an unconditional HMR at h, and (if h < k)
    untouched again until k, whose bit is not used between e and h. Moving that HMR to just before e frees the wire for the whole gap, and its phase
    correction can stay where it is (the wire's value does not change in between)."""
    out = []
    for w, tk in enumerate(touches):
        i = bisect.bisect_left(tk, e)
        if i >= len(tk):
            continue
        h = tk[i]
        o = ops[h]
        if o.name != 'HMR' or o.cond is not None or depth[h] != 0 or depth[e] != 0:
            continue
        if h < k and i + 1 < len(tk) and tk[i + 1] < k:
            continue   # measured inside the gap but reused before the recompute
        b = o.bs[0]
        us = bit_uses.get(b, [])
        j = bisect.bisect_left(us, e)
        if us[j] != h:
            continue   # the bit is read or written between e and h
        out.append(dict(wire=w, hmr=h, bit=b, x_wire=w in xq))
    return out


def scan(prog, xs, seed=0):
    nq = prog.num_qubits()
    xq = set(prog.x_qubits())
    ops = prog.ops
    touches = [[] for _ in range(nq)]
    for k, o in enumerate(ops):
        for w in o.qs:
            touches[w].append(k)
    depth, bit_uses = static_maps(ops)
    span_hits, recompute = [], []
    hist = {}                      # value hash -> list of [wire, start op, end op or None]
    cur = [None] * nq              # current value hash per wire
    zero_at = {}                   # op index -> bitmask of qubits zero on every valid shot (before the op)
    state = {'prev': None, 'valid': None, 'n': None, 'z': 0}

    def h(plane):
        return hashlib.blake2b(plane.tobytes(), digest_size=16).digest()

    def note(w, k, q):
        """Wire w may have changed before op k: close its old value interval and open the new one."""
        v = q[w] & state['valid']
        if v.any():
            state['z'] &= ~(1 << w)
        else:
            state['z'] |= 1 << w
        hv = h(v)
        if hv == cur[w]:
            return
        if cur[w] is not None:
            for rec in reversed(hist.get(cur[w], [])):
                if rec[0] == w and rec[2] is None:
                    rec[2] = k
                    break
        cur[w] = hv
        if v.any():
            hist.setdefault(hv, []).append([w, k, None])

    def before(k, o, q, act, bits):
        if state['valid'] is None:
            state['valid'] = act.copy()
            for w in range(nq):
                note(w, 0, q)
        if state['prev'] is not None:
            for w in ops[state['prev']].qs:
                note(w, k, q)
        state['prev'] = k
        zero_at[k] = state['z']
        if o.name not in ('CCX', 'CCZ') or not act.any():
            return
        nact = S.popcount(act)
        a_int = as_int(act)
        a, b, t = o.qs
        pairs = [(a, b, t)] if o.name == 'CCX' else [(a, b, t), (a, t, b), (b, t, a)]
        for x, y, third in pairs:
            prod = q[x] & q[y] & act
            wires = [w for w in range(nq) if not (o.name == 'CCX' and w == t)]
            vecs = [as_int(q[w] & act) for w in wires] + [a_int]
            sel = in_span(as_int(prod), vecs)
            if sel is not None:
                ws = [wires[i] for i in sel if i < len(wires)]
                if len(ws) >= 2:
                    span_hits.append(dict(op=k, gate=o.name, cond=o.cond, pair=[x, y], other=third, wires=ws,
                                          const=len(wires) in sel, exec_per_shot=nact))
        if o.name == 'CCX':
            if (q[t] & act).any():
                return   # not a compute into a clean target
            prod = q[a] & q[b]
            full = bool((act == state['valid']).all())
            for inv in (False, True):
                v = (prod ^ state['valid']) if inv else prod
                if not full:
                    continue
                for w, s, e in hist.get(h(v & state['valid']), []):
                    if e is None or e > k:
                        continue   # still alive now: the one-wire peephole case
                    recompute.append(dict(op=k, wire_then=w, born=s, lost=e, lost_by=ops[e - 1].name if e else None,
                                          gap=k - e, inverted=inv, exec_per_shot=nact, cond=o.cond))

    _, valid, n = simulate(prog, xs, seed, before)
    state['n'] = n
    # free qubits over each gap: zero when the value was lost and untouched until the recompute
    for r in recompute:
        e, k = r['lost'], r['op']
        free = []
        for w in range(nq):
            z = zero_at.get(e, zero_at[max(i for i in zero_at if i <= e)])
            if w in xq or not (z >> w & 1):
                continue   # an input, or holding data when the value is lost
            tk = touches[w]
            i = bisect.bisect_left(tk, e)
            if i < len(tk) and tk[i] < k:
                continue   # used inside the gap
            free.append(w)
        r['free'] = free
        r['movable'] = movable_hmr(ops, touches, depth, bit_uses, e, k, xq)
    for r in span_hits:
        r['exec_per_shot'] = r['exec_per_shot'] / n
    for r in recompute:
        r['exec_per_shot'] = r['exec_per_shot'] / n
    return span_hits, recompute, n, zero_at


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('circuit')
    ap.add_argument('--stride', type=int, default=97)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--top', type=int, default=40)
    ap.add_argument('--json')
    args = ap.parse_args()
    prog = S.Prog.load(args.circuit)
    xs = np.arange(1, S.MAX_X + 1, args.stride, dtype=np.int64)
    xs = np.unique(np.concatenate([np.arange(1, 4097, dtype=np.int64), xs]))   # every small x, where rare paths run
    span_hits, rec, n, _ = scan(prog, xs, args.seed)
    print(f'{n} shots, {len(prog.ops)} ops: {len(span_hits)} span hits, {len(rec)} recompute candidates')
    for r in sorted(span_hits, key=lambda r: -r['exec_per_shot'])[:args.top]:
        print('SPAN', json.dumps(r))
    best = {}
    for r in rec:   # keep the shortest gap per recomputing op
        if r['op'] not in best or r['gap'] < best[r['op']]['gap']:
            best[r['op']] = r
    linear_hosts(prog, xs, list(best.values()), args.seed)
    hosted = [r for r in best.values() if r['free'] or r['movable'] or r['linear']]
    print(f"{len(best)} recomputing ops ({sum(r['exec_per_shot'] for r in best.values()):.1f} Toffolis/shot); "
          f"with a free / movable / linear host: {len(hosted)}")
    for r in sorted(best.values(), key=lambda r: (not (r['free'] or r['movable'] or r['linear']), r['gap']))[:args.top]:
        print('RECOMPUTE', json.dumps(r))
    if args.json:
        Path(args.json).write_text(json.dumps(dict(n=n, span=span_hits, recompute=list(best.values())), indent=1))


def linear_hosts(prog, xs, cands, seed=0):
    """For each recompute candidate, wires untouched across [lost-1, op] whose value is the XOR of other wires both
    before op lost-1 and before op (so CNOTs can clear the wire at the start and rebuild it at the end, for free).
    Such a wire can host the kept value through the gap. Adds r['linear'] = [{wire, start_set, end_set}]."""
    ops = prog.ops
    nq = prog.num_qubits()
    touches = [[] for _ in range(nq)]
    for k, o in enumerate(ops):
        for w in o.qs:
            touches[w].append(k)
    want = {}
    for r in cands:
        want.setdefault(r['lost'] - 1, []).append(r)
        want.setdefault(r['op'], []).append(r)
    snaps = {}

    def before(k, o, q, act, bits):
        if k in want:
            snaps[k] = [as_int(q[w] & act) for w in range(nq)]   # act is all valid shots at depth 0

    simulate(prog, xs, seed, before)
    for r in cands:
        s, k = r['lost'] - 1, r['op']
        r['linear'] = []
        if s not in snaps or k not in snaps:
            continue
        A, B = snaps[s], snaps[k]
        for w in range(nq):
            tk = touches[w]
            i = bisect.bisect_left(tk, s)
            if i < len(tk) and tk[i] <= k:
                continue   # touched in the gap (or by the recompute itself)
            if A[w] == 0:
                continue   # already zero: the plain free case
            others = [w2 for w2 in range(nq) if w2 != w]
            sa = in_span(A[w], [A[w2] for w2 in others])
            sb = in_span(B[w], [B[w2] for w2 in others]) if sa is not None else None
            if sa is not None and sb is not None:
                r['linear'].append(dict(wire=w, start_set=[others[i] for i in sa], end_set=[others[i] for i in sb]))
    return cands


if __name__ == '__main__':
    main()
