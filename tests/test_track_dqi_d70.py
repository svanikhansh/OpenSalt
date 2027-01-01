"""D70 n=17 reversible key-equation window checks (classical reference only)."""
import random
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from opensalt import track_dqi_d70 as D  # noqa: E402


class RefField:
    """Independent reference arithmetic using the installed verifier field."""
    def __init__(self):
        import kickmix as km
        self.f = km.GF2Field(12)
        assert self.f.modulus == 0x1053

    def mul(self, a, b):
        return self.f.mul(a, b)

    def div(self, a, b):
        return self.f.div(a, b)


def ref_trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def ref_divmod(f, a, b):
    r, b = ref_trim(a), ref_trim(b)
    if not b:
        raise ZeroDivisionError('reference zero polynomial pivot')
    q = [0] * max(0, len(r) - len(b) + 1)
    while r and len(r) >= len(b):
        shift = len(r) - len(b)
        c = f.div(r[-1], b[-1])
        q[shift] ^= c
        for j, x in enumerate(b):
            r[shift + j] ^= f.mul(c, x)
        r = ref_trim(r)
    return ref_trim(q), r


def ref_window(syndrome):
    f = RefField()
    a = [0] * 17 + [1]
    b = ref_trim(syndrome[-17:])
    qs = []
    for _ in range(D.WINDOW_DIVISIONS):
        if not b:
            break
        q, r = ref_divmod(f, a, b)
        qs.append(tuple(q))
        a, b = b, r
    return tuple(a), tuple(b), tuple(qs)


def test_zero_pivot_and_degree_drop_cases():
    # Zero polynomial, zero leading coordinates, and exact high-degree drops.
    cases = [
        [0] * 70,
        [1] + [0] * 69,
        [0] * 53 + [7, 0, 0, 0] + [0] * 13,
        [0] * 69 + [1],
    ]
    for syndrome in cases:
        got = D.emit_window17(syndrome)
        assert (got.a, got.b, got.quotients) == ref_window(syndrome)
        original_a = tuple([0] * 17 + [1])
        original_b = tuple(ref_trim(syndrome[-17:]))
        assert D.inverse_window(got) == (original_a, original_b)
        assert got.inverse_toffolis == got.forward_toffolis
        assert got.peak_live_qubits >= 35 * 12
        if got.quotients:
            assert got.peak_live_qubits >= 35 * 12 + D.INVERSE12_HELPERS + 12


def test_random_syndromes_100k_against_verifier_field_reference():
    rng = random.Random(0xD7017)
    for _ in range(100_000):
        syndrome = [rng.randrange(1 << 12) for _ in range(70)]
        got = D.emit_window17(syndrome)
        expected = ref_window(syndrome)
        assert (got.a, got.b, got.quotients) == expected
        assert D.inverse_window(got) == (tuple([0] * 17 + [1]), tuple(ref_trim(syndrome[-17:])))


def test_gate_macro_counts_and_live_qubits_are_consistent():
    got = D.emit_window17([0] * 52 + list(range(1, 18)))
    listing = D.gate_listing(got)
    assert sum(t for _, _, t in listing) == got.forward_toffolis
    assert all(op in {'INV12', 'MUL12', 'MAC12'} for op, _, _ in listing)
    assert got.inverse_toffolis == got.forward_toffolis
    assert got.peak_live_qubits >= 420

