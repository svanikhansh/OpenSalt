"""Executable SSA model for the first 17-degree D70 key-equation window.

The window core follows the public D70 ``n=17`` emitter's three ``Step``
transitions (``transpose14_window.emit``, ``for j in range(3)``) on the
degree-17 monic key-equation polynomial and its syndrome polynomial.  Each
transition retains its quotient, so ``(A, B) -> (B, A mod B, A // B)`` is an
injective SSA map and can be reversed exactly.  The arithmetic gate macros
use Syed Asad Ali's D70 primitives: GF(2^12) inverse (65 Toffolis) and
GF(2^12) multiply-accumulate (42 Toffolis).  The zero-pivot routing/phase
wrapper used by the complete D70 circuit is not included in this core count.

Lineage: Syed Asad Ali, Apache-2.0, ``transpose14_window.py`` and
``monic_forney.py`` in ``vqcc-own-circuit-portfolio``.  The state convention
matches OpenSalt's ``track_dqi.syndromes``: S_i is the coefficient of x^(i-1).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

from .track_dqi import GF

FIELD = GF(12, 0x1053)  # kickmix GF2Field(12, modulus=0x1053)
WINDOW_DEGREE = 17
WINDOW_DIVISIONS = 3
INVERSE12_T = 65       # D70 compact_inverse_twelve
MUL12_T = 42           # D70 multiplication_tensor rank
INVERSE12_HELPERS = 22


@dataclass(frozen=True)
class Gate:
    """One field-level gate macro in the reversible SSA listing."""

    op: str
    args: tuple[int, ...]
    toffolis: int = 0


@dataclass(frozen=True)
class WindowResult:
    a: tuple[int, ...]
    b: tuple[int, ...]
    quotients: tuple[tuple[int, ...], ...]
    gates: tuple[Gate, ...]
    stopped: str | None
    peak_live_qubits: int

    @property
    def forward_toffolis(self) -> int:
        return sum(g.toffolis for g in self.gates)

    @property
    def inverse_toffolis(self) -> int:
        # The inverse is the exact reverse gate list; every nonlinear primitive
        # is an XOR-accumulate or a clean inverse compute/uncompute pair.
        return self.forward_toffolis


def trim(p: Iterable[int]) -> list[int]:
    out = list(p)
    while out and out[-1] == 0:
        out.pop()
    return out


def poly_divmod(gf: GF, a: Iterable[int], b: Iterable[int]):
    """Classical polynomial division, returning (quotient, remainder, pivots)."""
    r, d = trim(a), trim(b)
    if not d:
        raise ZeroDivisionError("zero polynomial pivot in D70 window")
    q = [0] * max(0, len(r) - len(d) + 1)
    pivots = []
    while r and len(r) >= len(d):
        shift = len(r) - len(d)
        pivot = d[-1]
        if pivot == 0:
            raise AssertionError("trim left a zero leading pivot")
        c = gf.div(r[-1], pivot)
        q[shift] ^= c
        pivots.append((shift, r[-1], pivot, c))
        for j, value in enumerate(d):
            r[j + shift] ^= gf.mul(c, value)
        r = trim(r)
    return trim(q), r, tuple(pivots)


def emit_window17(syndrome: Iterable[int], *, degree: int = WINDOW_DEGREE) -> WindowResult:
    """Emit the reversible polynomial core of the DQI ``n=17`` window.

    ``syndrome`` contains S_1..S_70 (lowest polynomial coefficient first).
    Its high coefficients are sliced to the degree-17 frame. The D70 window
    emitter performs three ``Step`` transitions; each quotient is preserved
    for every Euclid transition, making the map reversible without assuming a
    nonzero quotient or a fixed degree drop.
    """
    if degree < 1:
        raise ValueError("degree must be positive")
    s = [int(x) for x in syndrome]
    if any(x < 0 or x >= 1 << 12 for x in s):
        raise ValueError("syndrome entries must be GF(2^12) words")
    # The 17-degree frame is monic A=x^17 and B is the highest 17 syndrome
    # coordinates in the D70 low-to-high coefficient layout.
    a = [0] * degree + [1]
    b = (s[-degree:] if len(s) >= degree else s[:])
    b = trim(b)
    quotients = []
    gates: list[Gate] = []
    stopped = None
    base_live = (len(a) + degree) * 12
    q_words = 0
    peak = base_live
    for step in range(WINDOW_DIVISIONS):
        if not b:
            stopped = "zero-polynomial pivot"
            break
        q, r, pivots = poly_divmod(FIELD, a, b)
        quotients.append(tuple(q))
        q_words += len(q)
        if pivots:
            # A D70 Step computes one reciprocal of B's leader and shares it
            # across all scalar quotient coefficients in this polynomial
            # division (the `header`/`source_division` path).
            gates.append(Gate("INV12", (step, b[-1]), INVERSE12_T))
        for shift, numerator, denominator, _ in pivots:
            # Quotient coefficient = numerator * cached reciprocal.
            gates.append(Gate("MUL12", (step, numerator, denominator), MUL12_T))
            # One reversible multiply-accumulate per divisor coefficient.
            for j, value in enumerate(b):
                if value:
                    gates.append(Gate("MAC12", (step, shift + j, j), MUL12_T))
        a, b = b, r
        # Live original frame, retained quotient words, inverse helper, and
        # one 12-bit multiply output; liveness is monotone across the window.
        peak = max(peak, base_live + q_words * 12 + INVERSE12_HELPERS + 12)
    return WindowResult(tuple(a), tuple(b), tuple(quotients), tuple(gates), stopped, peak)


def inverse_window(result: WindowResult) -> tuple[tuple[int, ...], tuple[int, ...]]:
    """Reverse the SSA transition list using the retained quotient polynomials."""
    a, b = list(result.a), list(result.b)
    for q in reversed(result.quotients):
        # Forward was (old A, old B) -> (old B, remainder, quotient).
        old_b = a
        old_a = _poly_add(FIELD, _poly_mul(FIELD, q, old_b), b)
        a, b = old_a, old_b
    return tuple(a), tuple(b)


def _poly_mul(gf: GF, a: Iterable[int], b: Iterable[int]) -> list[int]:
    out = [0] * max(0, len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] ^= gf.mul(x, y)
    return trim(out)


def _poly_add(gf: GF, a: Iterable[int], b: Iterable[int]) -> list[int]:
    out = [0] * max(len(a), len(b))
    for i, x in enumerate(a):
        out[i] ^= x
    for i, x in enumerate(b):
        out[i] ^= x
    return trim(out)


def gate_listing(result: WindowResult) -> list[tuple[str, tuple[int, ...], int]]:
    """Return the emitted gate macro list as (opcode, SSA operands, T count)."""
    return [(g.op, g.args, g.toffolis) for g in result.gates]

