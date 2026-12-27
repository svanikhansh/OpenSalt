"""Atakan Aldemir's V13 inverse (cyclic routing, paired phase corrections) rebuilt from the carry-reuse 6e067667.

The GF(2) helpers are checked directly. When the V30 file is on disk (env VQCC_V30_INV), V30 -> stage_invsqrt_parity
-> stage_invsqrt_v13 must give Atakan's published d8e29bcb byte for byte, at 36 qubits, 1/32 fewer expected Toffolis
per shot and the same T and rotation counts."""
import os
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src' / 'opensalt'))
import stage_invsqrt_v13 as v13  # noqa: E402


def test_span_and_products():
    s = v13.Span()
    s.add(0b011, 'a')
    s.add(0b110, 'b')
    assert sorted(v13.Span.sol(s, 0b101)) == ['a', 'b']
    assert s.sol(0b1000) is None
    assert v13.rref([0b11, 0b01]) == (0b01, 0b10)
    assert v13.step(0b100) == 0b111 and v13.product(4, 4) == 4


def test_compress_cancels_only_untouched_pairs():
    assert v13.compress(['CX q1 q2', 'CX q1 q2', 'X q3']) == ['X q3']
    assert v13.compress(['CX q1 q2', 'CX q2 q3', 'CX q1 q2']) == ['CX q1 q2', 'CX q2 q3', 'CX q1 q2']
    assert v13.compress(['X q1', 'HMR q2 b1', 'X q1']) == ['X q1', 'HMR q2 b1', 'X q1']


def test_refuses_other_sources(tmp_path):
    p = tmp_path / 'x.kmb'
    p.write_bytes(b'not 6e067667')
    with pytest.raises(ValueError):
        v13.cmd_invsqrt_v13({'src': str(p), 'out': str(tmp_path / 'y.kmb')})


@pytest.mark.skipif(not os.environ.get('VQCC_V30_INV'), reason='set VQCC_V30_INV to the V30 invsqrt.kmb (064a11bf)')
def test_rebuild_matches_the_published_file(tmp_path):
    import stage_invsqrt_parity as ip
    mid = tmp_path / 'carry.kmb'
    assert ip.cmd_invsqrt_parity({'src': os.environ['VQCC_V30_INV'], 'out': str(mid), 'charge': False})['match']
    r = v13.cmd_invsqrt_v13({'src': str(mid), 'out': str(tmp_path / 'v13.kmb')})
    assert r['match'] and r['sha256'] == v13.V13_SHA
    assert r['num_qubits'] == 36 and r['instructions'] == 32297
    assert r['charge_before'] == (1388.28125, 5.5, 33.0)
    assert r['charge_after'] == (1388.25, 5.5, 33.0)
