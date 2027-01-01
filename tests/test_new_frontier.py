"""Dec 27 frontier ports: Atakan Aldemir's V12 inverse on Borrun's E1073 with his V3 sign move (stage_invsqrt_shared),
Borrun's C10 and C22 loaders with youich wada's loaders 9 and 13 (stage_chem_c10, stage_chem_c22) and Atakan
Aldemir's one square with Areeb Ali's offset (stage_dqi_square), and his two-parity cache on it (stage_dqi_cache).

The C10 loaders are rebuilt from Borrun's construction records and must match his members byte for byte, with every
address, direction and measurement sign checked by his ``verify_lines``. The invsqrt and dqi rebuilds need their
source files (env VQCC_V13_SRC = the carry-reuse inverse 6e067667, VQCC_V5_DQI = Atakan Aldemir's V5 dqi f05f4d57)."""
import hashlib
import os
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src' / 'opensalt'))
import stage_chem_c10 as c10  # noqa: E402
import stage_chem_c22 as c22  # noqa: E402
import stage_chem_c27 as c27  # noqa: E402
import stage_dqi_square as dsq  # noqa: E402
import stage_dqi_cache as dca  # noqa: E402
import stage_invsqrt_shared as v12  # noqa: E402


# A chemistry table with C10's angle words (any of the 0fd9ad9c / 31f132eb sets); the loaders are built from its words.
CHEM_NPZ = Path(os.environ.get('VQCC_CHEM_NPZ', ROOT / 'kaggle_upload' / 'opensalt-inputs' / 'v13_chem' / 'dfthcsos'
                               / 'submission.npz'))
needs_words = pytest.mark.skipif(not CHEM_NPZ.is_file(), reason='set VQCC_CHEM_NPZ to a submission.npz with C10 words')


def test_e1073_blob_decodes_to_borruns_file():
    data = v12.e1073_bytes()
    assert hashlib.sha256(data).hexdigest() == v12.E1073_SHA


def test_v12_refuses_other_sources(tmp_path):
    p = tmp_path / 'x.kmb'
    p.write_bytes(b'not 6e067667')
    with pytest.raises(ValueError):
        v12.cmd_invsqrt_shared({'src': str(p), 'out': str(tmp_path / 'y.kmb')})


def test_dqi_square_refuses_other_sources(tmp_path):
    p = tmp_path / 'x.kmb'
    p.write_bytes(b'not V5')
    with pytest.raises(ValueError):
        dsq.cmd_dqi_square({'src': str(p), 'out': str(tmp_path / 'y.kmb')})


def test_dqi_cache_refuses_other_sources(tmp_path):
    p = tmp_path / 'x.kmb'
    p.write_bytes(b'not 14a1e38b')
    with pytest.raises(ValueError):
        dca.cmd_dqi_cache({'src': str(p), 'out': str(tmp_path / 'y.kmb')})
    assert not (tmp_path / 'y.kmb').exists()


@pytest.mark.skipif(not os.environ.get('VQCC_SQUARE_DQI'), reason='set VQCC_SQUARE_DQI to the one-square dqi.kmb '
                    '(14a1e38b); ~1 GB')
def test_dqi_cache_rebuild(tmp_path):
    r = dca.cmd_dqi_cache({'src': os.environ['VQCC_SQUARE_DQI'], 'out': str(tmp_path / 'cache.kmb')})
    assert r['match'] and r['sha256'] == dca.CACHE_SHA and r['predicted_saving'] == 10.0
    assert [w['removed'] for w in r['windows']] == [6] * 4


@needs_words
def test_c10_loaders_match_borrun(tmp_path):
    res = c10.build(tmp_path, c10.words_from_npz(CHEM_NPZ))
    assert {k: (v['ccx'], v['phase_errors'], v['match']) for k, v in res.items()} == {
        5: (238, 0, True), 9: (197, 0, True), 10: (198, 0, True), 13: (198, 0, True), 14: (198, 0, True)}


@needs_words
def test_c22_loaders_match_borrun(tmp_path):
    res = c22.build(tmp_path, c10.words_from_npz(CHEM_NPZ))
    assert {k: (v['ccx'], v['hmr'], v['phase_errors'], v['match']) for k, v in res.items()} == {
        2: (202, 81, 0, True), 3: (197, 81, 0, True), 4: (202, 81, 0, True), 6: (202, 81, 0, True),
        8: (202, 81, 0, True), 12: (202, 81, 0, True)}


def test_c22_refuses_other_tables(tmp_path):
    import numpy as np
    np.savez(tmp_path / 'submission.npz', angle_words=np.zeros(10, np.uint8))
    with pytest.raises(ValueError):
        c22.cmd_chem_c22({'src': str(tmp_path), 'out': str(tmp_path / 'out')})


def test_c10_refuses_other_tables(tmp_path):
    import numpy as np
    np.savez(tmp_path / 'submission.npz', angle_words=np.zeros(10, np.uint8))
    with pytest.raises(ValueError):
        c10.cmd_chem_c10({'src': str(tmp_path), 'out': str(tmp_path / 'out')})


@pytest.mark.skipif(not os.environ.get('VQCC_V13_SRC'), reason='set VQCC_V13_SRC to the 6e067667 invsqrt.kmb')
def test_v12_rebuild_matches_the_published_file(tmp_path):
    r = v12.cmd_invsqrt_shared({'src': os.environ['VQCC_V13_SRC'], 'out': str(tmp_path / 'v12.kmb'), 'patch': False})
    assert r['match'] and r['num_qubits'] == 36 and r['instructions'] == 32875
    assert r['charge_before'] == (1388.28125, 5.5, 33.0) and r['charge_after'] == (1387.0, 5.5, 33.0)
    r = v12.cmd_invsqrt_shared({'src': os.environ['VQCC_V13_SRC'], 'out': str(tmp_path / 'v12p.kmb'), 'patch': 'v3'})
    assert r['match'] and r['v12_match'] and r['sha256'] == v12.PATCHED_SHA and r['instructions'] == 32914
    assert r['charge_after'] == (1386.9375, 5.5, 33.0)
    for level, want, charge in (('v4', v12.V4_SHA, 1386.921875), ('v5', v12.V5_SHA, 1386.71875),
                                ('v6', v12.V6_SHA, 1386.59375)):
        r = v12.cmd_invsqrt_shared({'src': os.environ['VQCC_V13_SRC'], 'out': str(tmp_path / f'{level}.kmb'),
                                    'patch': level})
        assert r['match'] and r['sha256'] == want and r['num_qubits'] == 36
        assert r['charge_after'] == (charge, 5.5, 33.0)


@pytest.mark.skipif(not os.environ.get('VQCC_V5_DQI'), reason='set VQCC_V5_DQI to the V5 dqi.kmb (f05f4d57); ~1 GB')
def test_dqi_square_rebuild(tmp_path):
    r = dsq.cmd_dqi_square({'src': os.environ['VQCC_V5_DQI'], 'out': str(tmp_path / 'areeb.kmb'),
                            'square_out': str(tmp_path / 'square.kmb'), 'work': str(tmp_path / 'w')})
    assert r['square_match'] and r['match'] and r['sha256'] == dsq.AREEB_SHA


def test_sign_move_needs_the_v12_text():
    with pytest.raises(AssertionError):
        v12.sign_move(['X q0'] * 10)


def test_carry_paths_interface():
    assert v12.check_interface() == 4096


def test_carry_paths_needs_the_v5_text():
    with pytest.raises(AssertionError):
        v12.carry_paths(['X q0'] * 10)


@pytest.mark.skipif(not os.environ.get('VQCC_V13_SRC'), reason='set VQCC_V13_SRC to the 6e067667 invsqrt.kmb')
def test_v6_from_v12_and_from_v5(tmp_path):
    r = v12.cmd_invsqrt_shared({'src': os.environ['VQCC_V13_SRC'], 'out': str(tmp_path / 'v12.kmb'), 'patch': False,
                                'charge': False})
    assert r['sha256'] == v12.V12_SHA
    r = v12.cmd_invsqrt_shared({'src': str(tmp_path / 'v12.kmb'), 'out': str(tmp_path / 'v5.kmb'), 'patch': 'v5',
                                'charge': False})
    assert r['sha256'] == v12.V5_SHA
    r = v12.cmd_invsqrt_shared({'src': str(tmp_path / 'v5.kmb'), 'out': str(tmp_path / 'v6.kmb'), 'charge': False})
    assert r['match'] and r['sha256'] == v12.V6_SHA and r['num_qubits'] == 36
    with pytest.raises(ValueError):
        v12.cmd_invsqrt_shared({'src': str(tmp_path / 'v5.kmb'), 'out': str(tmp_path / 'x.kmb'), 'patch': 'v4'})


V12_FILE = ROOT / 'data' / 'ext' / 'v12' / 'invsqrt_0ee2e5dc.kmb'


@needs_words
def test_c27_loaders_match_borrun(tmp_path):
    res = c27.build(tmp_path, c10.words_from_npz(CHEM_NPZ))
    assert set(res) == set(c27.C27_PICK)
    for k, r in res.items():
        assert r['match'] and r['phase_errors'] == 0 and r['ccx'] == c27.C27_CCX[k]


def test_c27_refuses_other_tables(tmp_path):
    import numpy as np
    np.savez(tmp_path / 'submission.npz', angle_words=np.zeros(10, np.uint8))
    with pytest.raises(ValueError):
        c27.cmd_chem_c27({'src': str(tmp_path), 'out': str(tmp_path / 'out')})


def test_measure_early_needs_the_v4_text():
    with pytest.raises(AssertionError):
        v12.measure_early(['X q0'] * 10)
    with pytest.raises(AssertionError):   # no phase block to shorten: not the Measure Early text
        v12.three_czs(['X q0'] * 10)
    with pytest.raises(AssertionError):
        v12.three_carries(['X q0'] * 33000)


@pytest.mark.skipif(not V12_FILE.is_file(), reason='needs data/ext/v12/invsqrt_0ee2e5dc.kmb (Atakan Aldemir V12)')
def test_carry_chain_to_measure_early(tmp_path):
    """V12 -> Carry Paths V2, V3, V4, Measure Early and Three CZs, each byte-identical to the published file, and the
    last two again from the V4 / Measure Early file alone (as FAST may attach them)."""
    for level, want, charge in (('v7', v12.V7_SHA, 1386.5703125), ('v8', v12.V8_SHA, 1386.0703125),
                                ('v9', v12.V9_SHA, 1385.0703125), ('v10', v12.V10_SHA, 1384.5703125),
                                ('v11', v12.V11_SHA, 1384.5703125), ('v12', v12.V12F_SHA, 1384.546875)):
        r = v12.cmd_invsqrt_shared({'src': str(V12_FILE), 'out': str(tmp_path / f'{level}.kmb'), 'patch': level})
        assert r['match'] and r['sha256'] == want and r['num_qubits'] == 36
        assert r['charge_after'] == (charge, 5.5, 33.0)
    r = v12.cmd_invsqrt_shared({'src': str(tmp_path / 'v9.kmb'), 'out': str(tmp_path / 'me.kmb'), 'patch': 'v10',
                                'charge': False})
    assert r['match'] and r['sha256'] == v12.V10_SHA
    for src in ('v9.kmb', 'v10.kmb'):   # Three CZs, and the default level: Measure Early V4's sign fusion
        r = v12.cmd_invsqrt_shared({'src': str(tmp_path / src), 'out': str(tmp_path / 'cz.kmb'), 'patch': 'v11',
                                    'charge': False})
        assert r['match'] and r['sha256'] == v12.V11_SHA and r['instructions'] == 29766
        r = v12.cmd_invsqrt_shared({'src': str(tmp_path / src), 'out': str(tmp_path / 'f4.kmb'), 'patch': 'v12',
                                    'charge': False})
        assert r['match'] and r['sha256'] == v12.V12F_SHA and r['instructions'] == 33528
    # the default level: Measure Early V10's 62 byte edits on Carry Paths V4 (c821176a)
    r = v12.cmd_invsqrt_shared({'src': str(tmp_path / 'v9.kmb'), 'out': str(tmp_path / 'v13.kmb')})
    assert r['match'] and r['sha256'] == v12.PATCH_SHA['v13'] and r['charge_after'] == (1384.53515625, 5.5, 33.0)
    r = v12.cmd_invsqrt_shared({'src': str(V12_FILE), 'out': str(tmp_path / 'v13b.kmb'), 'patch': 'v13',
                                'charge': False})
    assert r['match'] and r['sha256'] == v12.PATCH_SHA['v13']
    with pytest.raises(ValueError):
        v12.cmd_invsqrt_shared({'src': str(tmp_path / 'v9.kmb'), 'out': str(tmp_path / 'x.kmb'), 'patch': 'v6'})
    with pytest.raises(ValueError):
        v12.cmd_invsqrt_shared({'src': str(tmp_path / 'v10.kmb'), 'out': str(tmp_path / 'x.kmb'), 'patch': 'v10'})
