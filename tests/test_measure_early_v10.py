"""Atakan Aldemir's Measure Early V10 (stage_measure_early_v10): his tables decode to their pins, the four chemistry
loaders compile from his plans to his members byte for byte (checked on every address, direction and sign), and the
dqi and inverse stages refuse any other source. The dqi rebuild needs 0ace79af (env VQCC_V4_DQI, ~1 GB); the inverse
rebuild from Carry Paths V4 runs in test_new_frontier.test_carry_chain_to_measure_early."""
import hashlib
import os
import shutil
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src' / 'opensalt'))
import stage_measure_early_v10 as v10  # noqa: E402

CHEM_NPZ = Path(os.environ.get('VQCC_CHEM_NPZ', ROOT / 'kaggle_upload' / 'opensalt-inputs' / 'v13_chem' / 'dfthcsos'
                               / 'submission.npz'))


def test_tables_decode_to_their_pins():
    inverse = v10.edit_table('inverse')
    timing = v10.edit_table('timing')
    assert [len(c) for c in inverse] == [62]
    assert [len(c) for c in timing] == v10.records['timing']['counts'] and sum(map(len, timing)) == 17422
    assert v10.final_header[:6] == [2, 900, 106024, 4165, 90766719, 317886]
    assert v10.unpack31(v10.plan_data31, v10.plan_pin31).keys() == {'1', '5', '7', '11'}


@pytest.mark.skipif(not CHEM_NPZ.is_file(), reason='set VQCC_CHEM_NPZ to a submission.npz with the bc0a9fc4 words')
def test_chem_loaders_match_atakan(tmp_path):
    src = tmp_path / 'src'
    src.mkdir()
    shutil.copy(CHEM_NPZ, src / 'submission.npz')
    r = v10.cmd_chem_v10({'src': str(src), 'out': str(tmp_path / 'out')})
    assert r['match']
    assert {k: (v['ccx'], v['checked'], v['sha256'][:8]) for k, v in r['loaders'].items()} == {
        1: (233, True, '2d8fbd5e'), 5: (233, True, '480a6027'), 7: (233, True, '70f511cb'), 11: (233, True, '00da31ba')}
    assert (tmp_path / 'out' / 'submission.npz').read_bytes() == CHEM_NPZ.read_bytes()


def test_stages_refuse_other_sources(tmp_path):
    p = tmp_path / 'x.kmb'
    p.write_bytes(b'not the source')
    with pytest.raises(ValueError):
        v10.cmd_dqi_v10({'src': str(p), 'out': str(tmp_path / 'y.kmb')})
    with pytest.raises(ValueError):
        v10.cmd_invsqrt_v10({'src': str(p), 'out': str(tmp_path / 'y.kmb')})
    assert not (tmp_path / 'y.kmb').exists()


@pytest.mark.skipif(not os.environ.get('VQCC_V4_DQI'), reason="set VQCC_V4_DQI to Atakan Aldemir's V4 dqi.kmb "
                    '(0ace79af); ~1 GB')
def test_dqi_v10_rebuild(tmp_path):
    r = v10.cmd_dqi_v10({'src': os.environ['VQCC_V4_DQI'], 'out': str(tmp_path / 'v10.kmb')})
    assert r['match'] and r['sha256'] == v10.V10_DQI_SHA and r['paid_static'] == 317886
    h = hashlib.sha256((tmp_path / 'v10.kmb').read_bytes()).hexdigest()
    assert h == 'e6f6c45afdd1f652aa1ff70019b1b092eacaa54d7b1642b85bf307d6c75cdee1'
