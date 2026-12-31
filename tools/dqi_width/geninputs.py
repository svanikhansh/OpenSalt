"""Official-sampler dqi shots -> qinit.bin (nq x W u64) and binit.bin (nb x W u64), shot s = word s//64, bit s%64."""
import sys, os
from pathlib import Path
import numpy as np, kickmix as km
sys.path.insert(0, os.environ.get('VQCC_COMP', str(Path(__file__).resolve().parents[2] / 'data' / 'competition')) + '/verifiers')
from dqi import verify_submission_dqi as V

def main(kmb, W, seed, out='.'):
    c = km.Circuit.from_file(kmb)
    spec = V.ProblemSpecDQI(m=4095, n=70, degree=12, r=2016, num_shots=64 * W)
    S, E, _ = V.validate_registers(c, spec)
    sq = [int(str(q)[1:]) for q in S]; eb = [int(str(b)[1:]) for b in E]
    wp = V.optimal_dqi_weights(spec.m, spec.max_errors, spec.degree, spec.r) ** 2
    tables = V.FieldTables(km.GF2Field(spec.degree))
    rng = np.random.default_rng(seed)
    n = 64 * W
    syn, mbuc, phases = V.sample_shots(spec, tables, rng, n, wp)
    sb = V.to_bits(syn, spec.degree)      # (840, n) bool, in register order
    mb = V.to_bits(mbuc, spec.degree)     # (49140, n)
    def pack(rows):                       # bool (k, n) -> (k, W) u64
        b = np.packbits(rows.reshape(rows.shape[0], W, 64)[:, :, ::-1], axis=2, bitorder='big')
        return b.view('>u8').reshape(rows.shape[0], W).astype(np.uint64)
    q = np.zeros((c.num_qubits, W), np.uint64); q[sq] = pack(sb)
    b = np.zeros((c.num_bits, W), np.uint64); b[eb] = pack(mb)
    q.tofile(f'{out}/qinit.bin'); b.tofile(f'{out}/binit.bin')
    np.save(f'{out}/sq.npy', np.array(sq))
    print('nq', c.num_qubits, 'nb', c.num_bits, 'shots', n, 'mean weight', float((syn != 0).any(1).mean()) if syn.ndim == 2 else '')

if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
