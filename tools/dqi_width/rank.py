import numpy as np, sys
def load(path, nq=900, W=32):
    raw = np.fromfile(path, dtype=np.uint64); rec = 1 + nq * W
    raw = raw.reshape(-1, rec)
    return raw[:, 0].astype(np.int64), raw[:, 1:].reshape(-1, nq, W)
def toint(row):
    return int.from_bytes(row.astype('<u8').tobytes(), 'little')
def rank_live(state, extra_ones=True):
    """state (nq, W): returns live count, rank of live vectors incl. the constant vector, and the dependent qubits."""
    W = state.shape[1]; ones = (1 << (64 * W)) - 1
    basis = {}
    def add(x):
        while x:
            h = x.bit_length()
            if h in basis: x ^= basis[h]
            else: basis[h] = x; return True
        return False
    add(ones)
    live = [q for q in range(state.shape[0]) if state[q].any()]
    dep = [q for q in live if not add(toint(state[q]))]
    return len(live), len(live) - len(dep), dep
if __name__ == '__main__':
    ks, S = load(sys.argv[1])
    for k, st in zip(ks, S):
        n, r, dep = rank_live(st)
        print(k, n, r, len(dep), [q for q in dep if q >= 840][:20], sum(q < 840 for q in dep))
