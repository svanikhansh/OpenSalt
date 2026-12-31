"""Print ops [a, b) of a KMB as text."""
import sys, numpy as np, kmbfmt
NAMES = {0: 'NEG', 1: 'POP', 16: 'Z', 17: 'X', 18: 'R', 32: 'CZ', 33: 'CX', 34: 'SWAP', 48: 'CCZ', 49: 'CCX', 50: 'CSWAP',
         64: 'B0', 65: 'B1', 66: 'BINV', 80: 'HMR'}
def ops_range(path, a, b):
    d = kmbfmt.read(path); ops = d['cols'][1]; off, has = kmbfmt.offsets(ops)
    B = {2: 2, 3: 2, 4: 2, 5: 5, 6: 5, 7: 7, 8: 8, 9: 9}
    out = []
    for k in range(a, b):
        o = int(ops[k]); args = []
        for j in kmbfmt.channels(o)[1:]:
            v = int(d['cols'][j][off[B[j]][k]]); args.append(('b' if j in (8, 9) else 'q') + str(v))
        name = 'PUSH' if o == 129 else NAMES[o & 127]
        if o & 128 and o != 129: args[-1] = 'if ' + args[-1]
        out.append((k, name, args))
    return out
if __name__ == '__main__':
    for k, n, a in ops_range(sys.argv[1], int(sys.argv[2]), int(sys.argv[3])): print(k, n, ' '.join(a))
