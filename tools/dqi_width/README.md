# dqi width tools (analysis only)

Bit-packed value simulator and liveness profiler for dqi `.kmb` files, reading the KMB column streams directly
(165M ops in ~1 s for 256 shots on an M-series Mac). Opcodes, from one-gate probes: 0 NEG, 1 POP_CONDITION,
16 Z, 17 X, 18 R, 32 CZ, 33 CX, 34 SWAP, 48 CCZ, 49 CCX, 50 CSWAP, 64 BIT_STORE0, 65 BIT_STORE1, 66 BIT_INVERT,
80 HMR; +128 = `if b` (129 = PUSH_CONDITION if b). Operand columns: 3-qubit ops in 2/3/4 (target 4),
2-qubit ops in 5/6 (target 6), 1-qubit ops in 7, a bit operand in 8, the condition bit in 9.

    cc -O3 -march=native -o live live.c
    python geninputs.py dqi.kmb W SEED            # 64*W official-sampler shots -> qinit.bin, binit.bin
    ./live dqi.kmb qinit.bin binit.bin W BUCKET out [snaps.txt]
    THRESH=890 ./live ...                          # also writes out.win890: windows with live > 890
    python rank.py out.snaps                       # live count and GF(2) rank of the live values per snapshot
    python parked.py dqi.kmb A B                   # qubits untouched in [A, B) with last/next touch

`live` checks the end state (ancillas zero, syndromes restored) and prints mean executed Toffolis per shot.
Snapshot files hold, per op index, the full qubit state (nq x W u64). HMR outcomes are random bits.

Free width rewrites (both pass the official verifier at unchanged cost; they shorten windows above a width target
but do not lower this decoder's 900 peak, see RESEARCH_LOG.md, Dec 31):

    FRESH=fresh.bin ./live dqi.kmb qinit.bin binit.bin W 0 x        # flags CCXs whose target starts at zero
    python rewrite_fanout.py dqi.kmb fresh.bin out1.kmb               # fresh AND -> fan-out -> HMR: AND into a target
    INTERVALS=iv.bin ./live out1.kmb qinit.bin binit.bin W 0 y        # zero->zero helper lifetimes
    python rewrite_rename.py out1.kmb iv.bin out2.kmb                 # host linear-form helpers on a constituent
    python dump.py dqi.kmb A B                                        # print ops [A, B) as text
