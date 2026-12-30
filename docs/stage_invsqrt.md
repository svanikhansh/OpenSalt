# invsqrt stage (`src/opensalt/stage_invsqrt.py`)

The invsqrt stage is a guarded optimiser that works on any invsqrt circuit (`.kmx` or `.kmb`). Each pass is kept only when two things hold. First, an exhaustive model check over every legal x passes and the modelled cost drops by at least `min_gain` (default 1.0 cost unit). Second, the official verifier screen passes (`verify_submission_invsqrt.verify` at 1 shot per x, 3,133,452 shots) and its score is strictly below the current winner's screen score. If no pass is kept, `out` holds the input unchanged. A `.kmx` input is re-encoded to `.kmb`; this is byte-identical for Atlas 19ac00a3 (SHA-256 `19ac00a3612d…`). The stage never modifies its input.

## Notebook call

```python
from opensalt.stage_invsqrt import cmd_invsqrt_optimize
r = cmd_invsqrt_optimize({'path': WINNER_INVSQRT,          # .kmb or .kmx; never modified
                          'out': '/kaggle/working/cand/invsqrt_stage.kmb',
                          'budget_s': 900, 'workers': 4,
                          # optional knobs
                          'passes': ['peephole', 'merge', 'rot'], 'screen': True,
                          'min_gain': 1.0, 'rot_drop_all': False})
# r: changed, before/after (modelled), screen_before/screen_after (official screen, when a pass was screened),
#    passes [per-pass entries with modelled_before/after, accepted, reason], log, wall_seconds
```

The stage needs the environment variable `VQCC_COMP`, set to the competition root. It adds `COMP/verifiers` to `sys.path`, and adds `COMP/kickmix` only on Linux. A CLI form also exists: `python stage_invsqrt.py '{"path": ..., "out": ...}'` prints one JSON line.

Runtime on a 10-core Mac: 60 s and 2.5 GB RSS on 19ac00a3, 29 s on Tony Li's build. Each pass that reaches the official screen adds about 14 s on 10 cores (roughly 40 s on 4 Kaggle cores).

## The model

The stage includes a packed classical simulator: 64 shots per uint64 word, every x from 1 to 3,133,452 in one batch, about 3.5 s per run. Its semantics follow the kickmix semantics documented in the QCC Circuit Atlas `kmsim` (asteriospanoras, Apache-2.0). On 19ac00a3 it reproduces the official 200M-shot receipt exactly:

| | official receipt | model |
|---|---|---|
| rotation eps | 3.0347127157720326e-13 | 3.0347127157720326e-13 |
| worst error / tol | 0.9988234118645649 | 0.998823411844556 |
| mean Toffolis | 1433.2505 | 1433.2569 (HMR sampling) |
| cost | 60,127.79 | 60,128.01 |

The min margin, min(tol − |err|), is 58,803,256 units of 2^-64 turns. It is identical in the model, the screen and the full verify. This is because the phase is deterministic per x: it is the same for two measurement seeds, and this is checked.

## Passes

1. **peephole** removes Toffolis using facts that hold over every legal x and every simulated measurement branch:
   - A CCX whose target already holds `a AND b` (an uncompute) becomes `HMR t -> m; CZ a b if m`. This is measurement-based uncompute: 0 Toffolis, with the exact phase fixup. The stage never emits `R`.
   - A Toffoli-like gate whose product is always 0 is deleted. One with a constant-1 control, or a control that implies the other, becomes a CX, CZ or SWAP. One whose product equals an existing wire (or its complement) becomes a CX or CZ from that wire.
   - A conditioned op keeps its condition by being wrapped in PUSH/POP.

   The pass iterates up to 4 rounds.
2. **merge** does register allocation. The occupancy of a qubit at op k means it is non-zero in some shot before or after op k, or op k touches it. The pass greedily colours scratch qubits whose occupancies are disjoint, then compacts the indices. The x register keeps its indices.
3. **rot** refits the rotations. The phase is `D(x) + Σ_i a_i·b_i(x)`, where `b_i(x)` is the (deterministic) value of the rotated qubit. So maximising the verifier's min margin over the rotation angles is a linear program. The pass solves it with HiGHS using cutting planes. It starts from the 20k tightest rows on each side, 60k random rows and one row per distinct bit pattern, then adds violated rows until the exact integer margin matches the LP. It then tries dropping rotations greedily (smallest angle first), re-solving the LP each time, and keeps a drop only if the verifier's formula `Q·(T + (t + n_rot·(0.56·log2(1/eps)+5.3))/4)` falls. Refitted angles are written as exact dyadic decimals (multiples of 2^-63 half-turns). A test checks that kickmix reads them back bit-exactly.

## Measured results

| input | modelled before | peephole | merge | rot refit | rot drop | after |
|---|---|---|---|---|---|---|
| Atlas 19ac00a3 (36q, Syed → Moran Zavdi → Atakan Aldemir lineage) | 60,128.01 | 0 rewrites | 36 → 36 | margin 58,803,256 → 58,803,290 (−0.0001) | every one of 33 infeasible | **unchanged** |
| Tony Li 68eb8c13 (39q; Geremie Yeo divider, jackvd carry) | 61,696.16 | 0 | 39 → 39 | already optimal | infeasible | **unchanged** |
| 12 more Atlas circuits (36–39q) | — | 0 | no merge | — | — | — |

**Result: no gain on any public circuit tested (high confidence).**

- **Rotations.** No spare precision is left. The authors already balanced the angles: many inputs (x = 1395, 1,274,250, 3401, …) sit at the same margin to within 20 units. The LP confirms the angles are optimal. Dropping even the smallest rotation (2^-36 turns) leaves a margin of −38,987,484, and every larger rotation is worse; all 33 were tried. Doubling the margin would only be worth about 4.6 Toffoli-equivalents anyway. The "2^-28.6 spare" figure does not apply to these circuits.
- **Qubits.** 19ac00a3 is at 36 live qubits over 7,322 ops, in 425 separate peak segments. Every scratch qubit is busy at every peak, so no renaming lowers Q. Lowering Q needs op reordering or arithmetic redesign.
- **Toffolis.** No Toffoli in any of these circuits is an uncompute that is not already measurement-based, has a constant or implied control, or has a product already on a wire.
- **Parity with 59,875.75 (−7 Toffolis).** Not reproduced. Tony Li's `carry.py`, `lend29.py` and `build.py` anchor on exact v90 gate windows (`locate` raises on 19ac00a3), so they do not port as-is. I probed generic "delayed phase correction" on 19ac00a3: moving each measurement-conditioned fixup (82 condition bits, roughly 17 Toffolis at 0.5) to a later point where its phase function is a wire or a product of two wires. No such later point was found in the sampled search. The fixups in the uncompute sweep need carries that are being destroyed. The 7-Toffoli saving in the "Borrowed Carry and Delayed Phase Correction" build therefore needs that build's hand transplant, or its file, as a candidate (stage 1, baseline parity).

The passes are still worth running in the notebook. Because they are generic, they will catch redundancies in any new or spliced candidate (for example orecord's generator, or a future transplant), at a cost of about 1 minute.

## Tests

`tests/test_stage_invsqrt.py` has 9 tests and runs in about 28 s:

- The packed simulator matches the kickmix phase.
- MBU and constant-control rewrites preserve the action under 3 measurement seeds, lower the Toffoli count and emit no `R`.
- Conditioned rewrites keep their condition.
- A merge lowers Q from 26 to 24 and preserves the action.
- Live ranges never merge.
- The LP margin is exact and improves.
- The cost formula matches the verifier.
- On 19ac00a3, the model matches the official receipt, and refitted angles round-trip through kickmix bit-exactly on the 64 tightest inputs.

Run them with `VQCC_COMP=data/competition python -m pytest -q tests/test_stage_invsqrt.py`.

## Credits

Circuits analysed:

- the Syed Asad Ali → Moran Zavdi → Atakan Aldemir lineage (Atlas 19ac00a3)
- Tony Li's build, with Geremie Yeo's divider and jackvd's carry transplant
- orecord's generator and notebook helpers

The simulator semantics follow asteriospanoras' QCC Circuit Atlas `kmsim`. All of these are Apache-2.0.

## Dec 22: certified rotation refit and the 35-qubit test (19ac00a3)

**Rotation refit: proved optimal, 0 gain.**
- **Setup.** With the 33 rotated bits fixed, the margin is a linear program over 6.27 M constraints (both sides for all 3,133,452 x). Every x has its own rotated-bit pattern, so no row reduction is possible.
- **Method.** Cutting planes with exact int64 re-checks of every candidate, and no box on the angle changes. The bound comes from an exact rational dual certificate (Fractions, 28 constraints): weights y ≥ 0 with Σy = 1 and Σ y± B = 0 bound the margin for every real or integer angle change.
- **Result.** The certified upper bound is 58,803,291.8 units. The current margin is 58,803,256, and the best integer refit gets 58,803,289. The headroom is 36 units out of 5.9e7, about 3e-6 Toffoli-eq.
- **Ceiling.** For comparison, err = 0 everywhere would give min tol = 621,138,291 (10.6x, about 15.7 Toffoli-eq). The rotated bits we have cannot reach it.
- **Why the old fit "failed".** On the 80k starting rows the LP margin was +58.8 M while the true integer margin was −10.1e9. The cause was a missing active set, not scaling or rounding. Per-row norm scaling changed nothing. The loop converges in 3–4 rounds of adding violated rows.
- **Drops.** All 33 single-rotation drops are certified infeasible. The smallest (2^-36 turn) has a margin upper bound of −38,987,482.
- **Extra rotation.** Column generation over every unconditioned (op, qubit) value found 8,803 columns that raise the LP. The best 12 tested as a 34th rotation give at most 1.37x the margin, at a cost of 60,315 against 60,128. Paying for an extra rotation needs at least 2.9x.
- **Scripts:** scratchpad `rotfit/` (reduce.py, cert.py, drops.py, colgen.py, add34.py).

**35 qubits: killed.**
- **Live map.** Live count reaches 36 in 415 windows (6,979 ops, ops 6,526–33,669). Only 1 window has an idle qubit that can be rebuilt with CNOTs alone.
- **Information-bound windows.** In 10 windows no idle qubit is a function of the other 35 (checked exactly over all x).
- **Cost of evicting.** Covering the rest takes at least 42 evict-and-rebuild steps, each a degree > 2 function, so at least 168 Toffolis/shot against 48 per qubit. Borrowing an x qubit dirty costs at least 311.
- **q28.** The normalization flag (x < 2^14, later 64 ≤ x < 2^14) is held from op 118 to the end and is never recoverable from the other qubits.
- **Scripts:** scratchpad `inv35/`.

## Dec 27: Atakan Aldemir's V13 inverse (`stage_invsqrt_v13.py`, d8e29bcb)

Guarded stage `invsqrt_v13`, run right after `invsqrt_parity` and only when the winner is its output 6e067667. It ports
the text rewrite of Atakan Aldemir's "QCC: Phase Checks and Shorter XOR Networks" V13 (code cell 28: `make`,
`direct`, `compress` and helpers) unchanged: kmb -> kmx lines through kickmix, rewrite, kmx -> kmb.

* Cyclic routing of each five-wire group: four conditional updates x -> x xor u (v.x) per slot (one CCX each) in the
  threshold basis 512, 4, 24, 34, 72, 136, 256, which costs 5.75 expected Toffolis to clear (V6: 5.78125).
* Carries A and C of one adder measured as (P1 xor P3, P3); both sign corrections synthesised directly.
* Two T gates moved together; identical adjacent X/CX pairs with untouched operands cancel (`squeeze`).

| file | instructions | expected Toffolis (exact) | full official run (200,540,928 shots) |
|---|---:|---:|---|
| 6e067667 | 33,754 | 1,388.28125 | 58,583.97265, worst error 0.998744 at x = 957 |
| d8e29bcb | 32,297 | 1,388.25 | 58,582.82661, worst error 0.998744 at x = 957 (local, Dec 27, 4 min on 10 cores) |

The rebuild is byte-identical to Atakan's published file (V30 -> stage_invsqrt_parity -> stage_invsqrt_v13), and our
full run equals the Kaggle receipt in alexchilton v161 to every digit. No R gates (HMR + conditioned Z/CZ only).
Score effect: +0.00022 (33.96825 -> 33.96846 with the rest of the shipped set). Test: `tests/test_invsqrt_v13.py`
(set `VQCC_V30_INV` to the V30 file for the byte check).

## Dec 27 (later): Atakan Aldemir's V12 inverse on Borrun's E1073 (`stage_invsqrt_shared.py`, 0ee2e5dc)
Borrun's E1073 (124b6f0b, "VQCC C10 | 33.97035") rebuilt the middle section of 6e067667 (1,387.15625 expected Toffolis
per shot; its builder is not public, so it is carried as an xz-compressed KMB, as Atakan carries it). Atakan's V12
keeps E1073's middle and rebuilds the entry and return networks of 6e067667 so that the three-, four- and five-way
rotations share products, and re-orders the measurements that clear the seven threshold flags (q24-q30 hold T10,
T2+T6, T3, T4+T8, T5, T7, T9, where T_k = [x < 4^k]) for 5.625 expected Toffolis instead of 5.78125.

| file | expected Toffolis / shot (charge) | full official run (200,540,928 shots) |
|---|---|---|
| 6e067667 (input) | 1,388.28125 | 58,583.97265 |
| E1073 124b6f0b | 1,387.15625 | (Borrun) |
| **0ee2e5dc (V12)** | **1,387.000** | **58,537.84238819666**, 1,387.00013 Toffolis, worst 0.998744, PASS |

The stage runs only on 6e067667 and only with ALLOW_PREBUILT_BINARIES (E1073 is a binary). It is ordered before
invsqrt_v13; the two need the same input, and V12 is 1.25 Toffolis cheaper than V13.

### Dec 28: Atakan Aldemir's V3 sign move (530d96b0)
His One Square V3 found two implementations of the same high-bit update inside the inverse. When measurements b340 and
b399 are both one (1/4 of shots), the circuit now takes the second one; the sign that must follow is a 33-term Z / CZ
certificate at fixed KMX cuts (b1500 holds the choice while b399 is temporarily flipped). Expected paid gates in the
branch 16.25 -> 16: -1/16 per shot. `stage_invsqrt_shared` applies his edits after V12 (`patch`, on by default):
1,386.9375 expected Toffolis, 32,914 instructions, 36 qubits, byte-identical to 530d96b0.

### Dec 28 (later): Atakan Aldemir's One Square V4 and V5 (080e695f, 87e4377f)
* V4 (his cell 22): the two CCX gates feeding q33 are rewritten with (a+b)(a+c+d) + (a+b+c)(a+b+d) + b = ab + cd, so
  the first intermediate product changes and another sign can be paid with CZ: the V3 route now also covers b399 = 1,
  b340 = b315 = 0, b324 = b638 (b1501, 1/16 of shots): -1/64. 1,386.921875 expected Toffolis.
* V5 (his cell 24): in the expensive branch q25 is kept until q35 is cleared, and when m546 = m610 (selector b1503)
  the fourth carry is written straight into q28, which removes the later conditional CCZ on half of those shots:
  -13/64. His local replay (8,192 data assignments x 1,024 control/measurement cases) runs in `carry_v5`.
* `stage_invsqrt_shared` takes `patch` = 'v3' | 'v4' | 'v5' (config INV_SHARED_PATCH, default 'v5'); both rebuilds
  are byte-identical. Full official run of V5 here: **PASS 58,527.6780648322**, 1,386.71778 Toffolis/shot, 200,540,928
  shots, worst 0.998744 at x = 957 (V4 at the default salt: 58,535.03938 in his notebook). TRUSTED entry added.
* Extending V5 to the m546 != m610 half was priced and killed: the bracket t(D+E) + DE needs ABE with E gone after
  the CCX; with the two wires q19, q28 and one CCX the AB-free part of the span is D+E, not D, so no CX schedule pays it
  with Z/CZ alone. It needs a 37th qubit (2.8%) or a CCZ, which is what V5 keeps.

### Dec 28 (night): Carry Paths V1 (2f3501ec)
* Atakan Aldemir's early q28 readout when b108 = b610 = 0 (`carry_paths`, patch 'v6'): -1/8. Full run here: PASS
  58,523.21729834967.

### Dec 30: Carry Paths V2-V4 and Measure Early (694e6a31, a57c3cac, 2815380b, 9b6fc658)
* `stage_invsqrt_shared` continues the chain (`CHAIN`, patch 'v7'..'v10', default 'v10'), each step his text edits
  and local checks unchanged, each intermediate byte-checked:
  * V2 'v7' (`second_route`): Kaliden Aiarys's conditional second carry, -3/128 (1,386.5703125).
  * V3 'v8' (`three_carries`): the last three carry chains (nine products) become eight products plus one CCZ that
    runs only when its readout is one, -1/2; `ripple_signs` compares wires and every measurement sign on the 195
    patterns q14..q21 take over all inputs.
  * V4 'v9' (`direct_carry`): on the reachable states the second carry is x11 (x7+x8+x12+x26+x27) + x11+x12+x13+x26+x28,
    one product instead of two, old q27 kept on q9 for the second readout, both signs solved with NEG/Z/CZ: -1;
    `check_carry` on the 256 projected patterns.
  * Measure Early 'v10' (`measure_early`): the carry T at 27,105 and 27,323 is computed once; B is measured early to
    free q35 and C to free q9, their signs repaired later with pairwise phases and one CCZ when C reads one: -1/2;
    `check_delayed_terms` on all 16,384 assignments of the 14 active wires.
* V2 and V3 act on the in-memory text (as his notebook does); V1 and Measure Early on the text read back from the KMB.
  Inputs: 6e067667, V12, V5, or V4 2815380b (Measure Early alone).
* 1,384.5703125 expected Toffolis per shot (model), 36 qubits, 33 rotations. Full official run of 9b6fc658 here:
  **PASS 58,450.380173510996**, 1,384.57065 Toffolis/shot, 200,540,928 shots, worst 0.998744 at x = 957, 213 s on
  8 workers: equal to the receipt in kozykappa's 34.03311 notebook. TRUSTED entry added.
* `stage_invsqrt_v13` left the notebook (still in `src/` and tested): V13 cannot stack on V12, now 2.4 T behind.

### Dec 30 (evening): Sargis Khachatryan's Three CZs (54879dd2)
* `three_czs` (patch 'v11', now the default; also from 2815380b or 9b6fc658 alone): his `run_phase` / `quadratic` /
  `reduce_blocks`, unchanged, on the Measure Early text read back from its KMB. 530 conditional phase blocks are
  shortened (515 ten-instruction majority signs -> three CZs), 16 fits are refused, and 33,396 -> 29,766
  instructions. The charge is unchanged (1,384.5703125, 5.5 T, 33 rotations). Byte-identical to his file.
* Full official run here: **PASS 58,450.37519126617**, 1,384.57051 Toffolis/shot, 200,540,928 shots, worst
  0.998744 at x = 957, 110 s: his published figure. The default-salt cost is 0.005 below 9b6fc658's (a different
  draw), so the guard keeps it. On the board it scores 34.03312 (50 teams) against 34.03311 (124 teams). TRUSTED entry
  added.
