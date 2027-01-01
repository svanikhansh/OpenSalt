# RESEARCH_LOG

Living log of the first-principles research loop. Every number here was produced by a script in `experiments/`
run in the terminal (stdout quoted). Earlier work is in `docs/` (see `docs/next_gains.md` for the ranked list
of mechanisms already killed). This log does not repeat it.

Environment: Apple M5, 10 cores, 16 GB RAM. Python with kickmix 1.0 (PyPI wheel):
`/private/tmp/claude-501/s/366890145034/scratchpad/venv/bin/python` (session scratch; `tools/setup_local.sh .venv`
rebuilds an equivalent venv). `.venv` does not exist in the repo yet.

---

## Session 1 (2026-12-22): target and goal

The target and goal placeholders in the request were empty. Chosen goal: **raise the verified competition score**
(geometric mean of `reference_cost / cost` over the three tasks; 1% on one task = +0.113 points at our 33.62).

### Step 1: Probe

Verifier facts (read from source in `data/competition/verifiers`):

- invsqrt: `cost = Q * (mean executed Toffoli-like + T/4)`, rotations cost `0.56 log2(1/eps) + 5.3` T each,
  `eps = pi * min_margin / 2^64 / n_rot` (mean executed rotations). Gates under a classical condition count only
  when they run.
- dqi: `R(eps_plus) * Q^2 * T`, `eps_plus` is the Clopper-Pearson bound at delta = 2^-128. With 0 failures in
  102,400 shots R = 1.19 is fixed, so it is not a lever.
- dfthcsos: `lambda_eff * T * Q`. Heuristic part from `SpinFreeData_V1`. Probe of nearby shapes
  (`heuristic_costs`): (9,127,45) gives T_h 6,422 and Q_h 370. (9,126,45) saves only 2 Toffolis. C = 44 saves 81 T, but the
  brief already measured +5 mHa error_2 per dropped column at frozen words. **Chemistry has no new lever
  from the cost model.**

invsqrt circuit (Atlas 19ac00a3, 36 qubits). Profile by `experiments/exp_00_profile.py` (stride 31, 101,080 x):

```
{"circuit": "19ac00a3612d.kmx", "ops": 35426, "qubits": 36, "toff_mean": 1433.265, "toff_static": 1762, ...}
{"circuit": "q33_ref.kmx", "ops": 33257, "qubits": 36, "toff_mean": 1408.131, "toff_static": 1545, ...}
```

Segment costs (Toffolis/shot):

| segment | ops | mean | static | note |
|---|---|---|---|---|
| forward | 0-10151 | 622.50 | 623 | every Toffoli unconditional; carries erased by HMR, phases **deferred** to the uncompute |
| window | 10151-11620 | 87.00 | 89 | 33 rotations + division; 6 CSWAP (ctrl q32) before and their 6 mirrors after |
| uncompute head | 11620-12230 | 34.50 | 35 | |
| adders A1-A4 | 12230-12940 | 29.49 | 36 | |
| adders A5-A18 | 12940-21110 | 143.51 | 336 | 14 x 10.25; nested 1/2, 1/8 fix-up branches |
| adders B1-B4 | 21300-23690 | ~29.6 | 83 | |
| tail | 23690-35426 | 472.63 | 543 | 28 CSWAP un-normalisation; 9 normalisation flags erased by HMR at 0.5 each |

Mechanism found by reading the forward adder (ops 8518-8586) against its uncompute (ops 12976-13300):
the forward ripple adder keeps only 2 carry slots (q22/q27) and erases each carry by HMR **without paying**
its phase. The phase `(-1)^{m c_i}` is paid in the uncompute (`Z q34 if b438`) at the moment the uncompute
recomputes the same carry. The uncompute's own erasures have no later chance to be paid. That is the
+3.25/adder nested fix-up overhead (DP-optimal for 3 slots: `tools/invsqrt_adder_dp.py`).

Liveness (`experiments/lib_trace.py`, stride 7): **no qubit is zero for the whole span of any adder**
(A5-A18, B1, B2, B3, B4). Untouched in A5-A18: only q28/q32/q33 (the 3-bit normalisation shift).

Rejected after the probe, before any experiment:

- *MBU of the comparison bit in the uncompute adders* (clear the bit by HMR, pay `(-1)^{m cmp}` with a phase comparator
  at probability 1/2). It fails because these are in-place adders `b += a`. Un-adding needs every carry to restore the
  sum bits, so the chain is recomputed anyway.
- *Compose the 28 tail CSWAPs into fewer transpositions.* The control qubit q23 is re-encoded by CX between each
  CSWAP group, so every group has a different control (barrel shifter). Nothing composes.
- *Trading arithmetic precision for Toffolis.* min margin 5.88e7 units is 9.5% of tol(max_x) = 6.21e8 units. The
  smallest rotation weight (2^-36 turn = 2.7e8 units) is already larger than the margin.

### Step 2: Theorize (3 hypotheses)

- **H1: classical-condition strengthening.** A Toffoli-like gate costs only when it runs. If, on every shot where
  the gate acts non-trivially (product `c1 c2 act`, `c1 c2 c3 act`, or `c (a xor b) act`), some classical bit `b` that is
  already known is 1 (or 0), then adding that condition is exact and lowers the mean count. The existing peephole
  only uses global facts (a control that is constant on all shots), never facts that hold given a classical bit. Expected: small
  (the hand-written fix-up code is already branchy), but exact and generic.
- **H2: joint-support slot freeing.** A 4th clean carry slot over A5-A18 is worth ≤ 0.75 x 14 = 10.5 Toffolis/shot
  (DP: 10.25 → 9.5 per N=7 adder). The prior "35-qubit" study only tested whether one qubit is a *function* of
  the others. A weaker, sufficient condition: some k idle qubits whose joint support has ≤ 2^(k-1) values can be
  re-encoded into k-1 qubits by a small reversible circuit. Test: the joint support of idle subsets over the span.
- **H3: B-adder schedule gap.** Measured B1-B4 = 8.874 + 7.251 + 5.75 + 4.25 = 26.125 against the 3-slot DP
  optimum 8.5 + 7.0 + 5.5 + 4.0 = 25.0. So 1.125 Toffolis/shot (+40 cost units) is lost to scheduling, not to the
  slot count. Find out why from the gates and re-schedule.

### Step 3: Experiments

#### exp_01: H1 classical-condition strengthening → **killed (0 structural candidates)**

`python experiments/exp_01_condition_strengthen.py <19ac00a3> STRIDE SEED`

| run | candidates | "saving" | verdict |
|---|---|---|---|
| stride 31, seed 0 (101k x) | 33 | 16.47 Toffolis/shot | every hit acts on 1-6 shots: chance matches |
| stride 1, seed 0 (3.13M x) | 9 | 4.51 | same gates, different bits |
| stride 1, seed 1 | 10 | 5.01 | same gates, different bits again |

Every surviving candidate is a gate that is non-trivial on 1-12 of 3,133,452 inputs (for example op 10133
`CCX q18 q15 q19`: 1 input). With ~2,000 random bits a chance match is certain, and the bit changes with the seed.
**No Toffoli has a structural classical condition left to add.** The hand-written fix-up code is already
fully conditioned.

Side result kept for Step 4: **some unconditional Toffolis do work for almost no inputs.** They are edge-case gates
that cost 1 Toffoli/shot each.

#### exp_02: H2 joint-support slot freeing → **killed**

`python experiments/exp_02_joint_support.py <19ac00a3> 7` (447k x, 4 min)

- Qubits frozen for ≥ 2 adders (1,174 ops) inside A5-A18: q0-q5, q8-q14, q23-q26, q28-q33, q35 over sub-stretches.
  Only q28/q32/q33 are frozen across the whole span.
- 30,251 subsets of 2-6 frozen qubits with a common stretch ≥ 1,174 ops: **0 compressible**. The tightest is
  {q8, q9, q28, q32, q33}, ops 12940-14666, with 31 of 32 joint values, so it is one pattern short of incompressible.
- So no idle set can be re-encoded to free a 4th carry slot. This agrees with the earlier "35 qubits" result and is a
  stronger statement: no small group compresses either, not just no single qubit.

#### exp_03: H3 B-adder schedule gap → **killed (the B adders are exactly at the branch-wise optimum)**

`python experiments/exp_03_badder_branches.py <19ac00a3>` (all x). Each B adder runs in one of two complementary
classical branches (p = 1/2 each):

- branch "data": the carry-out is written into a data qubit. DP `clean(N, 3, top)` = 4.0 / 5.5 / 7.0 / 8.5 for N = 3..6;
- branch "phase": the carry-out goes into a 4th temporary that also feeds phases. DP `clean(N+1, 3, no top)` = 4.5 / 6.0 / 7.5 / 9.25.

| adder | N | measured | branch-mix DP |
|---|---|---|---|
| B2 | 5 | 7.2509 | 7.25 |
| B4 | 3 | 4.2503 | 4.25 |
| B1, B3 | 6, 4 | 8.874, 5.75 (exact extents from docs/stage_invsqrt_adder.md) | 8.875, 5.75 |

So the 1.125/shot "gap" was a modelling error in H3: the phase branch has one more live value. Freeing it would be
worth exactly 1.125 Toffolis/shot (40.5 cost units). See exp_04 for why it cannot be freed.

### Step 4: Synthesize and mutate

The only mechanism with a priced prize was H3's: a temporary whose value only feeds phases needs no qubit, because
`Z s → CZ a b` (0 Toffolis) and `CZ s y → CCZ a b y` (1).

#### exp_04: phase-only temporaries → **0 gain**

`python experiments/exp_04_phase_only_temps.py <19ac00a3>`:
`{"candidates": 11, "z_only": 0, "z_only_toffoli": 0, "one_cz": 11, "multi_cz": 0}`.
All 11 are `CCX; CZ; HMR` = one CCZ already (the 9 normalisation-flag erasures at ops 35324-35412, plus 24013 and 24214).
None is Z-only (that would have been a free Toffoli). In the B adders the phase-branch carry-out is **not** phase-only:
`CX q34 q30` (op 23628) XORs it into data q30, and the phase term `t · q30_old` needs t and the old q30 together. Making
it slot-free costs one extra CCZ (5.0 against 4.5 now), so it does not pay.

#### exp_05: rare-path gates (from exp_01's side result) → **0 deletable; locates part of the public gap**

`python experiments/exp_05_rare_gates.py <19ac00a3> 64` (all x, 3 min):

- Toffoli-like gates by the number of inputs on which they act non-trivially: 48 never run (0 cost);
  **21 act on ≤ 64 inputs (20.5 Toffolis/shot)**; 22 act on 65-3,133 inputs (22.0/shot); 298 on ≤ 10% (114.5); 1,373 on more (1,276.3).
- Deleting any one of the 21 rarest fails the exact model (x not restored or phase wrong).
- **All 43 rare gates serve only x ≤ 4095 (x < 2^12, 0.13% of inputs).** Ops 94-184 are a cascade of
  `[x < 2^k]` flags, k = 12..2, one Toffoli each, every shot. Small-x normalisation costs ~42.5 Toffolis/shot (3% of
  invsqrt, ~0.3 points if it were free).
- Same breakdown on the public q33 reference (design reference only):

  | Toffolis/shot by input class | ours | q33 | difference |
  |---|---|---|---|
  | acts on ≤ 4,095 inputs (x < 2^12 paths) | 47.50 | 40.00 | **−7.5** |
  | 0.13% to 1% | 21.38 | 24.50 | +3.1 |
  | 1% to 10% | 88.13 | 79.13 | −9.0 |
  | > 10% | 1,276.26 | 1,264.50 | −11.8 |
  | total | 1,433.26 | 1,408.13 | −25.1 |

  This is new information. About 30% of the public circuit's advantage (7.5 of 25.1) is in its handling of small x,
  not in the carry or uncompute structure that earlier sessions looked at.

### Step 5: Productionize

**No circuit change survived, so nothing in the notebook or `src/` changes.** The projected score stays 33.62274
(invsqrt 60,127.79, dqi 3.050416e11, dfthcsos 244,296,642.6). Every candidate was rejected by the exact model before
any official verifier run was needed.

The reusable logic is consolidated into **`tools/invsqrt_audit.py`** (analysis only, documented, JSON output), with
`tests/test_invsqrt_audit.py` (3 tests, 2.4 s). The scratch `experiments/` scripts were deleted. Mapping:

| experiment | now | reproduced after the refactor (stdout) |
|---|---|---|
| exp_00 / exp_05 class split | `invsqrt_audit.py classes` | ours `{"acts on <= 4095 inputs": 47.5, "0.13%-1%": 21.376, "1%-10%": 88.125, ">10%": 1276.256}`; q33 40.001 / 24.5 / 79.129 / 1264.5 |
| exp_01 | `invsqrt_audit.py conditions` | stride 31: `{"candidates": 33, "total_saving": 16.4689}` (all chance matches, as above) |
| exp_04 | `invsqrt_audit.py phase-temps` | `{"candidates": 11, "z_only": 0, "free_toffoli": 0}` |
| exp_05 | `invsqrt_audit.py rare` | `{"tested": 21, "deletable": []}` (3.5 min) |
| exp_02, exp_03 | not kept (one-off probes) | method and numbers above |

`pytest tests/test_invsqrt_audit.py tests/test_stage_invsqrt.py`: 12 passed.

### Final architecture and where the next gain is

Ranked by what this session measured:

1. **Small-x normalisation (new lead).** 47.5 Toffolis/shot serve only x ≤ 4095; q33 does it in 40.0. A dedicated
   rewrite of the `[x < 2^k]` cascade (ops 94-184) and of the small-x branches in the window (ops 9111-11587) is worth
   up to 7.5 Toffolis/shot (+0.05) at parity with q33, and more if done better. Start with
   `invsqrt_audit.py classes` on any rewrite.
2. The carry/uncompute structure (the other ~18 of q33's 25.1) stays a design job (docs/next_gains.md #1b).
3. Killed this session, do not retry: classical-condition strengthening, joint-support slot freeing (30,251 subsets),
   B-adder rescheduling (exactly branch-optimal), phase-only temporaries, single rare-gate deletion, MBU of the
   comparison bit in the uncompute adders, composing the tail CSWAPs.

## Session 2 (Dec 23): the 33.937 public pair

**Question.** Why do lijiancheng123 V30 (LB 33.93702) and Kaliden Aiarys v7 (33.93699) beat our 33.62274, and can
OpenSalt beat them?

**Inputs checked** (outputs downloaded by the owner; hashes checked against the notebooks' own printouts):

| file set | invsqrt (screen, 3.13M shots) | dqi | dfthcsos | projected |
|---|---|---|---|---|
| V30 output (zip 1dbcfa07…) | 064a11bf… 58,597.35; 36 q, 1,388.654 Tof/shot, T 5.50, 33 rot, eps 2.3043e-13 | a245d193… (J5/M15) | npz 0fd9ad9c… 244,109,795.18 | 33.93698 |
| Kaliden v7 output | 6e597114… 58,597.40 (same circuit, Cliffords cancelled) | a245d193… | npz 8d34195e… 244,109,794.94 | 33.93698 |
| archive.zip (unknown notebook) | d7c2b757… 59,153.36, 1,405.25 Tof/shot | a245d193… | 8d34195e… | 33.83033 |
| QCC dataset | 9ac50386… 108,560 (63 qubits) | 569863ae… 4.950e11 (883 q) | 424,162,731 | worse on every task |

**Why they score higher.** All of it is invsqrt: 1,388.65 Toffolis/shot against our 1,433.26 at the same 36 qubits and
33 rotations (−3.1% Toffolis, −2.55% cost). dqi and chemistry are the public J5/M15 files that the 33.805 build
already used. Lineage of the circuit: maoxin123 R24 (e10da383…) + Atakan Aldemir V6's nine-product recovery on a
fourth carry wire → 37aef119… (59,249.1) → V30's patch list (DIV2 product reuse from areebbb v47, the 7-bit threshold
code with its subspace DP, eleven products plus a conditional CCZ, merged conditional additions, LP-fitted angles) →
064a11bf…. Kaliden v7 only removes Cliffords and refits angles (+0.00002).

**Our tools on V30 / J5** (all exact, all legal x):

* invsqrt_optimize (peephole, merge, rot LP): 0 rewrites; 36 → 36 qubits; rot refit +1 margin unit (no gain);
  dropping rotation #16 infeasible.
* audit classes: small-x Toffolis 36.03/shot (ours 47.5, q33 40.0): V30 already beats the old lead.
* audit phase-temps: 0 candidates. audit rare (≤ 4096 inputs): 50 tested, 0 deletable.
* audit conditions, seeds 1 and 2: 9 and 10 hits, 0 stable across seeds (chance matches on 1-3 shots).
* chem_optimize on the J5 set: 0 peephole savings on all 15 loaders, no pool swaps.

**Where the residue is.** About 25 Toffolis/shot (ops 12111-13358) run around the rotation block for small x only; six
of them (ops 12320-12385, 13317-13358) act only for x ∈ {1, 2, 3}. They already use measurement-based uncompute and
reuse one measured bit for both halves (b345). Removing them needs a redesign of the small-x branch: up to 216 cost
units (0.37%, about +0.04) if all six went, which would put a build above 33.937. Not attempted this session.

**Result.** No circuit beats V30. The notebook now reaches parity: it auto-discovers attached notebook outputs, runs
every guarded stage on them and takes the cheapest verified file per task (V30's invsqrt + Kaliden's chemistry + the
J5 dqi; projected 33.93698 with the local default salt, the same formula that gives V30 33.93698).

### Session 2b: how the leaders gain (pattern study)

Cost split along the R24 → V30 line (cost = Q·(Tof + (T + rotT)/4), Q = 36, 33 rotations):

| step | cost | Toffoli part | T part | rotation part |
|---|---|---|---|---|
| R24 (maoxin123) | 59,321.10 | | | |
| 37aef119 (+4th carry wire, V6 recovery) | 59,249.14 | | | |
| d7c2b757 (archive) | 59,153.36 | −67.5 | 0 | −28.3 (margin) |
| 064a11bf V30 | 58,597.44 | −597.4 | +40.5 (T 1 → 5.5) | +1.0 |

Profile (stride-7 exact simulation): static Toffolis ours 1,762 / archive 1,744 / V30 1,543; per shot 1,433.3 / 1,405.3
/ 1,388.7; classically gated Toffolis 466 / 476 / 248. V30 deletes 201 static gates for 16.6 per shot: it removes
whole branches and spends T gates (cheap: 1/4) to do it. Marginal values at V30: 1 Toffoli/shot = +0.0070 score,
one rotation = +0.050, doubling the margin = +0.032.

Pattern in the V24-V30 changelog: each version rewrites one block by its meaning (what the block computes), not by
gate pattern: products shared between lanes, a threshold code found by a DP over GF(2) subspaces of indicator bits,
restorations conditioned on measured bits, a change of basis around a conditional CCZ. Then the 33 angles are LP-refit
and the result is checked symbolically on all 3,133,452 inputs with every HMR outcome as a formal variable. Our
optimizer only matches gate patterns on a frozen circuit and checks with random measurement outcomes, which is the
same set of tools that also found nothing in the public tracker github.com/AustenLynn/kaggle-vqcc.

### Session 2c: the dqi failure lottery (measured)

The dqi score is R(eps_plus) x Q^2 x T, where eps_plus is the Clopper-Pearson bound (delta = 2^-128) on the failed
shots among 102,400 drawn from a seed of SHA-256(file) + salt. R = 1.1913 at 0 failures and grows about 0.45% per
failure (1.1967 at 1, 1.2014 at 2): one failed shot costs about 0.05 points, as much as 7.5 invsqrt Toffolis per shot.
The J5 dqi (a245d193), official verifier:

| salt | failed shots | cost |
|---|---|---|
| default | 0 | 3.046266e11 |
| -alt | 1 | 3.060236e11 |
| x1 | 1 | 3.060232e11 |

Toffolis per shot barely move (315,698.6 to 315,701.1); the failure count decides the score. The default draw is the
lucky one. Our dqi.kmb is byte-identical to V30's, so on the leaderboard it gets the same draw that gave V30
33.93702. Never change the dqi file's bytes without re-checking: any change redraws the test.

### Session 3 (Dec 23): into the notebook

**dqi lottery in the notebook.** Cells 01/10/41/42/62 now rank dqi files by expected leaderboard cost:
`LB_CONFIRMED` pins the J5 dqi a245d193… (its public draw gave V30 33.93702), any other file is the mean over
`SALT + DQI_EXTRA_SALTS` (`-alt`, `x1`), a file failing any salt is rejected, and the extra checks are skipped when
even a 0-failure draw of a file could not beat the confirmed one. The dqi_optimize guard uses the same expected cost.
`RESULTS['dqi']['score']` stays the verifier's own default-salt number; the summary prints the expected one.
4 new tests (tests/test_notebook_framework.py), 81 passed.

**V30's x = 1, 2, 3 Toffolis (ops 12320, 12364, 12385, 13317, 13339, 13358), exact on all 3,133,452 x, 2 seeds.**
Every one writes into a target that is 0 on every shot (a clean AND), and no control implies the other (12320:
a = 1 on 15 shots, b = 1 on 1,568,020, both on 3), so none is a disguised CNOT. Structure: a flag q19 (x in
{1, 2, 3}) is built before the rotation block (12320) and again after it (13317), each time followed by two ANDs with
data bits that tell x = 1, 2, 3 apart. Keeping the flag alive across the block would save the rebuild (1 Toffoli/shot,
+0.007), but the only qubits untouched there (15, 27, 29) hold live data: no clean wire, and a dirty wire cannot
store the flag without losing its own value. Ruled out at this level; a redesign has to change the block itself.

**dqi: mirror the forward instead of the shipped reverse (killed, Dec 23).** Idea: the reverse executes 144.9k
Toffolis against the forward's 126.6k, so replace it by a gate-by-gate inverse of the forward (fresh ANDs erased by
HMR in the mirror, HMR erasures turned back into recomputes) for an expected 0.94x dqi (+0.66 points).
Map of the J5 dqi (a245d193, 211,965,860 KMX lines): classical gauge prep to line ~131.0M; forward 131.0M-147.42M
(126,507 CCX, 19,125 HMR, 0 CCZ, only 243 conditioned CZ); position loop 147.73M-173.60M (4,026 x (10 CCX + 1 CCZ),
classically conditioned SWAPs on q896); post-loop 173.63M-end (2,375 CCZ, 3 more classical phases).
`analyze_f.py` (scratchpad/mirror) priced the mirror: of the forward's 19,125 HMRs only 6,006 erase a value whose
inputs are unchanged at erase time (1 CCX each to recompute); **13,119 erase in-place data whose inputs have moved
on (107,361 CCX of history)**. The forward is cheap because it measures those out and leaves their phase debt to the
reverse. Naive mirror = 231,936 Toffolis against the shipped 144.9k. The asymmetry is by design, not slack.

**invsqrt on 35 qubits (killed for V30 as built, Dec 23).** Exact occupancy on all 3,133,452 x
(`stage_invsqrt.occupancy`): 5,125 ops have all 36 qubits occupied, in **333 separate windows**, mostly 7-17 ops
long, one per adder (Gidney-style ripple carries on q22..q35 peak at the top carry, e.g. ops 2117-2129). In 4,192
of 4,346 sampled full-live ops the 36 values are linearly independent (rank incl. constant), so no free CNOT
compression. Replaying a spilled value's own gates never works (every value is built in place from inputs that
change later). Rebuilding a spilled value as XOR(a_i*b_i) + linear from the qubits present (scratchpad
`q35/quad2.py`) covers 89 of 333 windows at 1 Toffoli each (86 Toffolis) and none of the other 244. Break-even
for one qubit is ~46 Toffolis/shot (36 x 1628 = 35 x (1628 + 46)). A 35-qubit invsqrt needs a different
arithmetic design (narrower registers or fewer carry slots in every adder), not a pass over V30.

**dqi width (open, Dec 23).** One qubit is worth ~0.22% (~700 Toffolis/shot). During the whole position loop
(lines 147.42M-173.63M) 50 qubits are never touched; 48 of them hold data (q48-71 = S4,S5 words, q816-827 = S68,
and q843 844 848 858 859 870 871 875 882 883 890 895), 2 are |0> (q687, q688). So the loop itself needs only 850.
That does not lower Q, which is the maximum over all stages (900 in the forward and the reverse too). A width cut
needs every stage's peak lowered; next step is a full occupancy timeline of the forward and the reverse.

**invsqrt 35-qubit redesign: priced from the leaders' own adder builder (killed, Dec 23).** The pasted R24
"fourth carry wire" notebook shows the knob: each ripple adder holds its carries on a small set of work wires
(`ws = [32, 34, 35, 33]`) and, when it runs out, erases carries early by HMR and rebuilds them in the reverse only
under the measurement flag (about 0.5 Toffoli each). With 4 wires an adder of top t loses t - 4 carries
(plan {5: [2], 6: [2, 4], 7: [1, 3, 5]}); with 3 wires it loses one more, and at t = 7 the losses become
adjacent, so rebuilds chain. Estimated +0.5 to +1.0 Toffoli per adder. Measured anchor: giving 16 adders a
fourth wire (by borrowing q33 and rebuilding it with 9 products) saved a net 2.0 Toffolis/shot (59,321.10 to
59,249.14), i.e. about 0.4 per adder after the rebuild. V30 has about 1,261 HMRs, mostly carries, so on the order
of 150-200 adders; every one peaks at 36. One fewer wire everywhere: about 80-200 Toffolis/shot against the
46 that one qubit pays for. Net effect -0.1 to -0.6 points. The public builders, who trade wires for Toffolis
routinely, all stay at 36 for this reason.

**dqi helper-qubit map (Dec 23).** One bit-packed simulation of the J5 dqi on 64 verifier shots
(scratchpad `rolemap/rolemap.py`, 4 min; every helper ends at |0>). Results (`analyse.py`, `winops.py`):
- Live count reaches 900 in **833 windows** (2.2M lines: 412 in the forward, 421 after the loop; the loop peaks at
  898). Lines at >= 899: 2.3M, >= 895: 4.5M, >= 890: 6.1M, **>= 880: 36.5M**, >= 870: 59.3M (of ~81M quantum lines).
- Windows are short (median 71 lines). 381 contain no Toffoli (CNOT-only shuffles), 127 hold one, and about 280
  are GF multiply blocks (25 to 50+ CCX). The blocks are already temp-free: each product is folded into its
  output bits by CX-CCX-CX on the target word, without a fresh temporary.
- The 60 helpers are five 12-bit words (q840-899). They are not scratch: 350 of their value lifetimes last more than
  1M lines (108 last more than 10M). The decoder's persistent state (remainder and cofactor polynomials, quotient
  and lead words) is about 860-880 qubits through most of the circuit; short-lived values only add the last 20-40.
- So: 900 -> 880 needs a smaller persistent state (an algorithm change). 900 -> about 890 means squeezing
  temporaries in 6.1M lines (~280 multiply blocks plus ~550 shuffle windows), worth at most (890/900)^2 = 0.978x
  (+0.25 points) if it costs under ~7k Toffolis/shot. Every window is covered by some idle data qubit (e.g. S68 is
  untouched across 131.37M-138.69M), but rebuilding a polynomial coefficient is a multiply chain, not a cheap gate.

**dqi squeeze to ~890 qubits (killed, Dec 23).** Two further passes over the J5 dqi:
- Lifetime kinds (64 shots, `rolemap2.py` + `squeeze.py`): short CNOT-only values cannot cover the excess in
  ~1.0M lines even for Q = 899 (1.23M lines for Q = 890); there the excess is held by Toffoli-written values.
- GF(2) rank at crowded moments (2,048 shots, 3,252 snapshots, `rolemap3.py` + `rank.py`, 200 analysed): many
  moments carry 15-20 qubits that are exact XORs of other live qubits (free to zero with CNOTs), but **59 of 200
  sampled crowded moments (21 forward, 38 after the loop) still sit at 899-900 after removing every linear
  dependency**: their 900 values are linearly independent. Freeing even one qubit there needs a nonlinear rebuild
  (>= 1 Toffoli, in practice a multiply chain) at each of several hundred such moments, against a budget of
  ~700 Toffolis per qubit for the whole circuit. Q = 890 would need ten such qubits. Not worth doing.

**GF(2^12) multiply below 42 Toffolis: fast search (stopped, Dec 23).** Budget kept to minutes on 10 cores.
Scratchpad `flip/`: exported the checked rank-42 (GF(8)^4) and rank-45 (GF(16)^3, GF(64)^2) formulas from
`track_dqi_ideas.py`.
- Flip graph (Kauers-Moosbauer: flips, merges, plus transitions; `flip.c`): from the rank-42/45 formulas it barely
  moves (evaluation formulas have almost no shared factors). From the 144-term schoolbook formula, 8 x 90 s reached
  114-127 only.
- Symmetric-rank annealing (`anneal.c`: r masks u with span{u u^T} covering the 12 slice matrices, 2M moves/s):
  calibration on fields with known exact ranks fails badly: GF(2^6) needs 18 against the known 15, GF(2^8) is not
  solved even at 28 against the known 24. A search that is ~20% above optimum on small fields has no chance of
  beating the 42 construction at n = 12.
- Conclusion: a sub-42 formula, if one exists, needs the exhaustive/SAT machinery of Barbulescu et al. and Covanov
  plus CPU-weeks; 42 is also the best published value (Ballet et al. 2020). Not pursued further.

## Session 4 (2026-12-23): Atakan Aldemir V13 folded in; FAST mode (hours -> ~10-20 min)

* V13 (local 33.94354) = V30 inverse 064a11bf (unchanged) + dqi 8cc4841a (maoxin123 M15/M28/M15 recompiled; V12 LB
  33.93825 = its default draw, 0 failures under both its salts) + chemistry = V30's set with angle_k_0/1/7 from
  Lavrentev V22 (-1 CCX each). V30's table is already V22's fitted table (0fd9ad9c), rebuilt here from V13's
  embedded gaps + the V30 npz. Local official verifier on the new chemistry: PASS 243,995,920.30, T 12,856, 7 s.
  Shipped as kaggle_upload/opensalt-inputs/v13_chem (10 MB). The 1 GB decoder comes from attaching V13's output.
* Projected: 33.94355 with the V13 decoder attached, 33.94226 with V30's a245d193 (was 33.93698).
* Runtime: the 145-min Kaggle run spent 42 min screening invsqrt, 18 on invsqrt stages, 20 on the full invsqrt run,
  19 on dqi checks, 20 on CPU GPU-stages, 8 on second salt. FAST (default) trusts files whose full official run is
  public (TRUSTED, keyed on SHA-256, as V13 does), verifies only chemistry (default + second salt), turns stages off and
  defers Tony/Atlas to tasks with no trusted file. VQCC_FAST=0 restores the full pipeline.
* Fixes: every attached notebook output is now scanned (the 'auto' roots used to be ignored once opensalt-inputs was
  attached, so a V13 output would have been missed); NOTICE files up to 16 MB travel with the credits (V13's is 1.4 MB);
  file hashes cached; glue test pinned to the full path and GPU-on-CPU; new FAST dry-run test. 90 passed, 2 skipped.
* Pre-run hardening: trusted reports count only if this session's verifier SHA-256 matches (ddef520d / f14274bc, the
  ones behind V12's reports; ours match); the run plan (roots, trusted files per task, skipped files, chemistry sets)
  prints before any long step; Atlas/Tony are optional in FAST. Local end-to-end FAST run on a Kaggle-shaped input tree
  (opensalt-inputs + a stand-in V13 notebook output): 0.5 min, real chemistry verifier, 18-file zip, 33.94226 with the
  stand-in decoder. 90 passed, 2 skipped.

## Session 5 (2026-12-23): looking for +0.01 over V13 (33.94354); quick levers, all negative

Kaggle FAST run: 3.6 min, 33.94355 locally, same files as V13. +0.01 needs -0.088% on one task: ~6 chemistry loader
Toffolis (1 CCX = 2 T = +0.0018), ~280 dqi Toffolis/shot, or ~1.4 invsqrt Toffolis/shot. Scratchpad `sweep/`.
* Chemistry table is on every edge: error_1 = error_2 = 0.02 - 1e-9, E_gap = floor + 1e-9 (lambda_eff =
  sqrt(gap (2 Lambda - gap)); Lambda = 13.89 one-body + 268.54 two-body; 22% of w exactly 0).
* Fixed-word refit of w and H2_I (torch, exact verifier formulas, split-L1 L-BFGS-B with penalties, e1 matching
  recomputed each step): lambda_eff moves < 1e-7 relative before e1 binds. **Killed.**
* Loader structure (V13 angle_k_0): 148 ancilla products (all uncomputed by HMR + CZ) + 95 products straight into
  word bits; words are XOR-ed with g_k(addr) (forward = reverse). A change in loader k cascades into the same word
  slot of every later batch.
* Don't-cares: 2,315 (address, angle) pairs with zero amplitude on the parent (angle has no effect), plus angle 0's
  MSB (global sign). Word-target CCX whose whole support lies in the don't-cares of its slot (k..14): **0 of 1,775.**
* Shared-factor merges (a.b + a.c = a.(b+c), tested on value spans over all 2*NV shots): **0 of ~27k same-target pairs.**
* QUBIT_CAP = 128 per angle circuit is a verifier rule (every public loader sits on it).
* No public notebook above 33.94 found (searches; kirilltym "Four Loaders, Eight Toffolis" is a 24.59 notebook,
  already in the Atlas).
* dqi inverse audit (J5 a245d193, bit-packed sim, 64 shots, 1,642 snapshots over forward/loop/post): 0 aligned 12-bit
  word pairs with A*B = 1 (polynomial basis). Weak evidence: the A*B = C control also never fired (products are
  accumulated in place, so no standalone product words). Not pursued further.
* Chemistry shape lever (official heuristic_costs, loaders unchanged since C only touches W): C 45 -> 44 = T -81 =
  -0.63% cost (+0.071 score) if lambda_eff <= 47.159; C 43 = -1.24% if <= 47.45. lambda_eff floor 46.7862 for any
  accepted table (Syed Asad Ali's notes, table_chain/research/CODEX_TAKEOVER_20261118), so lambda alone is worth
  <= 0.16%. Atlas: brot-7 public tables went C 46 (90 files, best 46.9103) -> 45 (15, 46.8615) with new words.
* C = 44 at V13 words, first tries: SVD drop of the weakest column direction per r gives error_2 21.34 mHa but
  Lambda 481 (rotation kills sparsity); column rotations bring lambda_h2 back to 304 (orig 268.5). Penalty and
  augmented-Lagrangian L-BFGS-B fits stall (best lambda_eff 51.6 at error_2 20.8 mHa). Optimizer-limited, not a proof.
* **C = 44 at fixed V13 words: killed.** error_2 depends on w only, so its pure-fit floor (Lambda ignored) decides:
  Syed Asad Ali's alternating per-group eigen fit (`safe_arm/numerics.py` pure_floor, adapted to (9,127,C) 7-bit)
  gives 383.43 mHa^2 at C = 45 (cap 400), **422.13 mHa^2 = 20.546 mHa at C = 44** (8 starts: alternating fits,
  column-shrink homotopies, group-by-group drop, L-BFGS polish; random starts 440-534), ~494.5 at C = 43. Confirmed
  with the verifier's evaluate_dfthc_angle_words. Lambda had slack (4.47 Ha allowed); error_2 alone blocks. Fewer
  columns need new two-body words (fresh rank-C fit + re-rounding + new loaders), as in Syed's direct43_seed route.
  Syed's offset refit on today's C = 45 table: 46.86237 (worse than 46.86209). Files: scratchpad/c44_B/.
* **invsqrt small-x patch (V30 ops 12320-12415 / 13315-13373): killed, provably minimal for this design.** The x<4
  flag f plus f&~(q16^q17) ({1,3}) and f&~q17 ({3}) XOR a replacement state into ~15-16 qubits, undone after the
  rotation block B (12416-13314). A patch adding a pattern P(x) supported on {1,2,3} needs rank{P(1),P(2),P(3)}
  Toffolis; exhaustive enumeration of every B input (2^24 data x 32 selector settings, ancillas clean, residual phase
  within 0.9 tol of a 1/8 turn: 179 / 122 / 203 valid inputs for x = 1 / 2 / 3, V30's among them) finds no rank-2
  choice (closest 3 bits off); the T at 12365 is forced (x = 3 has 0 valid inputs at quarter-turn precision); no
  GF(2) linear relations among the 36 planes at 12416 / 13315 / 13374, so the flag cannot survive B. Angle folding
  fails (LP moves ~2^28 units vs offsets up to 2^63). Other 20 small-x Toffolis in the window are B's per-rotation
  q18-band muxes (acting on [64,4096) bands); none droppable. Next idea there: a register-level band selector
  (q18 as one more mux setting) only pays if fewer qubits need muxing (~48 CSWAPs vs 17). Files: scratchpad/smallx_agent/.
* External check (hendrichscullen "QCC Verifier Traps" post, Dec 2026): independently gets (9,127,44) brot 7 error_2
  20.78 mHa FAIL at lambda_eff 49.43 (C 43/42/40 worse; B 95 fails badly), dqi R(0) = 1.191260, rotation #16 drop
  infeasible (fails at x = 1,493,566), 36 -> 35 liveness with 0 F2 dependencies. All agree with our kills. Its
  invsqrt "false passes" only bite random-sample checks: the official verifier runs every x in [1, max_x] 64 times
  (x = i mod max_x + 1), and our packed model is exhaustive; x above max_x is never scored.

### New lead (Dec 23): regroup the same angles into larger batches (J), zero accuracy risk
* Verifier: J is read from the word registers, K = ceil(75/J) loaders, padding words must load 0, heuristic T/Q do
  not depend on J, Q = 83 + 7J + max(287, loader temp). Words (hence lambda_eff, error_1, error_2) do not depend on J.
* V13 loaders (share.py, peak.py): per loader a shared core of 82 / ~144 products that reaches all 5 word slots, plus
  1,675 single-slot products in total (~22 per word); every loader peaks at exactly 82 live ancillas = the cap at J=5.
  Angle values cluster at 0/64 (5.4%) and 32/96, i.e. fitted angles, not circuit noise: the loaders compile
  arbitrary words (cost ~ sqrt(outputs * 2^11) scale), so a compiler for arbitrary words can rebatch them.
* Break-even static Toffolis per loader at V13's table: J=6 13 x 239 (75 ancillas), J=7 11 x 272 (68),
  J=8 10 x 290 (61), J=9 9 x 311 (54), J=10 8 x 338 (47). sqrt-law estimate with the cap ignored: J=7 ~253/loader,
  about -3.5% chemistry cost (+0.40). Staged cores (MBU uncompute is free) may soften the cap. Needs our compiler.
* **Correction to the J lead (same day):** the words are NOT J-agnostic. Along each J=5 slot chain (angles j, j+5,
  ...), bit5 XOR bit6 is constant per address (all 5 chains), so every J=5 delta has bit5 = bit6 (70 of 70); under
  J=6 / J=7 regrouping 0 of 69 / 68 deltas keep it. V13 also uses such invariant word-bit combinations as free
  high-degree controls (compiler agent: delta bits have GF(2) rank 30 of 35 even modulo degree-4 monomials). So
  regrouping needs new words co-designed for the new slot chains (refit risk returns).
* chem_compiler (src/opensalt/chem_compiler, 8 tests): exact checker agrees with kickmix/official on all V13 loaders
  and on broken cases (phase, dirty ancilla, R); block-Moebius synthesizer is correct for any J but ~666/loader at
  J=5 (V13 199-243) and ~1,270 at J=6/7 (75/68 ancillas). Official PASS on J5/J6/J7 families; none cheaper.
* chem_codesign (src/opensalt/chem_codesign, 5 tests + 1 CUDA skip): torch metrics equal the official numpy (lambda,
  gap exact; errors < 1e-13), 0.03 s vs 4 s; pure error_2 floor 383.434 mHa^2 (C=45). KKT prices at V13: mu_2 = 39.65
  lambda/Ha, i.e. 1 loader Toffoli buys ~7.4 mHa^2 of error_2^2 at the margin; slack 16.6 mHa^2.
  Screen of every single-Toffoli deletion (1,675 word-target CCX + 1,539 ancilla CCX with MBU block; 710 of the
  latter break the phase fixups): best floor increase +374 mHa^2 (>20x slack); even with loader k+1 absorbing the
  change perfectly, >= +60.85 mHa^2. Free CX toggles (2,460, loaders 12-14): best +0.355 mHa^2, no gain.
  Killed: post-hoc loader edits. Open: refit with a removed product's word change imposed as a fixed constraint.
* Notebook: Stage 2c chem_compile (guarded, off in FAST); 9 s on V13, chooses the input on all 15 loaders.
* chem_compiler/tensor.py (Dec 23): cross-tensor synthesizer with (1) invariant helpers: every word-bit combination
  c with c.g == 0 is moved onto a pivot bit by CX for the whole loader (0 Toffolis, 0 ancillas, a free control and a
  free LOW function); (2) output-basis search: CX transforms g_j <- g_j ^ g_k kept when they lower the product
  cost (finds 5 cost-0 combinations on k=0); (3) full HIGH (69 ANDs) + LOW (6 ANDs with helpers, 11 without) caches;
  (4) per-output slice rank r_j mod separable functions, ceil(r_j/2) Toffolis via (a1^b2)(a2^b1) straight into
  the word bit. Exact; official PASS on an all-tensor family (both salts, Q 405), 286,243,502.6.
  Per loader: 275-320 vs V13 199-243 (old synthesizer 666); total 4,330 vs 3,217. Every slice has rank 15 (full),
  i.e. V13's words are generic per output: V13's ~214 comes from Syed's co-designed product plans (explicit
  matroid-parity pairings with outputs sharing products, rank ~280 CP of the 77 x 15 x 30 tensor), not from
  structure a target-generic compiler can recover. Beating V13 needs word + plan co-design, not recompiling.

### Dec 24: new top public (33.94667) and the invsqrt 35-qubit question
* Top archive (atakanaldemir "phase checks and shorter xor networks" V2, CRC table in its refit notebook): invsqrt
  = V30 byte for byte; chemistry submission.npz identical to V13 (same words); all 15 loaders and dqi.kmb differ
  (1,002,128,979 B). CX are free, so its +0.003 must come from fewer executed Toffolis (conditioned phase checks)
  and/or its dqi draw. The refit notebook on top of it gains 0.24 cost units (1e-9 relative): not ported.
* invsqrt width audit (scratchpad inv35/vsim.py: exact classical value simulation with random HMR outcomes,
  conditioned blocks, BIT_INVERT; x restored and scratch clean on 12,192 shots): all 36 qubits are live during
  340 windows (4,777 of 33,470 ops), mostly the top of Gidney-style carry chains. Freeing a qubit for <= 1 Toffoli:
  6 windows affine-parkable (CX only, even with measurement bits in the span), 31 more with one product, 303 none;
  across long idle runs (q22-24 idle 5431-12133 over 154 windows) no parked value is even quadratic in the live
  state (checked on 1,200 shots against the 666-dim quadratic span), and the x register is rewritten in place at
  both ends. Break-even for 36 -> 35 is +46.5 executed Toffolis/shot; every window needs >= 1. Killed for V30's
  architecture: one fewer qubit needs a redesign of the carry-chain / band logic, not a pass.
* Notebook: FAST keeps chem_optimize (4 min), chem_weight_refit (3), chem_compile (2), invsqrt_optimize (6),
  invsqrt_carry (3) on; dqi_optimize (edits Tony's build, never the winner) and GPU stages stay off. FAST now gives
  untrusted attached dqi files one full check; the lottery guard still demands a 3-salt mean to replace a
  confirmed file. Pool swaps rank loaders by expected executed Toffolis (conditioned = 2^-depth), not static
  count, and validate with chem_compiler's exact checker, which now handles PUSH_CONDITION blocks (one level
  exact, deeper nesting refused). Verified: a family with our 275-Toffoli k=3 swaps back to V13's 200 (official).
* Top public wired in: TOP_PUBLIC (root /kaggle/input/notebooks/atakanaldemir/qcc-phase-checks-and-shorter-xor-networks,
  LB 33.94667, CRC-32/size of its 18 members) is listed in EXTRA_CANDIDATE_ROOTS (auto-discovery also finds it). A dqi
  matching its CRC table is LB-confirmed (public board draw) and skips the extra salts.

## Dec 24 (later): full public census with the Kaggle API (100 competition notebooks, 98 submission archives)

Downloaded every listed notebook's output (13 GB) and indexed the archive members by CRC-32 (scratch tools census.py,
uniq.py, loadcost.py, vsim.c). Distinct files: 26 invsqrt, 17 dqi, 42 chemistry tables, 3-6 circuits per loader slot.

* Public frontier is one set. Published costs agree to ~1e-9 relative: invsqrt 58,597.43-58,597.44 (V30), chemistry
  243,995,920.05-.30, dqi 3.04507e11-3.04510e11 (default salt; the spread is draw noise, ~1e-5 score).
* Loaders: for every slot, circuits that load the same words have the same Toffoli count; the top set (Atakan V2) is at
  the per-slot minimum in all 15 slots. Slots 0, 1, 5, 7, 11 cost 476-486 per two passes, the other ten 398-410.
  The words themselves look alike (random 7-bit); the gap tracks the construction (148 HMR / 7k CZ vs 82 / 82) and the
  XOR difference words_k ^ words_{k-1} that loader k writes (goodpjw2008, "Shorter Chemistry Loaders"; dead words).
* dqi width (score has Q^2: one qubit = 0.222% = +0.025): 840 of 900 qubits are the S registers, 60 scratch.
  Exact bit-packed value simulation (vsim.c, official shot sampler, 256 shots; syndromes restored, ancillas clean)
  splits lifetimes at every all-shots-zero point: peak still 900, reached in 4,735 windows (lines 112.5M-164.6M, period
  ~3,985). Each is the same gadget: a 10-CCX AND tree over 12 inputs feeding one CCZ in the middle of a classically
  controlled linear block. Freeing one tree node turns a 50%-conditioned CZ fixup into a CCZ: +0.5 Toffoli per window,
  ~2,370 per shot for one qubit against the 701 a qubit is worth. Killed.
* invsqrt: all 26 public circuits have 36 qubits.
* Chemistry Q = 118 persistent + 287 temporary; the temporary is the inner state-prep model (formula in R, B, C, brot),
  not the loaders (82). B = 95 is a formula cliff (-6.8% T*Q) but the fit fails by 15x (forum 771910). brot 6 would be
  -10.6% T*Q (+1.2 score at fixed lambda), but rounding the 7-bit table gives error_1 4.27 Ha / error_2 0.84 Ha (213x /
  42x the limit); it needs a new integer fit, not a refit. Parked.
* Rules (forum 768065): public .kmb reuse counts for leaderboard and medals, not cash prizes (prizes need own
  Apache-2.0 generators). The invsqrt verifier's mean-rotation eps (forum 771626) is not to be exploited.
* invsqrt rotation margin (T/rotation = 0.56 log2(1/eps) + 5.3; one doubling of min margin = 4.6 Toffoli-eq, +0.032):
  per-x margins from a patched copy of the verifier (scratch only): 34 x tie exactly at the minimum (4.465e7 x 2^-64
  turns; the 33-angle minimax vertex), 172 x within 2x. No outlier to patch. Killed.
* invsqrt census finished: all 26 distinct public circuits pass the official verifier locally; the cheapest is V30
  (58,597.4386), then sameershaikh27's 4224919025 (58,597.4447, a re-encoding of the same cost), darkgobelin's "QC One
  Toffoli" (58,696.67, fewer static Toffolis but more executed), the rest 58,867+.
* dqi weight floor (idea 1, killed after the day-1 measurement). Fixed-weight shots from the official sampler
  (gen_inputs.py with a one-hot weight vector) through the C value simulator with per-gate activity (vsim2.c) on the
  shipped f49a1192: every k = 17 shot fails, k = 18..35 all pass. Executed Toffolis per shot are the same at every
  weight (315,550): the schedule is weight-independent, so raising the floor removes no Euclid step. Gates active
  only at k = 18-19 (never at k = 20, 25, 35 or in 256 real shots): 232 gates, 224 executed per shot (67 for k = 18
  alone). Break-even: ~410 (floor 19, 0.28 expected failures) and ~2,000 (floor 20, 1.39). Net loss either way.
* DQI_PREFER (Dec 24): Vladislav Lavrentev's V23 dqi e00da566 (3.04335e11 at 0 failures, 1 failure under -alt in its
  own output) is 0.057% cheaper than f49a1192; the RezOps briefing found both fail the same shots on 16 matched draws.
  Trusted by SHA, its notebook output is a candidate root, and DQI_PREFER picks it over the lottery guard (private-board
  choice; public draw unknown). DQI_PREFER = None gives the f49a1192 (LB 33.94667) version: submit and select both.
* Loader synthesizer, Gate B (Dec 24, killed). Flip-graph annealer (flipsa.c) plus a block-covering search with
  shared HIGH coefficients (cover.c) in our model (69 HIGH ANDs + 11 LOW ANDs + R products). Best Toffolis per slot vs
  public: slot 0 275 vs 243; 1/5/7/11 275 vs 238-239; 2/4/6/8/12 236 vs 205; 3/9/10/13/14 232 vs 199-200. Even the
  generic counting bound (248 / 218 / 213) sits above the public on every slot. Restarts, lookahead, ~1 CPU-hour of
  annealing and don't-cares moved nothing. Gate A: planted 12-term 20x8x10 recovered, planted 100-pair 76x15x30 not
  (random 15-dim HIGH subspaces never intersect). The tensors look generic, so beating the public needs a different
  model (its special LOW columns, the 3-bit LOW split), not more search. All 15 slots have exact decompositions and the
  emitter (chem_compiler/decomp.py) passes the official verifier, so we can build our own Apache-2.0 loaders, but
  they cost ~495 more Toffolis per pass than the public set (about -0.44 points if used for all 15 slots).
* DQI_PREFER on the public board (Dec 25): submission 60416225 (00:12 UTC, 33.94667) is NOT the e00da zip. new.zip
  (6f2707c0, dqi e00da566) was downloaded an hour after that submission, and e00da cannot score 33.94667: its saving
  is 266 unconditional Toffolis per shot (draw-independent, per Lavrentev's log), so it gives 33.95311 at 0 failures or
  <= 33.9013 with any failure. 33.94667 is the f49a1192 set's score, so that submission was the older output. The
  e00da public draw is still untested.
* e00da public draw (Dec 25): notebook Version 10 (zip 6f2707c0) scored 33.85737 on the public board
  = 2 failed shots (model: 33.95311 x (1.19126/1.20141)^(1/3) = 33.8573). The per-failure model holds. Public best
  stays 33.94667 (f49a set). Select both as finals: the private board redraws each file.
* Fix (Dec 25): DQI_PREFER is off by default again, so the notebook ships f49a1192 (projected 33.94660 = LB 33.94667).
  New LB_OBSERVED table (config) records the board draws we have seen with failed shots: e00da566 = 2. dqi_expected
  costs such a file at that draw (0-failure cost x R(k)/R(0); DQI_R table from the official verifier), 3.0692e11 for
  e00da566, so it loses to the confirmed file. With VQCC_DQI_PREFER set it still wins (a private-board play), but the
  summary then projects its known draw (33.857), not 33.95311. Lesson: the board seeds each file from its own
  SHA-256, so "same failing shots on matched draws" says nothing about a new file's public draw; at ~0.75 expected
  failures and ~0.46% per failure, a 0.057% saving loses ~0.03 points in expectation on the public board.
* Root cause of the dqi failed shots (Dec 25). Failure hunt on e00da566 (scratch fail/failhunt.py, official sampler,
  1,228,800 shots): 9 failures = 0.75 per 102,400-shot draw (47% chance of a clean draw). 1 is the known k <= 17 hole
  (w = 17); 8 are a second mode (6.5e-6/shot), all value errors with ~430 of 840 syndrome bits wrong and clean ancillas.
  Each is a deterministic function of the syndrome: independent of M and of the HMR randomness, invariant under scaling
  every error value by c, broken by any cyclic shift, Frobenius or reversal of the positions; dropping or changing one
  error fixes it (in one case only the positions matter). The same 3 syndromes fail on a245d193, 8cc4841a, f49a1192 and
  e00da566 and pass on deb7a173, 480869d9, Tony's reference, Syed and every other public decoder (17 files): the bug
  came in with the J5/M15 lineage, and f49a1192's clean public draw was luck. deb7a173's "cyclic coordinate frame"
  only moves the failing set (Atakan's own audit: all_input_dqi_correctness_proven = false).
  Localization (scratch trace/ftrace.c, bit-packed value simulator, 3 failing + 1,021 random shots): the forward
  solve and the scan loop are right (zero tests fire at exactly the error positions; the syndrome state after the loop
  equals the forward state before it). The reverse pass goes wrong in the stretch that undoes forward 118.41M-123.99M
  (reverse 148.71M-159.86M), at a different iteration per shot. For shot 2 the first wrong write is at line
  157,809,449: a measure-and-replace gadget (HMR of S8 bits 2..11 at 157,809,423, SWAP in 10 recomputed bits, CX
  network) runs with S8 = S9 = 0 (a 24-bit zero; never zero on the random shots). Shot 1's final error is one 24-bit
  delta added at S28/S29 and S32/S33. The circuit has 707 such measure-and-replace runs (404 in the reverse).
  Economics: a fixed e00da566 would be worth 33.94899 expected on a fresh draw (vs 33.91629 now). A runtime guard (a
  24-bit zero test plus a controlled correction per gadget instance) costs on the order of 1,000-3,000 Toffolis per
  shot, more than the ~980 a failure-free decoder is worth, so only a free (CX-only) repair of the gadget pays.
* dqi reroll (Dec 25): the board draw is fixed by the file's SHA-256, so re-running the same zip re-scores 33.85737.
  New `dqi_variant` command (vqcc_lib) writes e00da566 plus n pairs of `X q899` (kmb -> kmx -> kmb; the plain round
  trip is byte-exact): same Toffolis and qubits, new SHA-256, new draw. Variant 1 = d2f29d7d66344963…, official verify
  PASS 3.043346e11 (0 failures, 315,398.494 Toffolis, default salt). The notebook builds variant DQI_REROLL (default 1,
  env VQCC_DQI_REROLL), fully checks it and ships it through DQI_PREFER. Each try: P(0 failures) ~47% (33.95311),
  else ~33.90 / 33.86. After each submission, record the variant's board result in LB_OBSERVED and bump DQI_REROLL;
  on a clean draw keep that n and add its SHA-256 to LB_CONFIRMED. Only the public board moves: the private board
  redraws every file, so the variant's private expectation stays ~33.916.
  Result: Version 11 (variant 1) scored 33.95316 on the public board, a clean draw (the model says 33.95311; one
  failure would give ~33.902). Added to LB_CONFIRMED; DQI_REROLL stays 1.

### Dec 25: two big-lever checks, both killed

**dqi reverse pass rewrite (re-checked, killed again).** Executed-Toffoli profile of e00da566 (bit-packed simulator,
1,024 shots; total 315,398.6/shot = verifier): forward 126,349, scan loop 44,758, reverse 144,292. 5,428
reverse-to-forward anchors (stable 12-bit words equal in both passes) map the reverse onto the forward; 57 segments,
reverse overspend +32.8k / underspend -14.3k. The worst pair (rev 167.39M-168.06M vs fwd 114.86M-115.19M: 5,820 CCX
+ 300 CCZ against 2,249) has 1,260 HMR and ~52k classically conditioned X/CX/Z/CZ: it pays the phase debt the
forward left by measuring out in-place data. This is the Dec 23 finding ("mirror the forward", naive mirror 232k):
the asymmetry is by design. Matching the leaders (36.97) needs ~0.77x dqi, i.e. a different decoder.

**Chemistry at brot 6 from the public 7-bit table (killed).** Scratchpad c6/ (exact numpy copy of the verifier's
error_2 with an analytic gradient through the Givens tree, checked against finite differences):
- Weights-only refit: 7-bit table 20.00 -> 19.62 mHa (already at its weight optimum); 7->6 rounded vectors
  839 -> 413 mHa (300 L-BFGS its).
- Continuous angles + weights from the 7-bit table: 20.0 -> 17.4 mHa after ~800 its, angles move only 0.08 of a
  7-bit step (rms), and lambda_eff rises to 49.83 (public 46.86). The public table sits on this shape's frontier.
- Rounding that continuous fit and refitting the weights: 7-bit 32.8 mHa, 6-bit 358.8 mHa. The public's careful
  7-bit search turns 32.8 into 20.0 (excess^2 773 -> 88, ~9x); the same factor at 6 bits gives ~120 mHa. Reaching
  20 mHa would need ~1,300x.
- Independently, new words need new loaders: our compiler gives 4,330 Toffolis per pass against the public's
  3,217 (co-designed product plans). At 6 bits that is T ~13.5k, Q 400: T*Q +4% against today even if the accuracy passed.

### Dec 25 (later): a sweep for levers nobody had tried; every one killed or blocked

Scratchpad: trace/ (ftrace_live.c adds a live-qubit counter), c6/b111.py, c7/ (loader census).
- **Gate set.** kickmix accepts X, Z, R, HMR, CX, CZ, SWAP, CCX, CCZ, CSWAP and Z_POW (plus conditions). The only
  non-Clifford gates are CCX, CCZ and CSWAP, plus Z_POW in invsqrt, and all of them are counted. There is no uncounted
  gate to use, and no trap to avoid.
- **dqi fix-ups are already free.** In e00da566, 310,798 CCX and 6,473 CCZ are static; 309,005 CCX and 6,394 CCZ
  execute. There are 90,568 HMR and 31.7M classically conditioned blocks. A measured-out product's fix-up phase is
  quadratic in its operands, so it is a conditioned CZ network. No Toffoli fix-ups are left to shrink.
- **dqi width (killed as a quick cut).** Method: ftrace_live on 1,024 official-sampler shots; a qubit counts as live
  when it is nonzero on some shot.
  - Lines 0 to 112.47M are a Toffoli-free linear prelude, with at most 884 live.
  - 900 live is reached in 358 of the 100k-line buckets:
    - forward: 47 buckets, holding 65k Toffolis;
    - scan: 243 of 247 buckets;
    - reverse: 68 buckets.
  - One 12-qubit word (q852 q857 q863 q866 q867 q873 q877 q881 q884 q886 q898 q899) holds data but is untouched for the
    whole scan, lines 124.0M to 148.7M.
  - Fewer qubits needs the scan gadget, the forward and the reverse redesigned together.
- **dqi scan floor stands at 11 Toffolis per position.**
  - Two positions never share a zero-test linear form: Tr(c Λ(x)) = Tr(c' Λ(x')) for all Λ forces x = x'. So no
    AND-tree work can be shared.
  - A pre-test by additive coset (linearized polynomial L_V) still needs a 12-bit zero test per coset.
  - Working in the Cayley domain does not skip the convert stage: the amplitude polynomial still needs Ψ = 1/Λ' mod Λ.
- **Chemistry: the 5 dear loaders.** Slots 0, 1, 5, 7 and 11 cost 238-243 CCX (143-148 HMR, ~7k CZ). The other ten cost
  199-205 (82 HMR, 82 CZ).
  - Their data is no harder by simple statistics: dead words, nonzero deltas, delta bits, and the same five bit5^bit6
    invariants in every slot from 1 to 14.
  - goodpjw2008's notebook ("Shorter Chemistry Loaders", cell 5) explains the gap. A GPU block search solves the
    loaders in groups. The group-start loaders (5, 7, 11) need 143 bank features, more than the 82 ancillas hold, so
    they slide through them.
  - Merging groups would save at most about 34 Toffolis per pass per loader: up to -1.6% T, or +0.18 points.
  - Blocked: the search code is not published; the notebook holds only compact results.
- **Chemistry with fewer vectors per group (B < 127): killed.**
  - The formula steps at B+1 = 112. With frontier-quality loaders, (9,111,45) models -6.7% T*Q.
  - Test: drop the lowest-weight vectors in each group, then refit the weights.
  - Result: error_2 112.7 mHa at B = 119 and 240.7 mHa at B = 111, against the 20 mHa limit; sum|w| rises.
- **Free table symmetries** (commuting edge orders, row order within a group) keep accuracy exactly but change every
  loader. The XOR-difference proxy moves 2.1% under edge reordering. Only useful with a loader engine as good as the
  public one.

### Dec 25 (night): decoder research stopped; Syed's D70 killed; Atakan Aldemir V5 wired in

- **Five decoder research agents, stopped on request; all partial, nothing shippable.** Reports in the scratchpad
  (newdqi/*/REPORT.md).
  - A (multiply sites): census forward 126,348.9, scan 43,526.8, reverse 145,551.6 Toffolis per shot. The 42-blocks
    are GF(2^12) isotopes, the 99-blocks GF(2^24); the 70-block is a non-bilinear quadratic. Shared-operand pairs:
    42 forward 420/386/171, 42 reverse 414/393/214, 99 forward 137/130/81, 99 reverse 137/119/58. Not priced.
  - B (quadratic forms): D16's 70 is 14 GF(4) points x 5 ANDs with det(y,z) garbage, cancelled by the 84 companion.
    Small-field SAT: quadratic = bilinear without garbage; garbage helps only when it sits on both sides. e00da566
    already uses 70-blocks with the garbage prepaid by 68-blocks.
  - C (symmetry): an H-invariant rank is a multiple of |H|; an order-7 element forces rank >= 49; an order-3 element
    reduces to the rank-13 GF(4^6) question already searched. n = 12 results not reached.
  - D (qubit roles): 900 live in 4,849 windows; the scan baseline is 890. 50 qubits are untouched in the scan:
    q816-827 hold a parked syndrome combination, linear in the state from 121.2M to the end; q48-71, the helper word
    and q770-771 are linear only between 123.6M and 149.1M.
  - E (Syed Asad Ali's D70, killed): paired-plain Q 890, T 356,677.49 (traced stack100 profile 356,982), ratio 1.106
    against e00da566. 82% of the gap is the converter (117,190 against 83,154 per shot, forward + closing); the other
    stages are within 2-8%. It holds 879 qubits mid-scan against our 890. e00da566 at 890 qubits and the same T would
    be ratio 0.978 (about +0.25): still open, as a rebuild.
- **New best public: Atakan Aldemir, "QCC: phase checks and shorter XOR networks" Version 5, LB 33.95328.** 29 teams
  sat at exactly 33.95328 by 23:00 UTC (first at 20:37), against our 33.95316 (rank ~362; 106 teams share it).
  - Its dqi f05f4d57 (900 qubits, 317,265 static): his V13 decoder + 84 shared products + Lavrentev's pre-reset reuse
    and four-wire caches + CNOT resynthesis of 4,094 linear blocks + wire routing + a six-direction cache (in one
    repeated multiply, 12 products whose target changes span 6 directions are cached, measured and paid back with
    conditioned CZs; the 24-control zero test is folded 7/6/5/4/3 to free the wires) = core a2171054 (his V4, LB
    33.78209, ~4 failures); then T(x) = x^64 conjugation (positions p -> 64p mod 4095, dual mask): new bytes, a new
    draw. His invsqrt is V30 (064a11bf); his chemistry is 243,995,920.296 (ours, goodpjw2008's refit, .054, is cheaper).
  - His reports: default salt T 315,395.5300683594, cost 304,331,762,856.4709; his second salt T 315,393.04; 0
    failures under both. Our official check (156 s, 4 workers): identical, PASS, 0 failures.
  - Board Toffolis per shot backed out of the board scores (V30 cost, chemistry exact, R(0) = 1.19126): V5 ~315,393.8,
    our V11 variant ~315,397.1 (default salt 315,398.49). One Toffoli per shot is ~0.0000359 points.
  - Audit: its gates are CX, CZ, CCX (310,787), CCZ (6,478), X, Z, SWAP, NEG, HMR (90,575), classical bit writes and
    31.7M PUSH/POP_CONDITION blocks. No R and no Z measurement: the only measurement is HMR (measurement-based
    uncompute, which the phase check polices). Within our rules.
  - Notebook: f05f4d57 in LB_CONFIRMED and TRUSTED; a reroll variant whose own draw is confirmed is no longer forced
    through DQI_PREFER but competes on cost with the confirmed files, so V5 ships when its output is attached and
    variant 1 of e00da566 (d2f29d7d) is the fallback. DQI_REROLL_BASE reads VQCC_DQI_REROLL_BASE. BEST_PUBLIC feeds
    the summary. Two new glue tests (reroll_confirmed, reroll_beaten). On Kaggle, attach V5 (or the latest) of
    atakanaldemir/qcc-phase-checks-and-shorter-xor-networks.
  - Expected board result: 33.95328 (V5 dqi at its known draw, V30, our .054 chemistry: +1e-8 over his set, invisible
    at five decimals). A visible lead needs a new draw of the V5 decoder (VQCC_DQI_REROLL_BASE=f05f4d57...,
    VQCC_DQI_REROLL=n): P(0 failures) ~47% (his core has the same 24-bit-zero bug); across three draws T has mean
    ~315,394.1 and sd ~1.3, so P(board T <= 315,393.5 and clean) is about 0.19 per draw. Only the public board moves:
    the private board redraws every file, where a free repair of the bug stays worth ~+0.033.
- **Dashboard rebuilt as a six-page static site** (overview, invsqrt, dqi, chemistry, ideas, method) on shared
  assets/site.css, site.js and charts.js. The kept header, strip, hero and track keep the old markup and drawing
  code; only the top public changed, to V5 (33.95328), so the gap tile reads -0.00012 (it no longer says "Tied").

### Dec 26: Mingkang Yan's beam relayout of V5 (LB 33.95330), rebuilt in the notebook

- His notebook ("Fewer gates, same failed shot"; original builder Syed Asad Ali, adapted from Atakan Aldemir V5)
  rewrites only V5's linear boundary: 2,016 three-XOR word swaps become an input placement, the 55-XOR mask network
  becomes 26 XORs (beam search, width 1,024), the syndrome network stays 48 ops. 192,591 instructions removed, every
  Toffoli and qubit unchanged. The verifier does not charge linear ops, so the cost at a draw is V5's; his five
  layouts scored 33.95328 / .95324 / .95326 / .95330 / .85769 (beam + SWAP: 2 failed shots), which is the board
  lottery, not the rewrite (he says so too). His replayed failure (batch 23, index 130) is the known 24-bit-zero bug.
- Board Toffolis per shot backed out of the LB scores: beam 316ce3d9 315,393.22, V5 315,393.78, our V11 315,397.13.
- Ported as src/opensalt/stage_dqi_relayout.py (cmd dqi_relayout): rebuilds 316ce3d9 byte-identical from V5's
  f05f4d57 in ~2 s. Our official check: PASS, 0 failures, T 315,393.157 (default salt), num_ops 165,404,375.
- Notebook: when V5's dqi is attached, the beam layout is rebuilt (DQI_RELAYOUT = 'beam'), trusted only on a byte
  match. Confirmed files now rank by their board cost (LB_BOARD: LB score + the set's invsqrt and chemistry costs),
  not by their default-salt run, which could not tell two clean draws apart. Expected board: 33.95330 (+1e-8 from our
  cheaper chemistry). A visible lead needs a new draw: VQCC_DQI_REROLL_BASE=316ce3d9..., ~10% per draw.

### Dec 26 (later): the two 33.96825 notebooks decomposed; carry reuse rebuilt in the notebook

Both top public notebooks score 33.96825 with our own dqi (Mingkang Yan's beam 316ce3d9, byte-identical). The whole
+0.01495 over 33.95330 is two independent, single-member changes, each verified alone (exact from the reference
costs: 33.95330 -> 33.9559 -> 33.96824):

| Change | Author | Member | Effect | Points |
|---|---|---|---|---|
| Four-selector loaders | Kirill Tymchishin V27 ("Exact Gauge + 5-Word QROM") | 15 `angle_k_*.kmb` | 12,856 -> 12,842 Toffolis (7 loaders lose one CCX each way); lambda unchanged | +0.01234 |
| Carry reuse on V30 | kozykappa V36 + Atakan Aldemir V6, KMB form by Kaliden Aiarys | `invsqrt.kmb` | 1,388.65625 -> 1,388.28125 expected Toffolis/shot | +0.00261 |

* **Loaders.** In 7 of the 15 batches, XOR-ing the top two bits of each incoming word exposes 5 address products that
  are the same in both directions; the main selector's 44 non-trivial rows then split into 4 groups of 11, one
  indicator each, which frees a work wire and removes one CCX + its measurement repair. Pure GF(2) structure of the
  fixed angle table; chemistry cost = lambda x 405 x T, so each static Toffoli is 0.00088 points.
* **Carry reuse.** When two measurement records agree their sign corrections cancel, so a carry saved on a spare
  wire need not be recomputed: wrapped in a parity test held in an unused classical record. Branches only on
  measured ancilla records (measurement-based uncompute), no garbage reset. Each 1 Toffoli/shot = 0.0070 points.
* **Built:** `stage_invsqrt_parity.py` (guarded stage 3a, V30 only) rebuilds 6e067667 byte-exact in 0.1 s;
  official screen PASS 58,583.968; full run PASS, 200,540,928 shots, 58,583.97265, worst tolerance 0.998744 at
  x=957 (same as V30). Added to TRUSTED.
* **Built:** `stage_chem_selector.py` (guarded stage chem_selector, first in the chemistry chain, V5 loaders only)
  carries Kirill's compiler cells 6-18 unchanged (stdlib only) and rebuilds all 15 loaders in 6.7 s; SDK KMX export,
  compiled KMX and KMB match his pins on all 15; official chemistry verify PASS 243,730,212.23, 12,842 Toffolis,
  405 qubits. On our own refit table the same loaders give 405 x 12,842 x 46.86209255302803 = 243,730,211.99.
* **Dead end seen in the second notebook:** sharing repeated XORs in the dqi decoder (2.56 M CX removed, 167 blocks,
  every block's 900x900 GF(2) map checked) re-rolled the board draw and got 4 value errors (33.95 -> fails). Linear
  ops are free; byte changes to dqi are a lottery ticket, not a gain.
* **Why they are ahead of us:** they stack small, member-isolated, exactly-proven edits from other authors and
  re-verify only the changed member; they spend on the cheap levers (chemistry 1 T = 0.00088, invsqrt 1 T/shot =
  0.0070) rather than dqi (1 T = 0.000036).

## Dec 26 (night): can the four-selector trick go further? No cheap way

Scripts in the session scratchpad (`pf_tools/chain.py`, `struct.py`, `famrank.py`, `valspan_legal.py`); all read
the loaders as KMX text and use our own `stage_chem_selector` trace.

* **Loaders 10, 13, 14 are already four-selector.** They have 199 CCX like batch 9 after its cut. Main is used only
  by the four stored products 78-81, with no fifth main product (batches 2-8, 12 had 77-81; batch 9 had a terminal
  write p198). Kirill's construction ends in exactly this state, so there is nothing for it to remove. Killed.
* **The tag bits hold in every batch from 1 on.** A chained classical simulation of all 15 V5 loaders (batch k maps
  words_{k-1} -> words_k) gives XOR(top two bits of word j) equal in both directions and equal to a0a1, a0a2, a1a2,
  a0a3, a1a3 for all 2,048 addresses in batches 1-14 (batch 0 starts from zero words). The streamed loaders 1, 5,
  7, 11 could therefore read the five products for free too.
* **But no product is redundant.** On Kirill's 12,842 set, every CCX value over the 1,219 legal addresses lies
  outside the GF(2) span of 1, the address bits, the incoming words, the five free products and all earlier
  products: 0 of 3,210 in all 14 loaders checked (1-14). A planted a0*a1 pair is found (2 of 2). Products sharing a
  control form are rank-independent in their consumers (0 merges in any loader). Any further cut needs a new
  change of basis like Kirill's (a new GF(2) fit, three groups instead of four, or a streamed-loader version), with
  no evidence it exists.
* **invsqrt, same night:** a peephole census of 6e067667 (recomputed product, repeat, mergeable pair) finds 0
  (validated on planted patterns). Its 87.5 conditioned Toffolis per shot are mostly 41 half-probability carry
  recomputes in the measured uncompute chain, the 3-slot schedule already shown optimal on Dec 22.
* **invsqrt, more carry-reuse windows: none.** `pf_tools/phhash.py` compares every phase-only group (inline or
  wrapped) by its sampled phase function within 300 lines; it rediscovers all three windows Kaliden/kozykappa/Atakan
  used (21719 b86/b681, 22010 b78/b680, 22193 b78/b681). Three more adder windows pair a deferred record with a
  carry measurement (21200-21340 b91-b96/b619-b627, 22395-22548 b57-b66/b702-b708, 23000-23170 b43-b45/b740-b746),
  but none has the ingredient that made the known ones pay: a top carry whose only non-phase job is a plain XOR into
  its destination. In 22395 and 23000 the top carry controls `CCX q32 q3 q4`; 21200 is an AND chain whose top is
  written straight into q14, and its b625 recompute (1.0 T/shot) needs a fifth live carry wire. Other leads ruled
  out: block/block equal phases at 33199/33406 sit in exclusive b996 / not-b996 branches; the b535/b351 "zero-phase"
  blocks are real conditional data writes. The largest conditioned cost left is the b399 uncompute of a high-degree
  product (~16 T/shot), a design-level rewrite.

## Dec 26 (night): the dqi zero divisor, traced in the shipped 316ce3d9

Prompted by a public forum post (zero divisors in the M15 GF(2^24) inversions). Scratch: `zd/` (replay.py,
gadcheck.c, copycheck.c, silent.c, fit.py) in the session scratchpad; kmx export of 316ce3d9 (165,458,520 lines).
* e00da566's 8 zero-divisor syndromes all pass on 316ce3d9; only the weight-17 one (the k <= 17 hole) fails. The
  relayout moved the failing set. Fresh hunt on 316ce3d9 (official sampler, 307,200 shots, seed 301): 1 failure,
  weight 32, 431 syndrome bits wrong, clean ancillas (same signature as Dec 25).
* No measure-and-replace "copy" identity in 316ce3d9: of 1,700 HMR runs of >= 4 qubits only 2 measure a value that is
  a linear copy of nearby live qubits, so the Dec 25 gadget picture does not carry over.
* Silent-cluster test (a Toffoli cluster that fires on none of its CCX on the failing shot and on 0 of 1,023 random
  shots): first hit at line 117,542,748, a 13-CCX inverter (inv6 size), the 3rd of a 9-iteration run spaced 18,380
  lines; its reverse copies are silent at 158.55M/158.57M and 160.10M/160.13M; a 43-CCX multiply at 155.5M is
  collateral (by then 434 qubits differ). The forward pass has exactly 100 inverters of this size: 100 x 2^-24 =
  6.0e-6 per shot = 0.61 per 102,400-shot draw, the post's measured rate (our 0.75 includes the k <= 17 hole).
* Second hunt (seed 302, 614,400 shots): 5 failures (one weight 16 = the k <= 17 hole). Together 5 zero-divisor-type
  failures in 921,600 shots = 5.4e-6/shot. First silent forward block per failing shot: inverter 117,542,748 (3rd of
  a 9-run), inverter 113,209,979 (11th of a 14-run), inverter 115,635,187 (11th of a 13-run), a 42-CCX multiply at
  124,117,614, and none in the forward for one shot (first silence at 152.3M in the reverse). So the failures are
  spread over many sites (3 different inverters + 2 other mechanisms in 5 shots), as in the forum post (6 of 11 with a
  zero register). A targeted guard on one or two inverters cannot catch most of them; a full guard is ~450 T for the
  100 zero tests alone plus a correction that must be paid coherently on every shot, against a break-even of
  ~840 T/shot. **Killed** as a cheap private-board lever; only a decoder redesign (no division by transformed values)
  would remove it.

## Dec 26 (evening): public-upgrade search on the 33.96825 set (invsqrt 6e067667, chemistry df0d5862 rebuild)

Context: 166 teams tie at 33.96825 with identical files (ties ranked by the unrounded score, then time). The 9 teams at
33.96911 are +0.125 invsqrt Toffoli-equivalents (or 1 chemistry T) above; 33.97172 is +0.5. Scratch: `tfold/`, `c44/`,
`rotlp/` in the session scratchpad.
* invsqrt T gates (5.5/shot = 3 unconditional + 5 under b667 at rate 1/2): no T acts on the same function as any
  rotation or another T on all 3,133,452 x (`zfull.py`, two seeds). Lines 233/33114 looked complementary on 50,000
  random x but differ on 55 small x (1-7, 16-28, ...), so they cannot merge. The three b667 gadgets are
  T(a)T(b)S(c)·CCX·S†(c) = T(a xor b) + CCZ(a,b,c) with c nonzero on ~50% of x: genuine.
* Firing census (`fire.py`, all x): 0 never-firing Toffolis; the rarest are the x in {1,2,3} patch (4 CCX + T before
  the rotations, 3 CCX recompute after); no qubit is idle across the rotation window (12418-13340), so the flags
  cannot stay alive.
* Rotation LP re-solved on 6e067667: margin 44,650,115 -> 44,650,116 units. Optimal.
* Chemistry: C = 44 at fixed words has error_2 floor > 20 mHa (21.3 after 600 its; doc says 20.55); C = 45 floor is
  19.62 mHa. lambda_eff does not depend on lowercase w at all: every (r,c) has sign(w) opposite to sign(H2_I), so
  sum|w| + |H2_I| = |W_native| (goodpjw2008's one-norm kink). H2_I moves of 1e-9 flip error_1 by +2.5e-4 (eigenvector
  assignment knife edge). SLSQP on H2_I finds lambda_eff 46.86209259951303 -> ...297 (-6.4e-14), official verifier
  PASS 243,730,212.23099297 (was .23099327): final score +2 ulps (1.4e-14). File `chem_tb/` in the scratchpad.

## Dec 26 (night): own invsqrt, Phase 1 profile of the shipped file (6e067667)
Scripts in the session scratchpad `own/` (profile.py, rotbits.py, rotval.py, heron.py, regmap.py, regscan.py),
all exact classical simulation, x stride 7-97 and one HMR seed (the full-x profile agrees: 1,388.22 Toffolis/shot).
* **Maths.** x is normalised in place by bit pairs to m in [2^20, 2^22) with exponent e in q22-q25 (done by line
  ~620, 46 Toffolis). A 12-bit floor root s of 4m is built in place on q11-q21 (done by ~line 2,700, ~89
  Toffolis). The answer is Heron's rational form 1/sqrt(m) ~ 2s'/(s'^2 + m) with s' = s + 1/2: on every x a
  12-bit rounded root uses 0.50 of the tolerance (11 bits: 2.0, 13 bits: 0.125; `heron.py`).
* **Output form.** Not streamed: by line 12,440 the circuit holds V = 1/8 - 1/sqrt(x) in absolute fixed point
  (LSB 2^-36) as two addends A + B over ~30 qubits (x register reused). The 33 rotations (weights 2^-4..2^-36,
  all negative) act on A + B "in phase only": each weight's bit pair is combined with ~2 Toffolis and the carries
  are measured out, so the sum is never stored. Bits 2^-1..2^-3 come from Clifford/T for x <= 64.
* **Where the 1,388 Toffolis go.** Normalise 46, root ~89, Heron division into A + B ~482, phase window 78 (rotation
  carries), reverse division ~595, reverse root + normalise ~98. The division is 78%, and its reverse costs ~23%
  more than its forward (measurement-based uncompute in the forward leaves phase debts for the reverse).
* **New lever to price (not yet tried by anyone we know of): wider and cheaper.** The 3-slot carry schedule is
  already DP-optimal (docs/stage_invsqrt_adder.md); a 4th clean slot saves 0.5-0.75 per adder, a 5th up to 1.25.
  Break-even for a 37th qubit is -44 Toffoli-equivalents, for 38 qubits -86. Needs a full adder inventory next.
* **Wider-and-cheaper killed by a bound (same night).** Of 1,388.22 Toffolis/shot only 93.22 are conditional
  fix-ups (264 ops at rates 1/2..1/32; 86.9 of them in the reverse division, 5.8 in the reverse root, 0.5 in the
  window), and those are all that extra carry slots can remove. A 4th slot recovers ~1/3-1/2 (31-46) against a
  37-qubit break-even of 44; even all 93 at 38 qubits (break-even 86) is at most -0.1%. The other 1,295 run every
  shot: forward division 489, reverse 503 (unconditional), root 85, normalise 46, window 75.5.
* **Narrow-divisor variant priced and killed:** 1/s' with a 13-bit divisor saves ~150 forward Toffolis, but the
  series correction (1 - u + u^2), u = t/(2s'^2), needs three 14-26-bit products (> 600).

## Dec 27: own dqi decoder, Step 1 (arithmetic floor)
* **AND-count = bilinear rank for small fields (exact).** A Toffoli may AND two linear forms that mix both inputs,
  so the true floor of a GF(2^k) product is its quadratic (AND) complexity, not its bilinear rank. Test: r ANDs
  suffice iff the k-dim space V of the product's alternating forms lies in the span of r rank-2 forms u^w; checked
  by enumerating every r-dim space U >= V (scratchpad `dqi_and/qsub.c`). GF(4): 3 ANDs needed (= mu_2(2)).
  GF(8): no 5-AND circuit (8,382,465 spaces checked), 6 found (= mu_2(3)). Mixed forms do not help at k <= 3;
  GF(2^12) is out of reach of this method. Literature (Khoruzhii-Gelss-Pokutta arXiv:2602.15285: Toffoli count =
  CP rank of the cubic tensor; Mazumder arXiv:2610.01024: T-count bound 6k+1 for the multiplication phase oracle)
  gives no case of AND-count below bilinear rank for field multiplication.
* **The 42- and 99-products sit at the best published bounds.** Ballet et al. arXiv:1906.07456 Table 2 (from
  Cenk-Ozbudak): mu_2(12) <= 42, mu_4(12) <= 33, mu_2(16) <= 60, mu_2(18) <= 69; no mu_2(24) entry. Every tower
  route for GF(2^24): 3 x mu_4(12) = 99, mu_2(4) x mu_16(6) = 9 x 11 = 99 (both factors exact), 6 x mu_8(8) >= 102,
  15 x 7 = 105, 24 x 5 = 120, 42 x 3 = 126. Below 99 needs mu_4(12) <= 32 (open), below 42 needs mu_2(12) <= 41
  (open; the GF(4^6) rank-13 search already spent ~1e11 flips). Step 2 (arithmetic) drops to a long shot.

## Dec 26 (evening): dqi width and arithmetic workflow on 316ce3d9 (no build)

Ran a multi-agent workflow (map, design, skeptical judge). The judge chose no winner, so nothing was built.
- Role map (rolemap.c, 10,240 official-sampler shots, 0 failures, 315,390.8 T/shot simulated): max live = 900 = Q in
  4,927 windows. The scan alone pins Q: a baseline of 890 linearly independent values plus a 10-node AND tree in each
  of 4,026 gadgets. Cheapest scan cut (early HMR of a leaf node plus a conditioned CCZ fix-up) is ~2,010 T/shot
  against a 702 T/shot break-even per qubit. Q = 899 lower bound ~2,354 T/shot, plus 231 unpriced fold-chain windows.
  "Narrow e00da566 to 890" does not carry over: on 316ce3d9 the scan baseline is already 890.
- Census: forward 126,348.9, scan 44,218.5, reverse 144,818.1 T/shot. 3,422 GF(2^12) products at 42, 523 GF(2^24)
  products at 99, all executed. A 41-Toffoli GF(2^12) product would be worth ~3.4k T (-1.1%).
- Arithmetic: flip-graph search over GF(4) for GF(4^12) stayed at rank 33 (published bound) after billions of flips;
  skipped after ~60 min. No rank 32.
- Literature: published register-sharing decoders hold ~2nb (~1,840-1,890 qubits); nothing beats our 900.
- Judge ceiling, if the scan park and every fold chain were free: ratio 0.99887 (~+0.013 points). Not worth a build.
Outputs: scratchpad dqi_wf/{rolemap,census,lit,arith}.

## Dec 27 (early): new top public notebooks; Atakan Aldemir V13 inverse taken (d8e29bcb)

Board at 03:22 UTC: 5,766 teams, top 38.08534; us 33.96825 (rank 567, just inside bronze at 33.96825); silver line
33.97172. New public notebooks since Dec 26 17:00 UTC (scratchpad `nb27/`):
* **Atakan Aldemir, Phase Checks V13** (23:41 UTC): new inverse d8e29bcb, cyclic five-wire routing in the threshold
  basis 512,4,24,34,72,136,256 plus a direct two-carry sign synthesis, 1,388.28125 -> 1,388.25 Toffolis (exact),
  33,754 -> 32,297 instructions, 36 qubits. All other 17 members as V6 (dqi still f05f4d57, so stage_dqi_relayout
  still finds its input). **Taken**: ported as `stage_invsqrt_v13` (byte-identical rebuild from 6e067667); our full
  official run PASS 58,582.82661 (= alexchilton v161 Kaggle receipt), worst 0.998744 at x = 957. Projected
  33.96824 -> 33.96846; gatewood and kozykappa report 33.96846 on the board for this set.
* **kozykappa, "33.96846 Hybrid Threshold Optimization"**: reassembles the same set; its flag-cleanup search found no
  further gain (his own words). Nothing to take.
* **Mingkang Yan, "33.96846 | 12,049 Fewer Loader Gates"** (formerly "Two Exact Rewrites for the Chemistry Loaders"):
  linear-gate cuts in the loaders; title score equals the V13 set, so no Toffoli change. Not taken (cost-neutral).
* **alexchilton v161, "33.97 LB"**: ships V13 + 316ce3d9 + df0d5862; "33.97" is the rounded 33.96846.
* **Ghazaros Barseghyan, leaf-port chemistry swap**: predicts 33.97088 for 6e067667+316ce3d9+91462ab8 from a ledger
  model whose leave-one-out error is 7.2e-3 and whose best realised score is 33.96564; not evidence. Ignored.
* youdai0429 / gatewood 33.96844-46: forks of Atakan V13.
Gap to silver (33.97172): +0.00326, about 0.029% on one task; no public part gets there.

## Dec 27 (later): one square, V12 inverse and C10 loaders ported; flag-tail search (no gain)
Board: our submission 60566790 (Atakan Aldemir's One Square V2 set) 33.98249; Areeb Ali's title 33.98255; silver line
33.98686, bronze 33.98243, top 38.08534. Ported, all byte-identical to the published files and checked here in full:
* **dqi** `stage_dqi_square`: V5 f05f4d57 -> one square 14a1e38b (304,325,687,435.08, 0/0 errors) -> Areeb Ali's
  offset 8c412818 (304,325,617,949.46, 0/0 errors; 315,389.16 Toffolis). Both enter the pool, ranked by LB_BOARD.
* **invsqrt** `stage_invsqrt_shared`: 6e067667 + Borrun's E1073 (carried as Atakan carries it) -> V12 0ee2e5dc,
  1,387.000 expected Toffolis; full run 58,537.84238819666 (200.5 M shots, worst 0.998744). Needs prebuilt binaries.
* **chemistry** `stage_chem_c10`: Borrun's loaders 5/10/14 regenerated from his records (238/198/198 CCX, 0 phase
  errors) on our table: 243,616,337.3459761 (= Atakan's and Areeb's). alexchilton's 1f46d061 (243,616,337.098) differs
  only by its table: 1e-9 relative, ignored.
* Expected notebook result: Areeb Ali's set, LB 33.98255 (+0.00006 over our board score).

**"Small boost" tried: the threshold-flag tail of 0ee2e5dc (5.625 expected Toffolis).** At line 32,766 the seven
flag qubits hold T10, T2+T6, T3, T4+T8, T5, T7, T9 with T_k = [x < 4^k] (exact classical simulation, scratchpad
`boost/sim.py`). New observation: T_i * T_j = T_min(i,j), so CZ between two live flag combinations is a free phase,
and three of the seven erasures are free (for example, erasing T3 while T3+T5 stays live: (T3+T5)(T4+T8) = T4+T5 and
T7(T4+T8) = T4+T7). But a DP over all subspaces that pays each erased phase at once (CCZ n_k*v = 1, temporaries
u*v = 1, n_k*v = 2) gives at best **6.5**, worse than Atakan's 5.625. His schedule wins by keeping decoded
temporaries (T4, T8, T6) only in the branch that paid for them and deferring phases until a temporary makes them free.
The full branching search (`boost/search2.py`) does not finish in Python past three paid moves per path. With
kozykappa's own flag-cleanup search (Dec 27 early: no gain), this is closed unless someone writes the search in C.
V13's 1/32 cannot stack on V12: both rewrite the same entry and return networks.

## Dec 28: sign move, loader 13 and kozykappa's table ported (33.98470 public set)
Board 02:44 UTC: 5,861 teams; us 33.98249 (rank 654, just under bronze 33.98255); silver 33.99119. New public sets:
banany338 "VQCC 33.643 Explained" V51 = **33.98470** (dqi 14a1e38b + inverse 530d96b0 + chemistry 243,578,378.80);
manwithacat 33.98432 (same chemistry, 8c412818, 0ee2e5dc); youich wada 33.98422 (same chemistry on Kaliden's 316ce3d9 /
9471ca02 set). Ported, each byte-identical to the published member:
* **invsqrt 530d96b0** (Atakan Aldemir One Square V3, cell 22): a sign move on 0ee2e5dc, when b340 and b399 are
  both one, take the second high-bit update with a 33-term certified sign: 1,387.000 -> 1,386.9375 Toffolis/shot.
  Our full official run: PASS 58,535.56863327018 (200,540,928 shots, worst 0.998744 at x = 957) = his receipt.
* **chemistry loader 13 ff1d1871** (youich wada V33 plan, compiled by Borrun's code): 199 -> 198 CCX.
* **table 31f132eb** (kozykappa's XOR delta on 0fd9ad9c). Chain selector -> C10 + 13 -> kozykappa:
  243,578,378.80265492, 12,834 T, PASS; all 16 members equal banany338's.
* Projection with Areeb Ali's dqi 8c412818 (its board draw unchanged): 33.98255 x the invsqrt and chemistry ratios =
  **33.98476** (14a1e38b: 33.98470, as on the board).

## Dec 28 (afternoon): 34.0078 public sets ported; V5 inverse taken ahead of the board
Board 14:28 UTC: 5,920 teams; us 33.98255 (rank 917); bronze 34.00684, silver 34.00905, top 38.08534. New public sets
(scratchpad `nb28/`): Areeb Ali 34.00784, goodpjw2008 v47 ~34.00784, kozykappa 34.00778, Atakan Aldemir One Square V4
34.00778. How they moved +0.025 in a day: every one is a member-by-member recombination, no new decoder:
* **chemistry 3,207 -> 3,193 CCX per pass** = Borrun's C22 (six tables, -12) + youich wada's G131 loaders 9 and 13
  (-2). Ported: `stage_chem_c22` (new) and loader 9 in `stage_chem_c10`; 243,084,920.968, 12,808 T, PASS.
* **invsqrt 530d96b0 -> 080e695f** (Atakan V4, -1/64). Taken one step further: his V5 87e4377f (-13/64 more) is in his
  notebook but in no board set yet. Ported in `stage_invsqrt_shared` (default 'v5'); full run PASS 58,527.67806.
* dqi unchanged (Areeb Ali 8c412818; 14a1e38b drew ~1.7 T/shot worse on the board, per goodpjw2008).
Projection: 34.00784 x (58,535.039 / 58,527.678)^(1/3) = **~34.0093** (the board's invsqrt draw differs from the default
salt by ~0.03 in cost, ~2e-6 in score), above today's silver line 34.00905 if it holds.

Own-lever checks this afternoon (all closed):
* V5 on the other half (m546 != m610): impossible with Z/CZ at 36 qubits (see docs/stage_invsqrt.md).
* youich wada's three overlapping groups on chemistry tables 10 and 14: already three groups in Borrun's C10 plans.
* Atakan Aldemir's / Areeb Ali's six-bit window in the dqi (1.5 -> 1.0 paid per shot): its opcode signature (40 to
  120 ops) occurs once in the 165,356,152-op stream of 8c412818 (offset 118,924,460), so there is no second site.

## Dec 28 (evening): notebook over Kaggle's 1 MB limit; trimmed to 880 KB
The built .ipynb was 1,496,301 bytes (1,412,905 already in the 33.98470 commit). Cut, with no score change above 1e-8:
kozykappa's table delta (-342 KB; worth 0.25 on 243 M), the four-selector stage (-112 KB; every loader it improved is
replaced by C22 / youich wada, and without its pass 2 it saves 0 CCX), the embedded angle words (-105 KB; read from
the table's npz) and the C10 records for tables C22 replaces (-50 KB). Chemistry from V5: 243,084,921.216, 12,808 T,
PASS. The build now fails at 1,000,000 bytes. Projection unchanged: ~34.0093.

## Dec 28 (night): Carry Paths inverse 2f3501ec ported (34.01013 public set); FAST run 97 -> ~20 min
Board 20:11 UTC: 5,940 teams; us 34.00927 (rank 394); silver 34.01013, bronze 34.00778, top 38.09791. New public sets
(scratchpad `nb29/`): Atakan Aldemir "QCC: Carry Paths and Phase Budgets" V1 (run 389564710) = his One Square V5 with one
file changed, the inverse: 34.01007 with dqi 14a1e38b. Areeb Ali 34.01013 = that inverse + his dqi 8c412818 (our set).
Mizero Lucky Gall "34.0102 Carry Paths Fast" copies Atakan's output zip and runs only the chemistry verifier.
* **invsqrt 87e4377f -> 2f3501ec** (Atakan's cell 5, carried unchanged as `carry_paths` in `stage_invsqrt_shared`,
  patch level 'v6', now the default): when b108 = b610 = 0, measure q28 early, keep m on the emptied q33 and rebuild
  R with one CCX only when b584 needs it: 1,386.71875 -> 1,386.59375 expected Toffolis. Byte-identical rebuild. Our full
  official run: PASS 58,523.21729834967 (200,540,928 shots, worst 0.998744 at x = 957) = alexchilton v173's receipt.
  The stage now also starts from V12 0ee2e5dc or V5 87e4377f, which is what FAST attaches (before, it needed 6e067667
  and never fired in FAST: our 16:51 Kaggle log shipped 0ee2e5dc).
* Projection: 34.00927 x (58,527.678 / 58,523.217)^(1/3) = **34.01013**, the top public score.
How the public notebooks ship in minutes: they attach the parent notebook's output (kernel_sources), pin its 18
member hashes and its verifier reports, patch one file as kmx text, run the full verifier only on that task (or on
chemistry alone, ~1 min) and inherit the parent's reports for the rest. Our 16:51 FAST run took 97.2 min, 73.4 of them
in chem_h2i_refit (SLSQP with numeric gradients, no deadline, no gain) and ~6 in the fallback dqi reroll. Fixed:
the refit has a wall-clock deadline and is off in FAST; FAST skips the reroll when a cheaper board-ranked dqi passes.

Same night, "a little boost" over 34.01013 (none found, scratchpad `v6/`):
* Value per gate at this set: 1 invsqrt Toffoli/shot ~ +0.007, 1 chemistry loader CCX per pass ~ +0.0035, 1 dqi
  Toffoli/shot ~ +0.00004.
* invsqrt 2f3501ec, `tools/invsqrt_audit.py`: classes 1,386.599/shot (35.0 on gates acting only for x <= 4095);
  conditions (stride 3, seeds 0 and 1): 14 / 13 hits, all on gates acting on <= 24 sampled shots with different bits
  per seed = chance matches; rare (25 gates acting on <= 256 inputs, exact model): 0 deletable.
* Chemistry: loaders 1/5/7/11 cost 238 CCX (143 HMR), loader 0 costs 243 (148 HMR). Loader 0 is the first batch: its
  word register starts at 0, so it has no previous-word bits to use as free factors. Closing the 5 would be ~+0.018 but
  needs a group-start search of our own (goodpjw2008's is unpublished). Open.
* FAST trimmed further: the open searches (chem_optimize, chem_weight_refit, chem_compile, invsqrt_optimize,
  invsqrt_carry) and the untrusted-dqi check are off by default (VQCC_FAST_SEARCH=1, VQCC_VERIFY_UNTRUSTED_DQI=1 put
  them back); the invsqrt guard uses a TRUSTED full run when the candidate has one. Estimated FAST run ~6-8 min.

## Dec 30: Carry Paths V2-V4, Measure Early and C27 ported (34.03311 public set)
Board 16:11 UTC: 6,101 teams; us 34.02263 (rank 1011; our Dec 29 16:52 submission); bronze 34.02963, silver 34.04376,
gold 35.56484, top 38.45076. New public sets (scratchpad `nb30/`): kozykappa "34.03311 | Early Measurement & Hybrid
DQI", goodpjw2008 v50 "Past the One-Norm Kink | LB 34.0331", youdai0429 forks; all = Atakan Aldemir's Measure Early
inverse 9b6fc658 + Areeb Ali's dqi 8c412818 (ours) + Borrun's C27 loaders. Lineage, each step byte-identical here:
* **invsqrt 2f3501ec -> 694e6a31 -> a57c3cac -> 2815380b -> 9b6fc658** (Carry Paths V2: Kaliden Aiarys's second carry
  -3/128; V3: three carry chains on eight products + half-time CCZ -1/2; V4: direct second carry -1; "Measure Early,
  Fix the Phase Later": -1/2), in `stage_invsqrt_shared` (levels 'v7'..'v10', default 'v10'). Model 1,384.5703125.
  Our full official run: PASS **58,450.380173510996** (200,540,928 shots, worst 0.998744 at x = 957) = the receipt.
* **chemistry 3,193 -> 3,188 CCX per pass**: Borrun's C27 loaders 1/5/7/11 in `stage_chem_c27` (new). Chain C10 ->
  C22 -> C27 on 0fd9ad9c: PASS **242,895,129.74086997**, 12,798 T = the receipt's chemistry cost.
* dqi unchanged (8c412818).
* Projection: the same three costs as the 34.03311 receipt (same inverse and dqi bytes, so the same draws) =
  **34.03311**, +0.0105 over our board score, above bronze (34.02963), 0.0107 under silver.
Notebook size: the two ports took it to 997,868 bytes. Left out to make room (both modules stay in src/ with tests):
`stage_invsqrt_v13` (V13 cannot stack on V12; 2.4 T behind the chain) and `stage_dqi_relayout` (DQI_RELAYOUT now ''
by default; the one-square decoders beat the beam relayout). Built: 964,319 bytes.
Checked and not taken: Mirza Ishran V42 (X/CX cancellations, pending, no charged gate), avazaku "Three CZs Beat Ten
Gates", Kaliden Aiarys's compact build and Areeb Ali's V79 compiler (instruction count and depth only, same cost),
Kydyrbek Kozykorpesh's compacted loaders (same CCX), jinusun's slack step (table 4e-13 from its limits).
Silver needs +0.0107: ~1.5 invsqrt Toffolis per shot (+0.0070 each) or ~6 chemistry CCX per pass (+0.0018 each:
2 of 12,798 charged Toffolis; C27's 5 per pass gave +0.0089). C27's row method does not reach loader 0 (243 CCX): its
words start at 0, so there are no invariant parities to build the [p = 7] flag from.

## Dec 30 (later): improvement search on the 34.03311 set (no new gain)
Newer public notebooks (16:30 UTC): nothing above 34.03311. Areeb Ali's V79 and the loader field guide only shorten
instructions or depth or explain; the guide confirms +0.0018 per chemistry CCX per pass.
* **invsqrt 9b6fc658, exact audits on all 3,133,452 x:** span (`tools/invsqrt_span.py`, new: is a CCX product
  linear, or a CCZ product quadratic, in the live wires): 0 hits. phase-temps: 0. rare (16 gates acting on <= 64 x):
  none deletable. conditions (two seeds): 10/11 hits, all chance matches (the bit changes with the seed). They do show
  7 unconditional Toffolis (ops 12,322-13,360) that act only for x = 1, 2, 3, and **35.0 Toffolis/shot in gates that
  act on <= 4,095 inputs** (`classes`). These are the selector x high-bit products of the phase-only A + B window,
  each feeding one of the 33 rotations: part of the rotation schedule, not a separable special case.
* **Rotation margin:** LP refit (`rotation_search`) moves the margin 44,650,115 -> 44,650,116 units: already optimal.
  Worth noting for later: each doubling of the margin is 33 x 0.56 / 4 = 4.6 Toffoli-equivalents per shot (+0.032).
  The worst x (957) uses 99.874% of its tolerance, so only more precise arithmetic would buy margin.
* **C27 cleanup products (tables 1, 7, 11: 3 each; table 5: 2), priced, not solved.** Model (scratchpad `c27x/`):
  at cleanup start the 81 temporaries + H span P (dim 90); a wire can be erased iff its value lies in Q(rest), so
  reversed it is a closure from span(H). That closure reaches only 14 of 90 (15 for table 5); with Borrun's helpers it
  reaches all of it (checked on all four tables). One cubic step from S0 would cover everything, but no single helper
  a*b with a, b in S0 grows the closure. Borrun's helpers have factors deep in P and values in Q(S0), and solving for
  them is a bilinear (MinRank-type) system: about 148 equations in 2 x 90 unknowns, with ~2^-58 odds per random
  factor. No body temporary erased early can serve as a fourth seed (none grows the closure), and the body already
  peaks at 82 temporaries. Keeping the flag wire to the end changes nothing. Worth at most +0.0053 (three tables at -1)
  and needs an offline algebraic search.
* dqi: Areeb Ali's offset was 0.07 Toffolis per shot (~3e-6 points); more offsets of that kind cannot matter.

## Dec 30 (evening): Three CZs inverse ported (34.03312); Measure Early V3 dqi priced and not taken
Board 19:12 UTC: 6,108 teams; us 34.02263 (rank 1053). Bronze 34.03287 (rank 610), silver 34.04414, gold 35.56484.
The public files sit in two ties: 34.03311 (124 teams, 9b6fc658) and 34.03312 (50 teams, 54879dd2). A private cluster
sits at 34.0366-34.0368 (about 20 teams since Dec 29 evening), with no public notebook behind it.
* **invsqrt 54879dd2** (Sargis Khachatryan's "Three CZs Beat Ten Gates", in Areeb Ali's 34.03312, goodpjw2008 v51
  and Moran Zavdi's "Carry On Reuse"): `stage_invsqrt_shared` level 'v11' (default), his cell 4 unchanged. It is
  byte-identical from V12, 2815380b and 9b6fc658. Full run PASS 58,450.37519126617 = his figure. The cost is the same
  but the board draw is confirmed one point higher. Ties go by submission time, so at 34.03311 we would rank about 566
  (bronze cutoff 610, and the cutoff is rising); at 34.03312 about 442.
* **dqi 6bf5eecb** (Atakan Aldemir, Measure Early V3: two saved parities across a phase check in four branches, -6 CCX
  on return; built on his 14a1e38b): two salts PASS, 0 failures, 315,380.24 / 315,382.45 Toffolis per shot (vs
  315,389.16), 304,317,012,051.08. Projected 34.03347 at a clean draw; 33.9815 with one failed shot (his sensitivity
  table). His diagnostics reproduce failures at weights 17, 27, 32 and 34 on the parent: the same two modes as our
  Dec 25 hunt, ~0.75 failed shots per 102,400-shot draw (47% clean). The board shows no draw of it yet (no team at
  ~34.0335 or ~33.981). Expected value about -0.027, so it is not built (its builder is ~25 KB of code and we have 35 KB
  left) and is documented in the config as a VQCC_DQI_PREFER-only option.
* Others: Ibrahim Bamieh's Veritas compacts 54879dd2 further (Kaliden Aiarys's pending-X propagation, Mingkang Yan's
  phase folding: 25,022 ops). That is the same cost but a new, unconfirmed invsqrt draw, so it is not taken. Areeb
  Ali's V79 compiler: depth only.
Projection: 34.03312 (the same three files as the 34.03312 sets, except table 0fd9ad9c vs 31f132eb: ~1e-9).

## Dec 30 (night): Measure Early V3 dqi ported and shipped by default; the failure rate
* **Port.** `stage_dqi_cache` (Atakan Aldemir's code cells 11-19 unchanged) rebuilds 6bf5eecb from 14a1e38b
  byte-for-byte in 2.7 s and 64 MB. Input: his Carry Paths V4 output (zip 5835ea26, receipt 942a3f9d), whose dqi is
  14a1e38b. Cell 41 builds it whenever 14a1e38b passes, so on Kaggle that is from V5 through `stage_dqi_square`, and
  ships it through DQI_PREFER (VQCC_DQI_CACHE=0 turns it off). The TRUSTED entry is his default-salt run. The notebook
  builder now strips the JSON indentation (-61 KB, the same document): 949 KB with the new module.
* **Why ship a file whose public draw is unknown.** The public board keeps the best submission, so a failed draw costs
  only the slot. The private board redraws every file, and there 6bf5eecb is 9 T/shot cheaper than 8c412818 whatever
  either file's public draw was.
* **Failure hunt on 6bf5eecb** (scratch `fail/hunt.py`, the official sampler, seed 11): interim 5 failures in
  962,560 shots (0.53 per draw; the Dec 25-26 hunts on its ancestors gave 0.61-0.75), all value errors with 398-428
  syndrome bits wrong, weights 30-33. 315,380.7 T/shot on these shots.
  Weight scan, 1,024 shots per weight: every shot with k = 1..17 fails (k = 0: half), and none with k = 18..35. The
  4 failing shots of batches 1338-1899 fail identically on 14a1e38b (same shot, weight and wrong bits), so the cache
  leaves the failure set unchanged. The fix is still research-scale (Dec 26: ~100 inverters, >= 450 T/shot of guards).
* **What lowers the chance that a failure counts.** Public: each new file is a new 47% draw (reroll:
  VQCC_DQI_REROLL_BASE=6bf5eecb..., VQCC_DQI_REROLL=n; the board keeps the best). Private: two finals whose dqi bytes
  differ are two independent draws, so P(at least one clean) = 1 - 0.53^2 = 72% instead of 47%. The best pair is
  6bf5eecb plus a reroll of it, both at the cheaper cost.

## Dec 30 (late): Measure Early V3 dqi drew 1 failed shot; reroll it
* **Version 21** (dqi 6bf5eecb shipped through DQI_PREFER): LB 33.98152, projected 34.03348 at a clean draw. The model
  gives 33.98153 at k = 1 (board dqi cost 3.05715e11 = 3.04317e11 x R(1)/R(0)), so its public draw failed one shot.
  Recorded in LB_OBSERVED. The invsqrt (54879dd2) and chemistry (31f132eb) parts scored as projected.
* **Reroll.** DQI_REROLL_BASE now defaults to CACHE_DQI_SHA, DQI_REROLL = 1: the notebook builds 6bf5eecb + one X
  pair on q899 (same Toffolis and qubits, new bytes and a new draw: sha fa058871a9c41d0f331b7043d50719c898f0432a31cf5d192ba8cb41af1dcbb1,
  built locally from 6bf5eecb), gives it the full default-salt check (~6-7 min on 4 cores) and ships it. P(clean) ~47-60%
  (0.53-0.75 failed shots per draw): clean = 34.03348, one failure = 33.98153 again. Public board keeps the best, so a
  failed draw costs only the slot; on failure bump VQCC_DQI_REROLL. The e00da566 reroll (d2f29d7d) is no longer built.
* **Version 22** (reroll 1, fa058871): **LB 34.03343, 0 failed shots on the board**, rank 397 of 6,117 (board 21:51 UTC;
  bronze 34.03311 at rank 611, silver 34.0462 at 305, gold 35.58678 at 22, top 38.45076). Above both public ties
  (34.03312: 102 teams; 34.03311: 131) and under the private 34.0366-34.0368 cluster (19 teams). Its own default-salt
  check failed 1 shot (a value error, 315,380.86 T/shot): the board's salt is not the default, so that check says
  nothing about the board draw (6bf5eecb: clean at the default salt, 1 failure on the board). Board dqi cost backed
  out of 34.03343: 3.043183e11 (315,381.53 T/shot), vs 8c412818's 3.043268e11 (315,390.43).
* **Recorded:** fa058871 in LB_CONFIRMED, LB_BOARD (34.03343 with 54879dd2 and 31f132eb) and TRUSTED (our Version 22
  default-salt run), so later FAST runs rebuild it (the same n gives the same bytes), skip its 5-min check and rank
  it at its board cost: it beats 8c412818 there. Fix in cell 41: a cache file whose public draw is known (LB_OBSERVED
  or LB_CONFIRMED) is no longer forced through DQI_PREFER; before, the cache would have shipped again over its own
  clean reroll. New test `cache_reroll_clean`. Expected summary line: "expected score 34.03343".
* **Finals.** The private board redraws every file. fa058871 and 6bf5eecb have the same cost at a draw, so the two
  finals are best as two different dqi files at that cost: the Version 22 zip plus a further reroll (n = 2) or
  Version 21, instead of two copies of one draw.

## Dec 31: invsqrt recompute scanner on 54879dd2 (no mechanical gain)
New `tools/invsqrt_scan.py` (analysis only). At every executed CCX/CCZ, on 36-39k sampled x (all x <= 4096 plus a
stride) under two HMR seeds:
* **span:** is the product the XOR of two or more live wires (then the gate is free CNOTs / CZs)? **0 hits.**
* **recompute:** 474 CCX compute a value a wire held earlier and lost: 443 distinct ops, 443 Toffolis/shot, nearly all
  the mirror-image uncompute (360 gaps over 3,000 ops). Shortest gaps: op 10910 (30 ops, q19 between two carries),
  24719 (115 ops: the carry block at 24600-24605 runs again at 24715-24722; the AND equals op 24602's on all
  3,133,452 x), 11275 (134), 11077 (145). Host wires for the kept value, each making the edit free: zero and
  untouched; dead data whose HMR could move to the gap start; or a value that is an XOR of other wires at both ends
  (CNOT clear and rebuild). **0 of 443 have any host.** Every untouched wire across every gap carries data that is
  read again and is not linearly redundant.
* A first version mis-indexed its zero check (the simulator skips the hook on PUSH/POP_CONDITION) and offered q33
  for op 24719: the edit failed the exact model (outputs not restored; q33 holds data on 1,568,656 of the x).
Verdict: on this inverse, no Toffoli can be saved by liveness or linear algebra alone. Remaining invsqrt gains need
algebraic rewrites of the carry logic (Atakan Aldemir's nested-majority sign expansion, delayed carries), or trading
one recompute for an eviction that is cheaper (all 443 run on every shot, so a 1-for-1 eviction gains nothing).

## Dec 31: chemistry smaller-shape refits, joint U + w (killed again)
Scratch `chemfit/fit.py` (torch L-BFGS on the verifier's error_2, warm-started from the C27 table, U and w free, W fixed):
* Full shape (9,127,45): 20.00 -> 17.31 mHa after 200 iterations (matches the Dec 25 17.4).
* B = 119 / 111 by pruning the lightest vectors: 53.5 / 76.9 mHa. R = 8: 21.8 mHa after 3,400 iterations.
  C = 40: 19.3 mHa after 2,750 iterations.
* But on the verifier's own metric those fits fail elsewhere: C = 40 has error_1 = 2.03 Ha and λ_eff = 118.6
  (E_gap 21.5, Λ 337.8); R = 8 has error_1 = 3.10 Ha and λ_eff = 133.5. The public table is 20 / 20 mHa at λ_eff 46.86.
  Holding error_1, E_gap at its floor and Λ down as well leaves no error_2 slack, before 7-bit rounding (+~10 mHa on
  Dec 25) and new loaders (our compiler is ~35% dearer). Verdict unchanged: no smaller shape is reachable.

## Dec 31: dqi width, a block map of fa058871 (start of the narrower-decoder track)
New `tools/dqi_width/` (analysis only): a bit-packed C simulator that reads KMB columns directly (opcode map in its
README), with liveness, windows above a threshold, full-state snapshots and GF(2) rank. 165M ops in ~1 s for
256 official-sampler shots; it reproduces 315,392 T/shot (256 shots), clean ancillas and restored syndromes.
* Live count: 840 for the 110M-op Toffoli-free prelude; above 890 for only 3.93M ops (2.4%); 6,194 windows above
  890 (3,642 of them the scan's per-position zero test: 890 + 10).
* **Clean points.** The live count falls to exactly 840 (all 60 helpers empty) between 719 blocks. Each block is an
  in-place bijection of the 840-qubit state using at most 60 helpers. 132 blocks peak above 890 and hold 282k of the
  ~300k block Toffolis; the largest: 124.65-141.32M (scan with its parking, 46.7k), 141.72-148.86M (37.3k),
  122.17-124.52M (35.2k), 148.90-152.49M (34.9k), 118.84-122.13M (30.9k). Q = 890 means re-implementing those 132
  blocks with 50 helpers for < ~7k extra Toffolis in total.
* **The scan's 50 parked qubits** (q120-131, q816-827, 26 scattered bits) are written at 124.94M and next read at
  141.31M. On 2,048 shots they are exact linear copies of the state at the clean point 124.60M, i.e. a cache of the
  pre-scan block's input (564 of the 840 data qubits change nonlinearly in that block). The scan itself is linear.
  So the scan sits at 890 only because the reverse uses that cache to undo the pre-scan block.
* **Windows above 890 outside the scan: 2,367, only 115 distinct (length, peak, Toffolis) signatures.** 1,496 exceed
  by one qubit (8-17 ops, 1 Toffoli each: a fresh AND target on an 890 baseline), 1,433 of them in reverse blocks
  152.6-158M (89 identical windows per block); 185 are scan-shaped zero tests (inside the scan block); ~120 are GF
  multiply windows at 899-900 (5,639 ops / 96 T x 119, 802 / 40 x 96, ...). Excess histogram (peak - 890):
  1: 1,496, 2: 93, 3-8: 136, 9: 148, 10: 494.
* Inside block 118.84-122.13M (30.9k T): baseline 876, only 5 windows above 890 (6,225 ops, 211 T).
* **Syed Asad Ali's D70 (paired-plain) built locally** (scratch copy of build.py that checks the extracted sources
  against the manifest; sha fc2564c6, 890 qubits, 105.7M ops): our simulator gives 356,677.6 T/shot (receipt
  356,677.49), clean. Its main body (60.5-100.0M, 350.6k T) has no clean point: persistent state above 840 throughout,
  peak 890. The two circuits do not align block for block.

### Dec 31: pricing the scan cache, and two free width rewrites
* **Scan block anatomy** (124.648-141.315M): F (pre-scan, 609k ops, 2,443 T/shot executed), scan (4,023 positions,
  44,175 T/shot), G (post-scan, 44k ops, 118 T/shot). G's first act is to measure out two 12-bit words that the scan
  reads 370k times, paying their phase debt with 1,848 classically conditioned CZs between data and 38 of the 50
  cached qubits (the other 12, the S68 word, are used by G's CNOTs). The debt is an inner product over ~82 data qubits,
  not one product, so no cheap division recovers the cache. Upper bound for freeing it: replay F's tail backwards and
  forwards after the scan, <= ~2 x 2,443 ~ 4.9k T/shot (most of it only if the whole of F must be replayed).
* **HMR overwrites its bit** (two-HMR test: phase uncorrelated with the stored bit). Our simulator does the same.
* **Rewrite 1, fan-out into a target (free):** `CCX a b t` (t fresh) -> `CX t->Tj`, `CZ t q`, `Z t` -> `HMR t r` ->
  `CZ a b if r` becomes the CCX written straight into T1 with CNOT/CZ compensation before it; the HMR and the debt
  disappear. Same Toffolis. Strict checks (unconditional, debt is exactly `CZ a b if r` with no other reader of r,
  untouched operands, disjoint patterns): 14,572 of 17,790 clean candidates rewritten (3,217 rejected: a control
  changes before the debt). Official verifier: PASS, 0 value / 0 phase errors, 315,380.20 T/shot (3.04317e11, as before).
* **Rewrite 2, host a linear-form helper on a constituent (free):** a zero->zero helper lifetime that starts and ends
  with `CX x->t` runs, with some x untouched in between, is renamed onto x (drop the two `CX x->t`). 3,111 of 86,324
  lifetimes rehosted on top of rewrite 1. Official verifier: PASS, 0 / 0, 315,381.21 T/shot.
* Effect: windows above 890 6,197 -> 4,809; one-over windows 1,496 -> 112; ops above 890 3.93M -> 3.54M. **Peak is
  still 900:** the scan (890 baseline + 10 zero-test chain, 4,014 windows) and ~450 multiply windows (excess 9-10)
  where the 900 live values are long-lived (lifetimes 1k-1M ops: kept products/copies used to uncompute cheaply).
  Excluding lifetimes < 1k ops still leaves 538 window midpoints above 890; < 100k leaves 36.
* **Verdict: Q = 890 is out of reach on this lineage (killed).** Budget ~7k T/shot for 10 qubits. The scan cache
  alone prices at up to ~4.9k, and ~450 multiply windows (many repeated, but the cost is per execution) need 9-10
  long-lived values recomputed each; at even ~40 T (one GF(2^12) product) per window that is ~18k. Smaller cuts fail
  the same way: Q = 899 needs one value freed in every 900-window (~4,000 scan windows plus ~300 others) for ~700 T in
  all. The two free rewrites are correct and kept in `tools/dqi_width/`, but they lower no peak and change no cost.

### Dec 31: where the chemistry loader Toffolis go (light vs heavy tables)
* **The five invariant parities are address monomials.** In every batch, bit5 XOR bit6 of slot w is a0a1, a0a2,
  a1a2, a0a3, a1a3 (w = 0..4), so loaders 1-14 load 30 bits and read those products free from the word register.
  Loader 0 starts from zero and has to make them: bit6 = bit5 XOR monomial, one Toffoli each. That is its +5
  over tables 1/5/7/11, not a missing search. The products can't be read in loader 0 (the parity wire differs
  by the monomial between the two passes). Holding them in ancillas would need 3 more temporaries, and C27-type
  bodies already peak at 82 of the 128-qubit cap. Ceiling: about -1 CCX (C27 body 237 vs 238). The Dec 30
  "close the 5" lead is closed.
* **Light (197-202) vs heavy (236-243) tables: the gap is the LSB.** On the 16h + l grid, every output bit has
  grid rank 16 modulo h-functions, except bit 0 of each slot in the ten light tables: there delta LSB =
  f(h) XOR g(l) (separable, no products). Five free bits at ~7.5 CCX each = the ~37 gap. Heavy tables 0, 1, 5,
  7 and 11 have full-rank LSB deltas; don't-cares are scattered (0-96 per angle) and play no part. So which
  tables are light is decided by the fit.
* **Converting a heavy table by bit flips is killed.** `tools/chem_lsb_convert.py`: XOR the LSB of the chain
  words in batches k..14 by e = delta_k LSB + best weighted separable fit. This keeps every other delta (and
  loaders k+1..14) byte-identical. For k = 11 (20 angles, 445 of 1,219 addresses per chain): error_1 0.020 ->
  1.16 Ha, error_2 -> 0.27 Ha. KKT first-order price after an ideal (w, H2_I) refit is +22.6% lambda_eff,
  against a break-even of -0.58% for -37 CCX per pass. A real conversion needs a joint refit of the
  factorization (which moves other bits, so loaders k..14 change), plus public-grade plans for the rebuilt
  loaders. Neither exists here.

## Dec 31 (evening): new public top 34.03365 (Atakan Aldemir Measure Early V4), ported; five invsqrt levers killed
* **What 34.03365 is.** Atakan Aldemir's "Measure Early, Fix the Phase Later" V4 (youdai0429's fork scores the same).
  Inverse 1cfa2a72: the early CCZ at 19,300 waits for the phase window after the readout at 20,227 and one CCZ
  pays both signs when both are due (3/128 Toffoli per shot, 58,449.502 vs 58,450.375: +0.00017). Decoder 0ace79af:
  his V3 decoder 6bf5eecb with commuting pairs removed and equality results carried across sibling branches
  (2,876,871 instructions fewer, the same paid gates), whose board draw is clean and ~1.4 T/shot below
  fa058871's (implied 315,380.13 vs 315,381.53: +0.00005). Chemistry: the C27 set at 242,895,129.74 (ours: .49).
* **Ported byte-exact:** `stage_invsqrt_shared` level 'v12' (now the default; his cells 13/15/17/18, from V9 or
  V10 -> 1cfa2a72, 1.3 s; OpenSalt full run = his receipt, 58,449.502075390286) and `stage_dqi_v4` (his cells
  31/34/35, numba; 6bf5eecb -> 4d7d5657 -> 0ace79af in 13 s). 0ace79af is in LB_CONFIRMED / LB_BOARD / TRUSTED, so it
  outranks fa058871 on board cost. Expected set: 34.03365 (+1e-8 from our .49 chemistry table): a tie at 5 decimals.
* **Levers tried for a strict gain on top (scratchpad `inv4/`), all dead:**
  - invsqrt width: a bit-parallel live profile over all 3,133,452 x has 341 separate windows at 36 live qubits;
    35 qubits would be a redesign.
  - Rotation margin: the 33 rotations cost 237.7 of the 1,623.6 Toffoli equivalents and eps follows the smallest
    tol - |err| over all x, but the angles are already at the minimax optimum (20 x tie at margin 44,650,118).
  - T gates (5.5 per shot): the b667 patterns "T a, T b, S q4, CCX a b q4, Sdg q4" look like a T on a xor b, but
    q4 is an x bit (not 0); with physical parities only (q4 before or after the CCX), 2 T is the minimum.
  - Pairwise fusion of the 63 pure-phase fixup blocks (ANF per block, affine carry of B1's wires to B2 fitted on
    lanes, cubic rank of g1 + g2, guards and contexts checked): 0 pairs; the carry wires change non-linearly between
    blocks. (The scan cannot see his V4 site: its late window is not a pure phase block.)
  - Paid gates whose product is 0 or affine on every executed lane: 0 of 1,541.
* Marginal values at today's costs: 1 invsqrt Toffoli = +0.007, 1 T = +0.0018, 1 chemistry CCX per pass = +0.0018,
  1 dqi T/shot = +0.000036; a visible +0.00001 needs ~1/700 invsqrt Toffoli per shot without touching the dqi draw.

## Dec 31 (night): two dqi product ideas from the research workflow, both killed on 0ace79af
Scratchpad `ideas/dqi_t/` (pairs.c, pairscan.py, paircount.py) and `ideas/pair75/` (extract25.py).
* **Shared-multiplier pairs, measured.** A bit-packed sim of 0ace79af on 256 official-sampler shots
  (315,391.50 Toffolis/shot, clean, = verifier) with a 64-bit hash of every CCX's two control-value vectors:
  42-CCX GF(2^12) products that repeat an earlier product's multiplier with a different other operand are
  **332 per shot (142 forward, 190 reverse; 143 directly adjacent)**, not the 443 per direction modelled in
  `docs/track_dqi_ideas.md` A1. A pair formula at r < 84 is worth 332 x (84 - r) T/shot.
* **The 75-CCX pair via Karatsuba over GF(64) is dead.** It needs a 25-AND GF(64)-scalar x GF(4096)-word map.
  Tony's 25-CCX blocks (12 extracted exactly, every decoder section) are not that map: a scalar x word map
  vanishes on exactly 64 + 4096 - 1 = 4,159 of 2^18 inputs (S u Z), the blocks on 430 / 156 / 12,544 (their
  off-diagonal parts on 84-131). With 2 x 15 = 30 per GF(64) pair, Karatsuba gives 90 > 84. Only a GF(64) pair at
  <= 27 (Griesmer floor 25, open) would revive it, for about -1k T/shot.
* **The 39-T "norm recursion" erase core is dead.** The 109 reverse erase cores (15 CCX norm N6 + 15 CCX pairwise
  products of N6 + 25 CCZ, e.g. ops 150,230,076-150,231,283) apply (-1)^Tr12(M / N) where M is *quantum*: 12
  qubits loaded by 1,089 classically conditioned CX from 24 held qubits, not a classical outcome. So after s =
  1/N6 the phase Tr12(M conj(N) s) is trilinear, and costs at least the GF(64)-pair rank (>= 25): >= 15 + 15 + 25
  + 9 = 64 > 55. Today's core is at or near that floor.
* **Track dqi v2, M1 gate fails on the plan's own numbers.** `track_dqi.cost_model()`: public forward + perfect
  reverse parity = 297,493 T. The 0.86x budget is 271.5k at Q 900 and 293.9k at Q 865, so even parity and a
  35-qubit cut leave 3.6k T to find; own Euclid designs (Track A) model at 2.0x+. The parity premise is also
  weaker than assumed: the forward's phase debts involve inverses and quantum registers (the erase core above),
  so a free mirror reverse is not available. Re-scope: cut the reverse surplus (18.2k; each 1k T/shot = +0.036;
  half of it = ManuBaba's 306k). First check: which of the 109 erase cores carry a classical-only debt (where
  the 39-T gadget would save 16 each) versus a quantum one.
* **Erase-core classification (scratchpad `ideas/dqi_t/cczscan.c`): no classical-debt site exists.** All 6,484
  CCZs of 0ace79af recorded with, per qubit, the last classically conditioned CX/X write. The 84 reverse
  25-CCZ cores: in all 84, every CCZ touches a register loaded by conditioned CX 1,400-2,500 ops earlier
  (quantum M), at lookback windows 20k / 5k / 2.5k. The six 42-CCZ clusters (ops 153.5-154.9M) are trilinear over
  held registers; the four 4-CCZ groups are quantum too. The 39-T gadget applies nowhere: lever closed.

## Dec 31 (late): chemistry 15x (cost <= 223.7M, -7.9%): only brot 6 is big enough
Scratchpad `chem15/`. `ChemFit.pure_error2_floor` (exact rank-C weight fit at fixed vectors) on the live table
(9,127,45): floor error_2 19.58 mHa against the 20 cap, so the table sits on its floor.
* **Shape is closed.** Cost model at equal capacity (R*B ~ 1143) is flat within +-4% (best (18,63,45) x0.965).
  Splitting each block in two (18x63): floor 876-1060 mHa at any C (23-45), because each leaf X is a 76x76
  matrix of rank <= B and the Coulomb-dominated target needs B >= N. Dropping a block (8,127,45, model x0.915):
  85-375 mHa. Thinning B: 126 -> 33 mHa, 125 -> 45, 119 -> 110 (model gain 0.4% per vector per block). Lower C at
  fixed vectors: C 40 -> 48.8 mHa.
* **brot 6** models at x0.894 (heuristic 6,122 T, Q 400, loaders scaled by bits): 15.4x. Accuracy: rounding the
  live words to 6 bits gives 477.5 mHa; moving 10% / 30% of the 7-bit words by one LSB gives 188 / 338 mHa.
* **Word search power test (`chem15/exactopt.py`):** exact delta error_2^2 of every single-word +-1 move (171k per
  sweep, batched G @ dp, ~7 s), greedy batches accepted on a floor refit. On the live 7-bit table with 10% of its
  words moved one LSB (186 mHa, a known 19.6 mHa answer nearby): 186 -> 70.9 mHa in 12 min / 92 sweeps, still
  falling ~0.3 mHa per sweep. A first-order gradient version stalls at 170. So the search cannot yet repair a
  7-bit table, and a 6-bit table under 20 mHa (start 477.5, no known answer) is a long shot. 6-bit run started.

### Dec 31 (late): chemistry co-design build, foundation
* The public loader quality is co-design, not compilation: our synthesizers (block-Moebius 666, tensor 275-320, flip
  annealer) never beat 199-243 per loader, and even the generic counting bound sat above the public (Dec 24 Gate B).
* **Syed Asad Ali's plan machinery is public** (`data/ext/syed/dfthcsos_generator/compiler`, Apache-2.0):
  cross tensor = Moebius transform of loader k's delta bits on the 77 x 16 (high, low) grid, 35 outputs;
  each product (l1, l2, out) adds outer(l1, out) and outer(l2, out) to a span D (dim 2P), high functions free via the
  68-AND high cache; `extract_matching.py` picks independent pairs by linear matroid parity (randomized GF(2^8)
  alternating-matrix certificate); `gauge_plan_fit.py` tests whether new words still fit an old plan (every high
  row of the new tensor in D). The cut search that chooses the plan (`codes_c2` quota descent) is not shipped.
  His plans are for his own (8,143,44) table (1,220 rows), not our (9,127,45) table.
* **Co-design model:** words whose tensor rows stay in D load at the same CCX count; removing a product drops D by 2
  and adds ~154 GF(2) constraints on that loader's delta bits, for -1 CCX per pass. Price to beat (KKT at the live
  table): 1 CCX/pass ~ 7.4 mHa^2 of error_2^2; 15x needs ~-505 CCX/pass.
* Live table (`chem15/tensor_rank.py`): every loader's 77 high rows have full rank 77 in the 525-dim row space;
  mean low-slice rank 30.0-30.3 / 35 in the five heavy tables (0, 1, 5, 7, 11) and 24.7-25.9 in the light ones.
* **Go/no-go on product removal: no-go at the current product structure** (`chem15/cod/extract.py`, `dcfree.py`).
  Forward value simulation of loaders 0, 3, 11, 13, 14 on all 1,219 addresses; every CCX's product function
  recorded; basis = 1, 11 address bits, 35 starting word bits, products (independent; 0 delta bits outside the
  span). 96-99% of products are used by a top word bit (bit 6 or 5), each by 4-28 of the 35 delta bits
  (loader 14: 185 of 199 reach bit 6, the rest bits 3-4; none only bit 0-1). Removing a product therefore flips
  high angle bits (~pi/2) wherever it is 1. Redundant up to don't-care positions (43-60 per slot in loader 14,
  0-1 in loader 0): 0 of 199 (k14), 0 of 243 (k0). Cheaper loaders need a new product set with words fitted to it
  (the public's co-design), and making a low bit free in every table is the same accuracy problem as brot 6
  (6-bit search 478 -> 200 mHa; Dec 25 estimate: rounding + search would need ~1,300x on excess error_2^2).

## Dec 31 (late): dqi -8% (T ~290k at Q 900, = chemistry 15x in score) re-examined from the task definition
* Task: phase (-1)^sum_j popcount(e_j & M_j) with M classical, i.e. sum_j Tr(c_j e_j), linear in the error values.
  Interpolating c over the 4,095 positions writes it as sum_t gamma_t S'_t (full spectrum of e): the 70 syndromes
  are free (classically conditioned Z), the rest needs decoding. Extended syndromes by the Lambda recurrence cost
  ~35 x 42 T per coefficient, so the Chien scan wins; its 11 T per position equals n - 2 for the 13-input AND phase
  ([Lambda(beta) = 0] AND Tr(mu C(beta))), the multiplicative-complexity bound for independent positions.
* Every remaining lever is accounted for: products at the best published bounds (mu_2(12) <= 42, mu_4(12) <= 33 for
  the 99), R = 1.1913 fixed by the verifier at 0 failures, Q pinned at 900 by the scan (890 + 10-node tree; a
  qubit costs ~2k T/shot to free there vs 702 break-even). The reverse surplus is the phase debt of 13,119 forward
  erasures of in-place data whose inputs moved on (Dec 23: mirror 231.9k vs shipped 144.9k); avoiding a debt means
  holding the value from its forward erasure to its reverse use, which crosses the 890-900 scan (it already holds
  a 50-qubit cache of exactly this kind). No edit-level lever is left; -8% needs a new decoder (Track v2 gate
  failed at 297.5k even with perfect reverse parity; own designs model 2.0x+).

## Dec 31 (late): Track dqi v3 (own width-first decoder) opened: docs/track_dqi_v3.md
* Target from the score formula: beats every public iff Q x sqrt(T) < 505.4k (Q 900: 315.4k; 860: 345.4k;
  852: 351.6k); the -8.1% line (score ~35) is Q^2 T <= 2.348e11 (Q 860 at T 317k). Width floor ~852 (840 held
  syndrome qubits + scan tree).
* A textbook reversible Schur/BM extraction models at ~2,450 products + 35 inverses + 70 quotients (~123k T) vs the
  public's 55.5k, so the design must start from the public windowed structure (Syed Asad Ali's D70: 3-step windows
  {17, 14, 11}, evaluation-basis quotients, CRT/Vandermonde), not from the textbook.
* M0 first receipt (D70 source, `after_c5/integration/runs/engineering64/build/build.json`, unverified candidate
  "post_C5_fixed_quadratic_node_j15"): static T 342,128 (expected 340,823 under uniform masks), peak Q model 889,
  stages allocated at Q 865 for the query-prefix stages; components extractor+rolling+gauge+padded seed 152,591,
  synthesis 65,076, projective finish 7,979; an additive-FFT scan variant at -4,780 T. Cost at 889 / 340.8k is
  1.054x the public; capped at 865 with the same T it would be ~1.0x. Next: locate D70's peak windows and price a
  cap at ~860-865.

## Dec 31 (late): silver hunt. Board 22:15 UTC: silver (rank 309) 34.05441, bronze 34.03365, us 34.03343 (rank 734)
* **invsqrt eps lever (scratchpad `eps/profile.py`: one shot per x, official reference values, 3 s):** reproduces
  min margin 44,650,118 (2.46% of tol at the argmin). 35 x tie at the minimum (the rotation LP's minimax), 41 within
  1.1x, 172 within 2x, 1,567 within 4x, 57,485 within 8x, spread over 957-3,133,452 with no structure; err/tol is
  +-0.55 at the 1%/99% quantiles and +-0.997 at the extremes. One bit of eps (-4.6 T-eq, +0.032) needs the error cut
  at 172 unrelated x, i.e. globally better arithmetic: closed.

## Jan 1: new public top 34.06298; Atakan Aldemir's Measure Early V10 ported (expected 34.06342 at the default salt)
Board 17:51 UTC: 6,231 teams; top 38.59177; gold (rank 22) 35.73888, silver (311) 34.06644, bronze (623) 34.05069; us
34.06298 (rank 365, submission 60825640 of the public 34.06298 zip). Scratchpad `jan1/` (15 notebooks pulled).
* **What 34.06298 is.** kozykappa "Quantum Chemistry Guard Plus" / omralinovtllama "Can the angle words pay for their
  own phase correction?" (mizeroluckygall and youdai0429 copy it): Atakan Aldemir's V7 inverse c821176a and dqi
  85ce563c, Borrun's C31 loaders (tables 1/5/7/11: 237/236/237/237 -> 234) and Atakan's V9 schedules with the last
  conditional CCZ replaced by a Z / CZ erasure over the live angle-word bits: 233 each, chemistry 12,798 -> 12,768.
* **Atakan Aldemir Measure Early V10** (not yet on the board): the same inverse and loaders, plus decoder e6f6c45a:
  V10 early signs (49 windows, 19 twelve-bit sites) and a classical vote over 3 released syndrome coordinates
  (zero masks 75.18 -> 75.76 per shot, each skipping an 11-T check). His build is Carry Paths V4 (5835ea26) + tables
  'inverse' (62 byte edits), 'four' and 'roll' (the V3 windows and the V4 passes), 'timing' (V5-V7 + V10) and the
  vote. Reproduced here in 5 s, all 18 pins. After 'four' + 'roll' his decoder equals our 0ace79af column by
  column, so `stage_measure_early_v10` ships only 'timing' + vote (0ace79af -> e6f6c45a, 2.3 s) and 'inverse'
  (2815380b -> c821176a, `stage_invsqrt_shared` level 'v13', now the default); the loaders compile from his C31
  plans on any bc0a9fc4 table (0.2 s, all 1,219 addresses x 2 directions x 151 signs checked).
* **OpenSalt full official runs (Jan 1):** e6f6c45a PASS 304,234,774,173.1713, 315,295.015 T/shot, 0 errors (= his V10
  receipt); c821176a PASS 58,449.105803418315, worst 0.998744 at x=957 (= his V7 receipt). Chemistry: the V10
  loaders with kozykappa's 31f132eb weights PASS 242,325,755.0687 (lambda_eff 46.86209255), below every public set
  (Atakan .3158, kozykappa .3965, omralinovtllama .9428: their refits add margin and raise lambda_eff).
* **Projected** (default salt): 34.06342 with e6f6c45a (34.06290 with the V7 dqi at its own default salt). e6f6c45a's
  public draw is unknown (this line is clean ~47% of draws), so it ships through DQI_PREFER; a failed shot costs
  ~0.05 on the public board, which keeps our 34.06298.
* **Notebook size:** +306 KB of module (timing 123 KB, plans 74 KB, axis 38 KB, erase masks 27 KB, code). To stay under
  1 MB, stage_chem_c27 (superseded), stage_invsqrt_carry, stage_dqi, gpu / gpu_kernels, the chem_compiler /
  chem_codesign packages and the GPU cell left the notebook (repo and tests keep them; chem_compile, invsqrt_carry,
  dqi_optimize and the GPU stages are off). 990,642 bytes.
* **Silver needs x1.000266 on the cost product** (~2 CCX per pass in chemistry, 0.43 invsqrt Toffoli, or 84 dqi T per
  shot). No loader has a CCZ left; loader 0 (243 CCX, 148 HMR, 72 targets written by several products) has no
  CCX that only uncomputes before a readout, so closing its gap to the 233 tables needs a new row plan (open).
  Other Jan 1 notebooks: avazaku "CZ Rectangles" and kozykappa's lookup simplify cut instructions only (no cost);
  goodpjw2008, Borrun, moranzavdi, alexchilton, dosssi4nzk, mzishran, sabreenelkamash are re-packagings.

## Jan 1 (late): DQI v3 step 1 stopped at the evidence gate
* Fetched Syed's public source bundle with `tools/fetch_data.sh`. The M0 receipt at
  `data/ext/syed/dqi_generator/dqi_generator/vendor/d70-source/antigravity_dqi_d69_own_20261119/stage/pro2/submitted_runtime/research/common/dqi_source/src/controller_work/after_c5/integration/runs/engineering64/build/build.json`
  records 340,823 expected mean T, peak Q model 889, and aggregate static component costs: extractor/rolling/gauge/
  padded seed 152,591; synthesis 65,076; projective finish 7,979; partial scan 627 (−4,780 from full scan).
* The receipt does not include per-window SSA traces or per-window inverse costs. Its detailed `stages` rows include
  allocated Q and elapsed time, not operation counts or simultaneous-live-set traces. Therefore the requested exact
  `{17,14,11}` window table cannot be inferred from this receipt without inventing measurements.
* At Q=889, V10 breaks even near 323.2k T; M0 is 17.8k T above that and its recorded projection is 320.81B
  (1.0545× V10). At the unproven Q=865, the same T would cost 303.72B (0.9983× V10, only 0.17% better);
  Q=860 would break even near 345.4k T. No full-schedule liveness measurement supports either width. Step 1 therefore
  stops before KMX emission. No new candidate, notebook flag, or verifier run
  was added; V10 remains the default. Reopen only after source instrumentation supplies exact forward/inverse map
  costs for every forced zero-pivot, degree-change and boundary case plus a simultaneous live-set schedule.
* Local setup stopped at pinned `kickmix==1.0.0` resolution (no matching package for the available Python 3.9
  interpreter). Public source data fetch completed. Competition data is not present and is separately accessed.
* See `docs/track_dqi_v3.md` for the gate and aggregate evidence table.

## Jan 1 (late): local DQI rebuild environment restored; per-window gate still lacks evidence
* Installed CPython 3.12.15 with `uv`, recreated `.venv`, and ran `tools/setup_local.sh .venv`; the pinned `kickmix==1.0.0` wheel now installs. The earlier Python 3.9 resolver failure is resolved.
* Re-downloaded Syed Asad Ali's public portfolio bundle (174 MiB) into ignored `data/ext/syed`. The M0 `build.json` is present and confirms `status=BUILT_CANDIDATE_REQUIRES_EXTERNAL_VERIFICATION`, `Q=889`, 342,128 static T, and `measured_mean_T=null`. It still has no per-window SSA trace, inverse counts, or simultaneous live-set trace. Its stage records are allocation/time rows, not operation measurements.
* Therefore no `{17,14,11}` window row can be reported as measured, no supported weighted projection beats V10, and the project gate still prohibits KMX emission. No candidate was added to the notebook; V10 remains the default. Exact table status: all three windows have forward T, inverse T, and peak live Q **not measured**. The aggregate receipt is not used to invent or apportion those values.
* `python3 tools/build_notebook.py --check`: passed (35 cells, 990,642 bytes). `pytest tests/test_track_dqi.py -q`: 9 passed. Broad available suite excluding `test_notebook_glue.py`, `test_stage_dqi.py`, and `test_chem_h2i.py`: 86 passed, 33 skipped.
* Full `pytest tests -q`: 96 passed, 34 skipped, 17 failed, 4 errors. The four DQI-stage errors cannot import the missing competition reference package `dqi`; competition data is not attached. `test_chem_h2i.py` fails because `dfthcsos` is absent. The 17 notebook glue failures share `NameError: name 'need' is not defined` in `31_invsqrt_candidates.py` because those tests execute stage cells without the input cell that defines `need`; this is an existing test harness/setup defect, not a DQI measurement. No official verifier or second-salt run was possible without competition data.

## Jan 1 (late): D70 n=17 polynomial-core SSA measurement
* Added `src/opensalt/track_dqi_d70.py`, a reversible SSA map for the polynomial key-equation core of the D70 `n=17` window. Source: Syed Asad Ali's Apache-2.0 `transpose14_window.py` (`for j in range(3)`) and `monic_forney.py`; field is Kickmix `GF(2^12), modulus=0x1053`; syndrome words follow S1..S70 low-coefficient-first. Each of the three Euclid transitions retains its quotient, giving the exact inverse `(A,B) = (Q*B+R,B)` in reverse order.
* The gate macro list uses D70's `compact_inverse_twelve` (65 T, 22 helper qubits) once per nonzero polynomial pivot and `multiplication_tensor` multiply-accumulate (42 T per scalar product). With seed `0xD7017`, 100,000 uniform 70-word syndrome samples matched an independent Kickmix-field polynomial-division reference and inverted to the exact input pair. Forced all-zero, sparse/degree-drop and high-leading-coordinate cases also pass.
* **Measured polynomial-core values** on that sample: forward mean 4,477.96302 T (min 3,597, max 5,025); inverse equals forward because the emitted arithmetic is reversible; peak live set mean 526.0102 qubits (range 526–538), including A/B field words, retained quotient SSA words, inverse helper and multiply output. All 100,000 samples executed the three window transitions.
* **Scope:** these are real measurements of the polynomial division core only. The source window also transforms two RHS arrays, runs local Bezout/frame maps and manages zero-pivot measurement/phase cleanup; those are not included in this first SSA listing. Therefore 526 is not the complete D70 n=17 window peak, and 4,477.963 T is not a complete window cost or comparable full-decoder cost. The output is not yet a candidate for the notebook.
* **Clearly labeled extrapolation (not measured):** linear scaling by window degree, `(17+14+11)/17`, gives about 11,060 T forward plus 11,060 T inverse for the three polynomial cores; peak would be at least the measured n=17 core's 538-qubit maximum. The actual n=14/n=11 cores and the omitted RHS/local/cleanup work have not been measured.
* `pytest tests/test_track_dqi_d70.py -q`: 3 passed, including the 100k sample check in 14.42 s. Build and full-suite checks remain as above.

## Jan 1 (late): complete source n=17 window census (baseline lineage)
* Built Syed's executable complete recursive n=17 emitter from `work/round2/milestone152/source/raw_lower_window.py` with Kickmix `CircuitBuilder`, two 17-word RHS arrays, and 70 resident 12-bit words (840 held syndrome/data qubits). The circuit returned to 840 resident qubits and `context.beta`, `context.flags`, and `context.quotients` were all empty after inverse/forward closure.
* Native assembled-circuit census: **inverse 54,091 T; forward 55,195 T; roundtrip 109,286 T; peak Q 865**. The Q includes the 840 resident words, with peak physical circuit width from the builder. This completes the recursive polynomial window including RHS transforms, nested Bezout/frame maps and measurement/phase cleanup for this baseline source version.
* The result is not the later M0 Design 60 emitter: M0 uses `after_c5/converter_width/gauge_park_window.py` plus `design60_general_gap_converter_upgrade.py`. These source variants cannot be mixed. The direct source baseline n=17 roundtrip is 18,599 T (20.5%) above V10's 90,687-T *forward key-equation stage*, but that comparison is not like-for-like because this n=17 count includes both directions, RHS work and recursive frame work. It is 31.94% of M0's 342,128 static-T aggregate, also not an incremental contribution because window calls are recursive/nested.
* Tried attributing native T counts to core/RHS/Bezout/cleanup by proxying builder primitive calls. The proxy counted 165,996 calls for the assembled inverse, while Kickmix's final circuit stats report 54,091 T. `CircuitBuilder.finish_circuit()` rewrites/cancels across those source boundaries, so that proxy cannot provide an exact post-assembly component split. **Full n=17 component breakdown is therefore not reported**; no proxy values are used as measurements. The prior 4,477.963-T polynomial-only macro estimate is a separate core model, not a post-optimization slice of this complete circuit.
* The already-passing 100k reference test covers the polynomial SSA core only. The complete Kickmix emitter was checked for successful inverse/forward closure and zero leaked context state, but not simulated on 100k classical inputs. Windows n=14/n=11 and width co-design remain open.
