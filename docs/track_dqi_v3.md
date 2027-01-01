# Track dqi v3: D70 window rebuild gate

This track evaluates a verifier-exact rebuild of Syed Asad Ali's D70 decoder. The intended starting point is the
three-step window schedule `{17, 14, 11}`, using evaluation-basis quotients and CRT/Vandermonde synthesis. Each
window must be represented as an SSA reversible map before any KMX is emitted. Zero pivots, degree changes and
window boundaries are required cases; every map must be checked against the classical operation on those cases.

## Step 1 gate

The step 1 gate is a measured per-window table containing the exact forward Toffoli count, exact inverse Toffoli
count, and maximum simultaneous live-qubit count. The weighted full decoder projection must use those measured
values and include the unchanged scan, phase and control costs. No KMX generation or verifier work starts unless
that projection beats the incumbent, Measure Early V10 (`e6f6c45a`, 900 qubits, 315,295 mean Toffolis/shot,
304,234,774,173 cost, zero verifier errors).

The available M0 receipt is not a substitute for this table. It records aggregate component static costs and stage
width allocations, but its stage rows contain only elapsed time and allocated Q; it has no SSA operation trace or
per-window forward/inverse counts. The receipt also labels its output as an unverified candidate requiring external
verification.

| Evidence / phase | Toffolis | Q | Status |
|---|---:|---:|---|
| M0 expected mean | 340,823 | 889 peak model | Aggregate receipt; not verifier checked |
| Extractor + rolling + gauge + padded seed | 152,591 static | stage allocation 840–865 | Aggregate only |
| Synthesis | 65,076 static | stage allocation 865 | Aggregate only |
| Projective finish | 7,979 static | not separately recorded | Aggregate only |
| Scan (partial additive FFT) | 627 static; −4,780 vs full scan | not separately recorded | Aggregate only |
| D70 windows `{17,14,11}` | **not recorded** | **not recorded** | No exact SSA live-set/cost table |

At Q=889, the incumbent's cost requires fewer than about 323.2k mean Toffolis/shot. M0 is about 17.8k T above that
threshold and projects to 320.81B (1.0545× the V10 cost). If the whole schedule reached Q=865 with unchanged T, its
cost would be 303.72B (0.9983× V10), only 0.17% better; Q=860 would allow about 345.4k T. Neither width has a
measured whole-schedule live-set schedule. The present evidence therefore does not pass the gate: the recorded
Q=889 projection loses, while a potentially winning width is unproven. Stop before emitting KMX.

To reopen this track, first add an instrumented source-level SSA trace that records each window's reversible map,
including inverse work and all boundary/degenerate branches, then calculate simultaneous liveness across the full
schedule. Reconsider the gate only with those measured rows and a weighted projection below the V10 cost.
