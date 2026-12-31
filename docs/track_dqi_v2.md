# Track dqi v2: our own decoder generator (started Dec 31, 2026)

Goal: a dqi decoder of our own at **≤ 0.86x** of the shipped cost (3.0432e11 → ≤ 2.62e11). That is about +1.7 points
(34.03 → ~35.8, past today's gold line of 35.56). Build by Jan 13; ship by the Jan 20 final deadline.

## Why this and not edits
- Mechanical rewrites of the public circuit are exhausted (Dec 31 width map: the peak of 900 is long-lived cached
  values, not scratch; `tools/dqi_width`).
- Chemistry λ_eff is pinned at its floor (46.786; we are at 46.862), and its shifts are fixed by the verifier, so the
  private leaders' 0.69x total must come mostly from dqi and/or invsqrt.
- Our models (docs/track_dqi_ideas.md) put the public forward near its family floor (42 T per evaluation point). The
  slack is in the *design*:
  - the reverse costs 144.9k against a 126.6k forward;
  - width is 900 although the scan needs about 850;
  - GF(2^24) pivots (99 T) are used where GF(2^12) (42 T) plus exact handling of zero pivots may be enough.

## Budget (R = 1.191, ratio = (Q/900)² · T/315.7k)

| Q | T for 0.86x | T for 0.80x |
|---:|---:|---:|
| 900 | 271.5k | 252.6k |
| 870 | 290.6k | 270.3k |
| 860 | 297.4k | 276.6k |

Family floor sketch per direction: locator solve 91k (1,890 points × 42 + 35 quotients), E/O conversion 25k, plus
control. Plus a 44.3k scan. About 276k plus control.

## Architecture (to be pinned by M1)
1. Gauge (classical, free): zero μ' on 70 positions; its phase Tr(Σ c_i S_i) is classically conditioned Z.
2. Extract: in-place Schur/Berlekamp–Massey discrepancy transform S → δ (unit triangular, so a bijection). Degree-1
   quotient steps in evaluation form. Zero discrepancies are handled exactly (≈ 35/4096 of shots hit one, so they
   cannot be failures).
3. Synthesis: δ → (Λ, Ω) in place.
4. Convert: E/O trick (Λ = E² + zO², Λ' = O²), C = ΩΨ mod Λ.
5. Scan: 11-T zero test per position. The phase Tr(μ_β C(β)) is CZ-only.
6. Reverse: the exact mirror, with every temporary erased by HMR plus CZ, so the reverse costs no more than the
   forward.

Width rule: every stage is scheduled to stay at ≤ 860 live qubits. Products are streamed one AND at a time through a
single ancilla; linear forms are formed in place with CNOTs and undone.

## Milestones and gates
- **M1 (Dec 31 – Jan 2): exact classical model at full size.**
  - Every quantum operation recorded as SSA, tagged with its Toffoli cost and the live-word schedule.
  - Checked on 10^5 random error patterns, including forced zero pivots, against the textbook decoder.
  - **Gate: modelled T ≤ 290k at Q ≤ 865.** If it fails, stop and report.
- **M2 (Jan 3–6): KMX emitter at toy size** (GF(2^6), n = 10). Pass the official verifier using its `--m/--n/--degree`
  flags, values and phases exact, every measurement sign exercised.
- **M3 (Jan 7–13): full size.** Official verify, then iterate on T and Q, then reroll for a clean draw.
- If M1 passes but M3 lands between 0.86x and 1.0x, ship it only if it beats the current file on expected cost.

## Odds (honest)
About 1 in 4 to reach ≤ 0.86x. The public lineage took many teams weeks. The main risks are:
- control overhead for zero pivots and variable degree;
- the reverse-parity claim (the public pays phase debt in its reverse for a reason);
- the width needed by inverses.
