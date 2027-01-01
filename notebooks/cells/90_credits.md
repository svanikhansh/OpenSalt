## Credits and lineage

Third-party work is used under its original licence (Apache-2.0) and credited here and in `/kaggle/working/credits/`.

* **Syed Asad Ali** is the original builder of the inverse-square-root lineage. The 36-qubit invsqrt circuits in the
  Atlas descend from his builder, then from Moran Zavdi's work and Atakan Aldemir's borrowed-qubit work. His NOTICE is
  copied to `credits/` as his licence requires, and he is named first here.
* **The 33.937 public lineage** (used when its notebook outputs are attached; their NOTICE, LICENSE and CREDITS files
  are copied to `credits/extra_inputs/`): **lijiancheng123**'s V30 inverse (VQCC Private Review V30: joint conditional
  additions in the middle lane, the 7-bit threshold code with its subspace dynamic program, eleven products on ten
  working lines, the 33-angle LP fit), which credits **areebbb** (QAI Hidden Costs of Quantum Circuits v47, the DIV2
  product reuse), **wellkilo** (the Apache-2.0 V11 inverse and the compressed flags), **Atakan Aldemir** (V6) and
  **Roman M**, after maoxin123's R24 and M15; **Kaliden Aiarys** (v7: the 529 phase-block to CZ collapse, the
  Clifford pair cancellation and the minimax angle refit) with **KozyKappa** (V33 phase controls); and **Ertuğrul
  Özer** (ozertuu, J5: the M15 decoder and the chemistry set) with Moran Zavdi.
* **Atakan Aldemir**: "QCC: phase checks and shorter XOR networks" V2 (leaderboard 33.94667), used as an attached
  candidate set when present (its rewritten chemistry loaders and dqi; its invsqrt is lijiancheng123's V30). Its own
  notebook names the circuit authors and upstream contributors and carries their Apache-2.0 notices; the member
  checksums come from the public refit notebook built on it, which credits Avazaku for the projected search. Its V2 files
  are read from **goodpjw2008**'s "QCC | Past the One-Norm Kink" (LB 33.9466), which keeps them unchanged except for its
  own chemistry weight refit. Its Version 5 (leaderboard 33.95328) supplies the dqi decoder f05f4d57 when attached:
  Atakan Aldemir's V13 decoder with 84 shared products, Vladislav Lavrentev's pre-reset reuse and four-wire caches, a
  free CNOT resynthesis of 4,094 linear blocks, wire routing, and his six-direction cache (12 products of a repeated
  multiply replaced by six cached directions, measured and paid back with conditional CZs, the 24-control zero test
  folded to free the wires), then the x^64 coordinate change of the field.
* **Mingkang Yan**: "Fewer gates, same failed shot" (leaderboard 33.95330), whose notebook names **Syed Asad Ali** as
  the original circuit builder and adapts Atakan Aldemir's V5. Its beam relayout of the V5 decoder (dqi 316ce3d9:
  2,016 word swaps replaced by an input placement, the 55-XOR mask network by a 26-XOR beam-search one, 192,591 linear
  instructions removed, every Toffoli unchanged) is rebuilt byte-for-byte by `stage_dqi_relayout.py`, a port of its
  matrix searches, register allocator and streamed KMB rewrite.
* **Kaliden Aiarys**: "VQCC | Phase Blocks, 5-Word QROM and Carry Reuse" (33.96825), whose notebook names **Syed Asad
  Ali** as the original circuit builder. Its KMB form of **Kydyrbek Kozykorpesh** (kozykappa) V36's parity carry
  reuse and of **Atakan Aldemir** V6's early carry window on lijiancheng123's V30 inverse (064a11bf -> 6e067667,
  -0.375 expected Toffolis per shot) is rebuilt byte-for-byte by `stage_invsqrt_parity.py`, a port of its KMB
  reader/writer, the two rewrites and kozykappa's exact expected-charge counter.
* **Atakan Aldemir**: "QCC: Phase Checks and Shorter XOR Networks" V13 (Dec 26), whose notebook names **Syed Asad
  Ali** as the original circuit builder. Its inverse (cyclic routing of each five-wire group in the threshold basis
  512, 4, 24, 34, 72, 136, 256, a changed measurement basis for two carries with directly synthesised signs, and two
  T gates moved together; 6e067667 -> d8e29bcb, -1/32 expected Toffoli per shot, 36 qubits) is rebuilt byte-for-byte
  by `stage_invsqrt_v13.py`, a port of its text rewrite (code cell 28). The full Kaggle check we matched is in
  **alex chilton**'s "Which Circuits Survive Private Salt?" v161; **gate wood** and **Kydyrbek Kozykorpesh** reported
  the 33.96846 board score of this set.
* **Kirill Tymchishin** (kirilltym): "Quantum Circuits | Exact Gauge + 5-Word QROM" (V27), whose notebook names
  **Syed Asad Ali** as the original circuit builder: its grouped-parity and four-selector rebuild of the 15 chemistry
  loaders (12,856 -> 12,842 Toffolis per forward + reverse pass) was rebuilt byte-for-byte here until Dec 28; Borrun's
  C10 and C22 loaders and youich wada's now replace every loader it improved, so the stage left the notebook (which
  must stay under Kaggle's 1 MB limit). Borrun's and youich wada's plans start from its four-selector loaders.
* **Atakan Aldemir**: "QCC: One Square, Two XOR Networks" V2 (33.98249) and "QCC: Phase Checks and Shorter XOR
  Networks" V12, whose notebooks name **Syed Asad Ali** as the original circuit builder. The one-square dqi decoder
  (14a1e38b: one squaring at the field boundary of his V5 decoder, the 64-way conditional phase table proved on every
  truth-table row, two XOR networks spliced into the KMB stream) is rebuilt byte-for-byte from V5 by
  `stage_dqi_square.py`, which carries his code cells unchanged. His V12 inverse (0ee2e5dc: the entry and return
  networks rebuilt so that the rotations share products, and the threshold flags cleared for 5.625 expected Toffolis,
  1,387.000 per shot) is rebuilt from 6e067667 by `stage_invsqrt_shared.py`, the text rewrite of his code cell 28,
  around **Borrun**'s E1073 middle section (124b6f0b), which it carries as he does (an xz-compressed binary). His
  One Square V3 sign move (530d96b0: when b340 and b399 are both one, route through the second high-bit update with
  a 33-term certified sign, -1/16 expected Toffoli per shot) is applied by the same module with his edits unchanged.
  So are his One Square V4 second route (080e695f: the identity (a+b)(a+c+d) + (a+b+c)(a+b+d) + b = ab + cd lets the
  same route cover a further 1/16 of shots, -1/64) and V5 kept carry (87e4377f: q25 stays live until q35 is cleared
  and the fourth carry is written straight into q28 when m546 = m610, -13/64), his code cells 22 and 24, including his
  local 8,192 x 1,024 carry replay. His "QCC: Carry Paths and Phase Budgets" (2f3501ec: q28 is measured early when
  b108 = b610 = 0, m is kept on the emptied q33 and R is rebuilt with one CCX only when b584 needs it, -1/8) is
  applied the same way, his code cell 5 unchanged, with his interface check (cell 1). Its V2 to V4 (Dec 29) and his
  "QCC: Measure Early, Fix the Phase Later" (Dec 30) are applied the same way, their text edits and local checks
  unchanged: V2 adds **Kaliden Aiarys**'s conditional second carry from "QCC: When a second carry pays off" (694e6a31,
  -3/128); V3 merges the last three carry chains into eight products and a CCZ that runs on half the shots (a57c3cac,
  -1/2); V4 computes the second carry directly with one product on the reachable states (2815380b, -1); Measure
  Early computes a carry once by measuring a temporary carry early and repairing both signs later (9b6fc658, -1/2,
  1,384.57 expected Toffolis per shot). **Kydyrbek Kozykorpesh** ("34.03311 | Early Measurement & Hybrid DQI") and
  **goodpjw2008** (v50) showed it on the board with Areeb Ali's decoder and Borrun's C27 loaders.
  His Measure Early V3 dqi decoder (6bf5eecb, Dec 30) is rebuilt byte-for-byte from the one-square decoder by
  `stage_dqi_cache.py`, which carries his code cells 11 to 19 unchanged: in four measurement-enabled branches six of
  the 87 return products feed only two output directions, so two parities are saved before the 18 readouts, the six
  products are skipped and the phase check borrows eleven inputs as temporary targets (conditional borrowing). Each
  window is proved on every branch outcome with a negative control, and 54 phase identities are checked, before it
  is written (-10 Toffolis per shot, 315,380.24).
  His Measure Early V4 (Dec 31) is applied the same way. On the inverse, the early CCZ at 19,300 is delayed to the
  phase window after the readout at 20,227, and when both readouts ask for their sign one CCZ supplies the two
  (a GF(2) fit of the residual signs over ten live wires and two products; every input replayed under four outcome
  layouts, with a negative control: 1cfa2a72, -3/128 Toffoli per shot); his code cells 13, 15, 17 and 18 are carried
  unchanged in `stage_invsqrt_shared.py` (level 'v12'). On the decoder, `stage_dqi_v4.py` carries his code cells 31,
  34 and 35 unchanged: commuting gate pairs are removed and an equality result is carried across adjacent sibling
  branches (2,876,871 instructions fewer, the same paid gates: 0ace79af, LB 34.03365). **youdai0429** independently
  rechecked the set in a fork.
  His Measure Early **V10** (Jan 1 2027, developed with Codex; Syed Asad Ali the original circuit builder) is carried by
  `stage_measure_early_v10.py`: his code cells 4, 7, 17 and 19 unchanged and his compressed data tables, each checked
  by SHA-256. On the decoder, his V5-V7 timing edits (conditional adder routing, staged readouts, the final three signs
  corrected conditionally), V10's early signs in 49 windows and 19 twelve-bit sites, and a classical vote over three
  released syndrome coordinates that turns more measurement masks into zero, each skipping an 11-Toffoli check:
  0ace79af -> e6f6c45a, 315,295.02 Toffolis per shot (his V4 / his own rebuild from Carry Paths V4 agree column by
  column). On the inverse, his 62 byte edits of V5-V7 on Carry Paths V4: c821176a, 1,384.5353. In chemistry, loaders
  1, 5, 7 and 11 compiled from **Borrun**'s C31 row plans ("C31 + Public Solutions" V5) with five exact intersections
  in place of the exception selector and its children, and the last sign erased with Z / CZ gates over the live angle
  word bits (the pair products span all 2,438 endpoint states): 233 CCX per pass each. **Omralinov Tamerlan**
  (omralinovtllama, "Can the angle words pay for their own phase correction?") found the same erasure independently;
  **Kydyrbek Kozykorpesh** ("Chemistry Guard Plus") and he published the 34.06298 sets built on it.
* **Sargis Khachatryan** (avazaku): "Three CZs Beat Ten Gates": each conditional phase block of up to eight wires on
  the Measure Early inverse is simulated on every row and replaced by its quadratic sign when every row agrees (515
  majority signs become three CZs; 530 blocks, 29,766 instructions, the same Toffolis: 54879dd2). His code cell 4 is
  carried unchanged in `stage_invsqrt_shared.py`. **Areeb Ali** ("34.03312"), **goodpjw2008** (v51) and **Moran
  Zavdi** ("VQCC Carry On Reuse") showed it on the board.
* **Areeb Ali** (areebbb): "33.98255", the conditional phase offset on the one-square decoder (8c412818: the 64
  branch costs [0,2,2,2] -> [0,1,2,1] per group of 16), applied by `stage_dqi_square.py` with his rebuild code.
  **Kydyrbek Kozykorpesh** (kozykappa)'s "Early Phase, Shared XOR" holds the full receipts we matched.
* **Borrun**: "VQCC C10 | 33.97035 | 20 Fewer Toffoli Gates", whose notebook names **Syed Asad Ali** as the original
  circuit builder: its chemistry loaders 5, 10 and 14 (one CCX fewer per pass each than Kirill Tymchishin's: grouped
  XOR offsets on the final products, and one mixed cubic term in table 5) are rebuilt byte-for-byte by
  `stage_chem_c10.py`, which carries its generator cells, angle-word table and construction records unchanged and
  checks every loader on all 1,219 addresses in both directions and on every measurement sign. **Kaliden Aiarys** and
  Atakan Aldemir chose those three loaders over Kirill Tymchishin's.
* **youich wada** (youichwada): "VQCC 33.98422 | V33 Quotient 3-Group DFTHC", whose notebook names **Syed Asad Ali**
  as the original circuit builder: his three-overlapping-group plan for chemistry loader 13 (ff1d1871, 199 -> 198
  CCX), carried unchanged in `stage_chem_c10.py` and compiled with Borrun's code. His "VQCC 33.98608 | V33 Dual
  3-Group DFTHC" (G131) plan for loader 9 (4e5a7d8c, 198 -> 197 CCX), carried and compiled the same way.
* **Borrun**: "C22 | 33.9915 | How Eight Rows Saved a Toffoli Gate", whose notebook names **Syed Asad Ali** as the
  original circuit builder: chemistry loaders 2, 3, 4, 6, 8 and 12 (triangular mixed products, so 40 of the 76 rows of
  one exceptional column are handled directly and the other 36 fit into three overlapping masks: one CCX fewer each)
  are rebuilt byte-for-byte by `stage_chem_c22.py`, which carries his construction records and generator code
  unchanged. **varianceofx**, **Moran Zavdi** and **manwithacat** first combined C22 with youich wada's loaders 9 and 13
  (3,193 CCX per pass); **Areeb Ali** ("QAI | Hidden Costs of Quantum Circuits | 34.00784"), **goodpjw2008** and
  **Kydyrbek Kozykorpesh** showed that set on the board with Atakan Aldemir's V4 inverse.
* **Borrun**: "C27 + V64 · 14 fewer Toffolis in chemistry", whose notebook names **Syed Asad Ali** as the original
  circuit builder: chemistry loaders 1, 5, 7 and 11 (each temporary a function of the row and the flag [p = 7], the
  exceptional column repaired by five overlapping masks; 238 -> 237 / 236 / 237 / 237 CCX, 3,188 per pass) are rebuilt
  byte-for-byte by `stage_chem_c27.py` (in the repository; since Jan 1 the notebook builds these four tables with
  Atakan Aldemir's V10 compilation of Borrun's C31 row plans, above), which carries his row schedules and generator
  code unchanged.
* **Kydyrbek Kozykorpesh** (kozykappa): "VQCC | Early Phase & Shared XOR": his refinement of the chemistry weights
  and identity coefficients on Atakan Aldemir's table (0fd9ad9c -> 31f132eb, angles unchanged), shipped by our Dec 28
  morning version; it moved the chemistry cost by 0.25 in 243 M (~1e-8 points), so its 326 KB delta left the notebook
  for the 1 MB limit and the notebook ships Atakan Aldemir's 0fd9ad9c. **banany338** ("VQCC 33.643 Explained", 33.98470) and **youdai0429**
  showed the combined set on the board.
* **Vladislav Lavrentev** (lightningv08): "33.94229 | 15 Loaders · 6 Fewer Toffolis" V23, the dqi decoder e00da566
  (DQI product routing, early writes, reuse before reset and rank-four caches), built on Atakan Aldemir's hybrid DQI
  and maoxin123's M15/M28 work, as its notebook credits. The matched-draw comparison with f49a1192 is from manwithacat's
  RezOps briefing (Dec 24).
* **Tony Li**: the 32.85306 task generators. The invsqrt is built from v90 KMX with Geremie Yeo's v50 divider and
  jackvd's v220 carry. The dqi is built from recovered stages with the D16 product synthesis, on Youich Wada's
  two-window and coset work. The chemistry loaders come from team ThemBones and Almond Labs. Stage 4 rebuilds Tony's
  dqi with his own build functions.
* **Asterios Panoras**: the QCC Circuit Atlas (kmx sources, factorizations, family tables, the kmsim semantics used to
  check the invsqrt passes). Every public author credited in its `circuits.csv` and `families.csv` is credited here
  too. The chosen chemistry family and invsqrt source are named in the summary table, and their authors are in the
  Atlas rows. The Atlas frontier set is goodpjw2008's 33.62344 notebook.
* **orecord**: the pipeline structure, the time-multiplexed invsqrt generator, the fixed-word chemistry refit
  (Stage 2b) and the pre-flight checks.
* **OpenSalt** (this notebook): the guarded stage framework and the Stage 2a, 3 and 4 optimizers, and the Stage 2c
  chemistry loader compiler (exact checker + synthesizer). The chemistry fitters in `chem_codesign` are adapted from
  **Syed Asad Ali**'s dfthcsos generator (pure error_2 floor, alternating eigen fit), Apache-2.0.
* The verifiers and kickmix are the competition's own (Google Quantum AI), used unchanged.
