# Stage 2. Chemistry (guarded), in two steps on the winner of the candidate pool:
#  (a) chem_optimize: loader swaps that load identical words more cheaply (Atlas / Tony / extra pools), a peephole pass
#      on the loaders, and the rotation-bit / loader-count probes, all priced with the verifier's lambda x T x Q;
#  (b) orecord's fixed-word W/H2_I refit (column rotations + offset L-BFGS); the loaders do not change.
best = chem_jobs[0]
CHEM_DIR0 = BUILD / 'chem_start'
shutil.rmtree(CHEM_DIR0, ignore_errors=True)
shutil.copytree(best['dir'], CHEM_DIR0)
r0 = best.get('result') if FAST else None   # FAST: the candidate pass already verified these exact files
if not r0 or r0.get('status') != 'PASS':
    r0 = lib('verify_chem', quiet=True, dir=str(CHEM_DIR0), salt=SALT)
assert r0['status'] == 'PASS', r0
CHEM_WIN = dict(name=best['name'], target=str(CHEM_DIR0), cost=float(r0['score']), result=r0, source=best['source'])
verify_chem_dir = lambda d: lib('verify_chem', quiet=True, dir=str(d), salt=SALT)

def propose_chem_c10(budget_s):
    """Borrun's C10 loaders 5, 10 and 14 and youich wada's loaders 9 and 13 (one CCX fewer per pass each than Kirill
    Tymchishin's), rebuilt from their construction records; same angle words: 3,210 -> 3,205 CCX per pass."""
    if all((Path(CHEM_WIN['target']) / f'angle_k_{k}.kmb').is_file() and
           sha(Path(CHEM_WIN['target']) / f'angle_k_{k}.kmb') == h for k, h in C10_LOADERS.items()):
        return None   # already C10
    out = BUILD / 'chem_c10'
    r = lib('chem_c10', src=CHEM_WIN['target'], out=str(out))
    save_json('chem_c10.json', r)
    print('    chem_c10:', {k: (v['ccx'], v['match']) for k, v in r['loaders'].items()})
    return dict(target=str(out), info=f"C10 loaders 5/9/10/13/14, pins {r['match']}")

CHEM_WIN = guarded('chem_c10', 'dfthcsos', CHEM_WIN, propose_chem_c10, verify_chem_dir)

def propose_chem_c22(budget_s):
    """Borrun's C22 loaders 2, 3, 4, 6, 8 and 12 (triangular mixed products: one CCX fewer each than C10), rebuilt
    from his construction records; same angle words: 3,205 -> 3,193 CCX per pass (12,832 -> 12,808 Toffolis)."""
    t = Path(CHEM_WIN['target'])
    if all((t / f'angle_k_{k}.kmb').is_file() and sha(t / f'angle_k_{k}.kmb').startswith(h) for k, h in C22_LOADERS.items()):
        return None   # already C22
    out = BUILD / 'chem_c22'
    r = lib('chem_c22', src=CHEM_WIN['target'], out=str(out))
    save_json('chem_c22.json', r)
    print('    chem_c22:', {k: (v['ccx'], v['match']) for k, v in r['loaders'].items()})
    return dict(target=str(out), info=f"C22 loaders 2/3/4/6/8/12, pins {r['match']}")

CHEM_WIN = guarded('chem_c22', 'dfthcsos', CHEM_WIN, propose_chem_c22, verify_chem_dir)

def propose_chem_c27(budget_s):
    """Borrun's C27 loaders 1, 5, 7 and 11 (row schedules over (h, [p = 7]) with five overlapping repair masks),
    rebuilt from his records; same angle words: 3,193 -> 3,188 CCX per pass (12,808 -> 12,798 Toffolis)."""
    t = Path(CHEM_WIN['target'])
    if all((t / f'angle_k_{k}.kmb').is_file() and sha(t / f'angle_k_{k}.kmb').startswith(h) for k, h in C27_LOADERS.items()):
        return None   # already C27
    out = BUILD / 'chem_c27'
    r = lib('chem_c27', src=CHEM_WIN['target'], out=str(out))
    save_json('chem_c27.json', r)
    print('    chem_c27:', {k: (v['ccx'], v['match']) for k, v in r['loaders'].items()})
    return dict(target=str(out), info=f"C27 loaders 1/5/7/11, pins {r['match']}")

CHEM_WIN = guarded('chem_c27', 'dfthcsos', CHEM_WIN, propose_chem_c27, verify_chem_dir)

def propose_chem(budget_s):
    out = BUILD / 'chem_optimized'
    shutil.rmtree(out, ignore_errors=True)
    pools = [ATLAS / 'kmx' / 'chemistry' / 'loaders', TONY / 'chemistry' / 'loaders_kmx']
    pools += [d for _, d, kind in extra_chem_dirs() if kind == 'kmx' or ALLOW_PREBUILT_BINARIES]
    r = lib('chem_optimize', dir=CHEM_WIN['target'], out=str(out), budget_s=budget_s, salt=SALT,
            pools=[str(p) for p in pools if Path(p).exists()], pool_same_k=True, peephole=True,
            probe_brot=True, shape_table=True)
    save_json('chem_optimize.json', r)
    for step in r.get('log', [])[:40]:
        print('   ', step)
    return dict(target=str(out), info=f"T {r['before'].get('T')} -> {r['after'].get('T')}") if r.get('changed') else None

CHEM_WIN = guarded('chem_optimize', 'dfthcsos', CHEM_WIN, propose_chem, verify_chem_dir)

def propose_refit(budget_s):
    trial = BUILD / 'chem_refit'
    shutil.rmtree(trial, ignore_errors=True)
    shutil.copytree(CHEM_WIN['target'], trial)
    rr = lib('chem_refine', dir=str(trial), rounds=CHEM_REFIT_ROUNDS)
    for step in rr['log']:
        print('   ', step)
    return dict(target=str(trial), info=f"lambda {rr.get('lambda_before')} -> {rr.get('lambda_after')}") if rr['changed'] else None

CHEM_WIN = guarded('chem_weight_refit', 'dfthcsos', CHEM_WIN, propose_refit, verify_chem_dir)

def propose_compile(budget_s):
    """OpenSalt chem_compiler: re-check every loader exactly (words, clean workspace, phase fixups) and keep, per
    loader, the cheapest of the input, its exact peephole and our own synthesis. No change -> no candidate."""
    out = BUILD / 'chem_compiled'
    shutil.rmtree(out, ignore_errors=True)
    per_loader = max(5.0, budget_s / 3 / 15 * min(WORKERS, 6))
    proc = subprocess.run([PY, '-m', 'chem_compiler', 'compile', CHEM_WIN['target'], str(out), '--no-verify',
                           '--budget', str(round(per_loader, 1)), '--workers', str(min(WORKERS, 6))],
                          cwd=str(PIPE), env=ENV, capture_output=True, text=True, timeout=budget_s + 120)
    if proc.returncode != 0:
        raise RuntimeError(f'chem_compiler exit {proc.returncode}: {proc.stderr[-600:]}')
    rep = json.loads(proc.stdout[proc.stdout.index('{'):])
    save_json('chem_compile.json', rep)
    chosen = [r.get('chosen') for r in rep['loaders']]
    print('    chem_compiler choices:', {c: chosen.count(c) for c in set(chosen)},
          '| static Toffoli per pass', rep.get('angles_toffoli_expected', 0) // 2)
    if all(c == 'input' for c in chosen):
        return None
    return dict(target=str(out), info=f"loaders {chosen}")

CHEM_WIN = guarded('chem_compile', 'dfthcsos', CHEM_WIN, propose_compile, verify_chem_dir)

def propose_h2i(budget_s):
    """OpenSalt H2_I-only refit at fixed words and fixed lowercase w (stage_chem_h2i): lambda_eff depends only on
    H2_I in the public tables, and the step is kept only on a strict official lambda_eff drop with every gate passing.
    On the 33.96825 set: 46.86209259951303 -> ...297, which only breaks the tie with teams shipping the same files."""
    out = BUILD / 'chem_h2i'
    r = lib('chem_h2i_refit', dir=CHEM_WIN['target'], out=str(out), seconds=max(30, budget_s - 30))
    save_json('chem_h2i_refit.json', r)
    print('    chem_h2i_refit:', {k: r.get(k) for k in ('changed', 'lambda_before', 'lambda_after', 'gain', 'reason')})
    return dict(target=str(out), info=f"lambda_eff {r['lambda_before']!r} -> {r['lambda_after']!r}") if r.get('changed') else None

CHEM_WIN = guarded('chem_h2i_refit', 'dfthcsos', CHEM_WIN, propose_h2i, verify_chem_dir)
