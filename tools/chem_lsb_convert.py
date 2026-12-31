"""Make heavy table k light: XOR the LSB of chain words in batches k..14 by e = delta_k LSB + best separable s.
usage: chem_lsb_convert.py submission.npz k [refit_minutes]   (the C27 table: words sha 0fd9ad9c)"""
import sys, time, json, numpy as np
from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src' / 'opensalt'))
from chem_codesign.fit import ChemFit, load_table, official_metrics
from chem_compiler.spec import dont_cares
NPZ = sys.argv[1]
N, J = 1219, 5
k = int(sys.argv[2]); mins = float(sys.argv[3]) if len(sys.argv) > 3 else 0
T = load_table(NPZ); W = T['angle_words'].astype(np.int64); E = T['tree_edges']; w0 = T['W']; H0 = T['H2_I']
dc = dont_cares(W, E)
h, l = np.arange(N) // 16, np.arange(N) % 16

def best_separable(D, wt, restarts=200, rng=np.random.default_rng(0)):
    best = (1e18, None)
    for r in range(restarts):
        g = rng.integers(0, 2, 16) if r else np.zeros(16, int)
        for _ in range(30):
            x = D ^ g[l]
            f = (np.bincount(h, wt * x, 77) > np.bincount(h, wt * (1 - x), 77)).astype(int)
            x = D ^ f[h]
            g2 = (np.bincount(l, wt * x, 16) > np.bincount(l, wt * (1 - x), 16)).astype(int)
            if (g2 == g).all(): break
            g = g2
        s = f[h] ^ g[l]; c = (wt * (D ^ s)).sum()
        if c < best[0]: best = (c, s)
    return best[1]

new = W.copy(); flips = 0; weighted = 0
for w in range(J):
    prev = W[:, J*(k-1)+w] if k else np.zeros(N, np.int64)
    D = (prev ^ W[:, J*k+w]) & 1
    chain = [J*j+w for j in range(k, 15)]
    wt = (~dc[:, chain]).sum(1).astype(float) + 1e-3
    s = best_separable(D, wt)
    e = D ^ s
    for c in chain: new[:, c] ^= e
    flips += int(e.sum()); weighted += float((wt * e).sum())
# checks: separable LSB delta at k, every other delta unchanged, parity invariants intact
for j in range(15):
    a0 = W[:, J*(j-1):J*j] if j else np.zeros((N, J), np.int64); a1 = new[:, J*(j-1):J*j] if j else np.zeros((N, J), np.int64)
    d0, d1 = a0 ^ W[:, J*j:J*j+J], a1 ^ new[:, J*j:J*j+J]
    if j != k: assert (d0 == d1).all(), j
    else: assert ((d0 ^ d1) & ~1 == 0).all()
print(f'k={k}: addresses flipped per chain {flips/5:.0f} of {N}; angle LSB flips (care-weighted) {weighted:.0f}')
base = official_metrics(W, w0, H0, E); m = official_metrics(new, w0, H0, E)
pr = lambda x: {q: round(x[q], 6) for q in ('error_1', 'error_2', 'lambda_eff', 'E_gap')} | {'passes': x['passes']}
print('base   ', pr(base)); print('flipped', pr(m))
fit = ChemFit(E)
mu = fit.multipliers(W, w0, H0); print('KKT', {q: round(v, 3) for q, v in mu.items()})
est = fit.lagrangian_delta(m, base, mu)
print(f'first-order lambda_eff change after ideal refit: {est:+.4f} ({100*est/base["lambda_eff"]:+.3f}%); break-even for -37 CCX/pass: {-100*74/12798:.3f}%')
if mins:
    w1, H1, info = fit.refit(new, w0, H0, time_limit=60*mins)
    m2 = official_metrics(new, w1, H1, E); print('refit  ', pr(m2), f'{100*(m2["lambda_eff"]/base["lambda_eff"]-1):+.3f}%')
    np.savez(f'lsb_k{k}.npz', words=new, W=w1, H2_I=H1)
