"""Voxelwise signed Pearson r between each ORIGINAL RMAP (sweetspot s) and the SAME sweetspot's
RMAP after a shared VTA-label permutation, for every permutation in a saved null run.
Exact in 250-space: r = a'Sigma b / sqrt(a'Sigma a * b'Sigma b), a=I_s, b=I_s(perm); Sigma = voxelwise
covariance of the row-normalised FC (285,903 finite voxels).  Signed r (sign is meaningful for RMAPs).
usage: python compare_original_vs_permuted_pearson.py <null_dir>   (needs perm_matrix_1based.csv)
"""
import sys, os, numpy as np
nulldir = sys.argv[1]
import tempfile; sys.argv = ['x', os.path.join(tempfile.gettempdir(), 'unused_rmap_sim'), '1', '1000', '10']
import os; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'permutation_null_pca.py')).read().split('# ---- real (identity)')[0])
perms = np.loadtxt(os.path.join(nulldir, 'perm_matrix_1based.csv'), delimiter=',', dtype=int) - 1
Io = I0 - I0.mean(0); Io = Io / np.sqrt((Io ** 2).sum(0)); SIo = Sigma @ Io; vo = (Io * SIo).sum(0)
def sim_perm(p):
    Ip = Io[p]                                   # centring/normalising commutes with row permutation
    return (SIo * Ip).sum(0) / np.sqrt(vo * (Ip * (Sigma @ Ip)).sum(0))
# validation: direct voxel-level for 3 sweetspots, seed 20260423 shuffle
p0 = np.random.default_rng(20260423).permutation(250); fast = sim_perm(p0)
for j in (0, 500, 999):
    a = Fn @ Io[:, j]; b = Fn @ Io[p0, j]; print('VALIDATION sweetspot %d: direct r=%.8f  250-space r=%.8f' % (j + 1, np.corrcoef(a, b)[0, 1], fast[j]), flush=True)
r = np.array([sim_perm(p) for p in perms]).astype(np.float32)        # nPerm x 1000
np.savez_compressed(os.path.join(nulldir, 'rmap_original_vs_permuted_r.npz'), r=r)
x = r.ravel(); q = lambda a: np.percentile(a, [2.5, 25, 50, 75, 97.5])
L = ['nPerm=%d x 1000 sweetspots = %d signed r values' % (r.shape[0], x.size),
     'pooled r: median %.3f | IQR %.3f to %.3f | 2.5%%-97.5%%: %.3f to %.3f | mean %.3f' % (q(x)[2], q(x)[1], q(x)[3], q(x)[0], q(x)[4], x.mean()),
     'fraction r>0: %.3f | r>0.5: %.3f | r>0.8: %.3f | r<-0.5: %.3f' % ((x > 0).mean(), (x > .5).mean(), (x > .8).mean(), (x < -.5).mean()),
     'per-permutation median r across sweetspots: median %.3f, 2.5-97.5%%: %.3f to %.3f' % (np.median(np.median(r, 1)), *np.percentile(np.median(r, 1), [2.5, 97.5])),
     'per-sweetspot median r across permutations: median %.3f, range %.3f to %.3f' % (np.median(np.median(r, 0)), np.median(r, 0).min(), np.median(r, 0).max())]
open(os.path.join(nulldir, 'rmap_similarity_summary.txt'), 'w').write('\n'.join(L) + '\n'); print('\n'.join(L))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
ax[0].hist(x, bins=100, color='#4C72B0'); ax[0].axvline(np.median(x), color='k', ls='--'); ax[0].set_xlabel('voxelwise r (original vs permuted RMAP)'); ax[0].set_ylabel('count (5000 x 1000)')
ax[1].hist(np.median(r, 1), bins=60, color='#55A868'); ax[1].set_xlabel('median r across 1000 sweetspots, per permutation'); ax[1].set_ylabel('permutations')
plt.tight_layout(); plt.savefig(os.path.join(nulldir, 'rmap_original_vs_permuted_r.png'), dpi=150)
