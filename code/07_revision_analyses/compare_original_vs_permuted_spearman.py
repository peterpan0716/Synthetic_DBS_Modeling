"""Spearman r between each ORIGINAL RMAP (sweetspot s) and its RMAP after a shared VTA-label permutation,
for the first nPerm permutations of a saved null run. Spearman is computed over a fixed random sample of
nVox finite voxels (default 30,000 of 285,903; SE <= ~0.006), validated against full-voxel Spearman.
usage: python compare_original_vs_permuted_spearman.py <null_dir> <nPerm=1000> <nVox=30000>
"""
import sys, os, numpy as np
from concurrent.futures import ThreadPoolExecutor
from scipy.stats import spearmanr
nulldir = sys.argv[1]; nPerm = int(sys.argv[2]) if len(sys.argv) > 2 else 1000; nVoxS = int(sys.argv[3]) if len(sys.argv) > 3 else 30000
_nPerm, _nVoxS = nPerm, nVoxS   # the exec'd null script overwrites nPerm from its own argv
import tempfile; sys.argv = ['x', os.path.join(tempfile.gettempdir(), 'unused_rmap_sp'), '1', '1000', '10']
import os; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'permutation_null_pca.py')).read().split('# ---- real (identity)')[0])
nPerm, nVoxS = _nPerm, _nVoxS
perms = (np.loadtxt(os.path.join(nulldir, 'perm_matrix_1based.csv'), delimiter=',', dtype=int) - 1)[:nPerm]
Io = I0 - I0.mean(0); Io = Io / np.sqrt((Io ** 2).sum(0))
rng = np.random.default_rng(12345); sel = np.sort(rng.choice(n, nVoxS, replace=False)); Fs = Fn[sel]
def ranks(R):
    o = np.argsort(R, axis=0); rk = np.empty_like(o, dtype=np.float64); rk[o, np.arange(R.shape[1])[None, :]] = np.arange(R.shape[0])[:, None]
    rk -= rk.mean(0); return rk / np.sqrt((rk ** 2).sum(0))
RK0 = ranks(Fs @ Io)
def work(p): return (ranks(Fs @ Io[p]) * RK0).sum(0).astype(np.float32)
if __name__ == '__main__':
    # validation vs full-voxel scipy Spearman (first perm, 4 sweetspots)
    for j in (0, 300, 600, 999):
        full = spearmanr(Fn @ Io[:, j], Fn @ Io[perms[0], j]).correlation
        print('VALIDATION perm1 sweetspot %d: full-voxel Spearman %.4f | %d-voxel sample %.4f' % (j + 1, full, nVoxS, work(perms[0])[j]), flush=True)
    # threads, not fork: forking after the parent used Accelerate BLAS deadlocks on macOS
    with ThreadPoolExecutor(10) as ex: r = np.array(list(ex.map(work, list(perms))))   # nPerm x 1000
    np.savez_compressed(os.path.join(nulldir, 'rmap_original_vs_permuted_spearman_%dperm.npz' % nPerm), r=r)
    x = r.ravel(); q = np.percentile(x, [2.5, 25, 50, 75, 97.5])
    L = ['Spearman r, original vs shuffled RMAP, %d perms x 1000 RMAPs (%d-voxel sample)' % (nPerm, nVoxS),
         'pooled: median %.3f | IQR %.3f to %.3f | 2.5-97.5%%: %.3f to %.3f | frac r>0 %.3f' % (q[2], q[1], q[3], q[0], q[4], (x > 0).mean())]
    for t in (0, .3, .5, .8): L.append('pooled P(r >= %.1f) = %.4f' % (t, (x >= t).mean()))
    med = np.median(r, 0); L.append('per-RMAP median r across %d shuffles: median %.3f, range %.3f to %.3f' % (nPerm, np.median(med), med.min(), med.max()))
    pu = (1 + (r >= 0).sum(0)) / (nPerm + 1); pl = (1 + (r <= 0).sum(0)) / (nPerm + 1)
    L.append('per-RMAP one-tailed empirical P(r_shuf >= 0): median %.3f; RMAPs with P<0.05: %d / 1000' % (np.median(pu), (pu < .05).sum()))
    L.append('per-RMAP one-tailed empirical P(r_shuf <= 0): median %.3f; RMAPs with P<0.05: %d / 1000' % (np.median(pl), (pl < .05).sum()))
    open(os.path.join(nulldir, 'rmap_spearman_summary_%dperm.txt' % nPerm), 'w').write('\n'.join(L) + '\n'); print('\n'.join(L))
    import csv
    with open(os.path.join(nulldir, 'rmap_spearman_per_RMAP_%dperm.csv' % nPerm), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['row_in_RMAP_SW_col', 'sweetspot_file', 'median_r', 'mean_r', 'p2.5', 'p97.5', 'frac_r_gt0', 'P_r_ge_0', 'P_r_ge_0.5', 'P_r_ge_0.8'])
        for j in range(1000):
            c = r[:, j]; w.writerow([j + 1, aaR[j].name.replace('_Imprv_REV.mat', ''), '%.4f' % np.median(c), '%.4f' % c.mean(), '%.4f' % np.percentile(c, 2.5), '%.4f' % np.percentile(c, 97.5),
                                     '%.3f' % (c > 0).mean(), '%.4f' % ((1 + (c >= 0).sum()) / (nPerm + 1)), '%.4f' % ((1 + (c >= .5).sum()) / (nPerm + 1)), '%.4f' % ((1 + (c >= .8).sum()) / (nPerm + 1))])
