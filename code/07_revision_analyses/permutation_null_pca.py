"""Permutation null for the RMAP PCA (fast exact version of rmap_pca.py).

RMAP(v,s) = Fn(v,:) @ I(:,s), Fn = row-centred, row-normalised FC (finite voxels).
Voxelwise covariance of FC is Sigma (250x250), so for ANY permutation of the VTA
labels everything needed is exact in 250-space:
  covariance of z-scored RMAP columns  = D^-1/2 I' Sigma I D^-1/2        (1000x1000)
  PC score map k                       = (Fn - m) @ M[:,k],  M = I D^-1/2 W
  voxelwise corr of two PC maps        = M_a' Sigma M_b / (norms)
No 902629 x 1000 matrix is ever formed. Validated against rmap_pca.py.

usage: python permutation_null_pca.py <outdir> <nPerm=100> <seed0=1000> [nPC=10]
"""
import os, sys, numpy as np, scipy.io as sio

# USER SETTING: set the environment variable RMAP_ROOT to the project folder holding SW_IMPRV/ and FC/ (README section 3)
ROOT = os.environ.get('RMAP_ROOT', '')
if not ROOT: sys.exit('Set the RMAP_ROOT environment variable first (README section 3).')
FC_MAT = ROOT + '/FC/GSP 1000 (Yeo 2011)_Full Set (Yeo 2011)/Fz_RENAME/FC_col.mat'
outdir = sys.argv[1]; nPerm = int(sys.argv[2]) if len(sys.argv) > 2 else 100
seed0 = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
nPC = int(sys.argv[4]) if len(sys.argv) > 4 else 10
os.makedirs(outdir, exist_ok=True)

aaR = sio.loadmat(ROOT + '/SW_IMPRV/Right/aa_R.mat', squeeze_me=True, struct_as_record=False)['aa_R']
aaL = sio.loadmat(ROOT + '/SW_IMPRV/Left/aa_L.mat', squeeze_me=True, struct_as_record=False)['aa_L']
I0 = np.empty((250, 1000))
for j in range(1000):
    I0[:, j] = (sio.loadmat(ROOT + '/SW_IMPRV/Right/' + aaR[j].name)['I'].ravel() +
                sio.loadmat(ROOT + '/SW_IMPRV/Left/' + aaL[j].name)['I'].ravel()) / 2

FC = sio.loadmat(FC_MAT)['FC_col']
Fc = FC - FC.mean(1, keepdims=True); den = np.sqrt((Fc ** 2).sum(1)); good = den > 0
Fn = Fc[good] / den[good, None]; del FC, Fc
n = Fn.shape[0]; m = Fn.mean(0); Fz = Fn - m
Sigma = (Fz.T @ Fz) / (n - 1)           # 250 x 250 voxelwise covariance of Fn
print('finite voxels', n, flush=True)

def pca_perm(perm):
    I = I0[perm]; I = I - I.mean(0); I = I / np.sqrt((I ** 2).sum(0))
    v = np.einsum('ks,kl,ls->s', I, Sigma, I)          # per-RMAP variance over voxels
    Dm = 1 / np.sqrt(v)
    C = (I.T @ Sigma @ I) * Dm[:, None] * Dm[None, :]; C = (C + C.T) / 2
    lat, U = np.linalg.eigh(C); o = np.argsort(lat)[::-1]; lat = np.maximum(lat[o], 0); U = U[:, o]
    for k in range(nPC):
        if U[np.argmax(np.abs(U[:, k])), k] < 0: U[:, k] = -U[:, k]
    M = I @ (U[:, :nPC] * Dm[:, None])                 # 250 x nPC: score map = Fz @ M
    return 100 * lat / lat.sum(), M, U[:, :nPC]

def gram(Ma, Mb): return Ma.T @ Sigma @ Mb            # (n-1)-scaled covariance of score maps

def sim(Ma, Mb):
    G = gram(Ma, Mb); na = np.sqrt(np.diag(gram(Ma, Ma))); nb = np.sqrt(np.diag(gram(Mb, Mb)))
    return G / na[:, None] / nb[None, :]                # rows a, cols b

def overlap(Mref, Mspan, K):
    """fraction of each Mref map's variance inside span of Mspan[:, :K] score maps"""
    Ms = Mspan[:, :K]; Gs = gram(Ms, Ms); c = gram(Ms, Mref)
    return np.einsum('ik,ik->k', c, np.linalg.solve(Gs, c)) / np.diag(gram(Mref, Mref))

# ---- real (identity) ----
exp0, M0, W0 = pca_perm(np.arange(250))

# ---- validate vs the two earlier full-voxel runs ----
import nibabel as nib
for tag, seed in [('identity_control', None), ('shuffle_seed20260423', 20260423)]:
    perm = np.arange(250) if seed is None else np.random.default_rng(seed).permutation(250)
    e, M, _ = pca_perm(perm)
    ref = sio.loadmat(f'{ROOT}/RMAPS/Shuffled_PCA/{tag}/PCA_results_py.mat')['explained'].ravel()
    mp = [np.nan_to_num(nib.load(f'{ROOT}/RMAPS/Shuffled_PCA/{tag}/Shuffled_PC{k}.nii').get_fdata().ravel(order='F')) for k in (1, 2, 3)]
    ps = [(Fz @ M[:, k - 1]) for k in (1, 2, 3)]
    full = np.zeros(902629)
    rr = []
    for k in range(3):
        full[:] = 0; full[good] = ps[k]
        rr.append(np.corrcoef(full[good], mp[k][good])[0, 1])
    print(f'VALIDATION {tag}: max|explained diff| PC1-10 = {np.abs(e[:10]-ref[:10]).max():.2e}; map r PC1-3 = {np.round(rr,6)}', flush=True)

# ---- null ----
perms = np.array([np.random.default_rng(seed0 + i).permutation(250) for i in range(1, nPerm + 1)])
np.savetxt(os.path.join(outdir, 'perm_matrix_1based.csv'), perms + 1, fmt='%d', delimiter=',')
EXP = np.zeros((nPerm, 50)); R = np.zeros((nPerm, nPC, nPC)); OV3 = np.zeros((nPerm, nPC)); OV5 = np.zeros((nPerm, nPC))
Ms = []
for i, p in enumerate(perms):
    e, M, _ = pca_perm(p); Ms.append(M); EXP[i] = e[:50]
    R[i] = sim(M0, M)                                   # rows real PC k, cols perm PC j (signed)
    OV3[i] = overlap(M0, M, 3); OV5[i] = overlap(M0, M, 5)
# perm-vs-perm baseline: how similar are two unrelated shuffles? (i vs i+1)
RPP = np.array([sim(Ms[i], Ms[(i + 1) % nPerm]) for i in range(nPerm)])
OV3pp = np.array([overlap(Ms[i], Ms[(i + 1) % nPerm], 3) for i in range(nPerm)])
np.savez_compressed(os.path.join(outdir, 'null_stats.npz'), exp_real=exp0[:50], exp_null=EXP, R_real_vs_null=R,
                    ov3=OV3, ov5=OV5, R_null_vs_null=RPP, ov3_null_vs_null=OV3pp, perms=perms + 1)

# ---- summary ----
A = np.abs(R); diag = np.array([A[:, k, k] for k in range(nPC)]).T            # matched-by-number |r|
best = A.max(2)                                                               # best |r| over perm PC1-nPC
Dpp = np.abs(np.array([np.diag(x) for x in RPP]))
f = lambda x: '%5.2f [%4.2f-%4.2f]' % (np.median(x), np.percentile(x, 2.5), np.percentile(x, 97.5))
lines = ['PC | real expl%% | null expl%% median [2.5-97.5] | p(null>=real) | matched |r| real-vs-null | matched |r| null-vs-null | ov3 real-vs-null']
for k in range(nPC):
    p = (1 + (EXP[:, k] >= exp0[k]).sum()) / (nPerm + 1)
    lines.append('%2d | %6.2f | %s | %.3f | %s | %s | %s' % (k + 1, exp0[k], f(EXP[:, k]), p, f(diag[:, k]), f(Dpp[:, k]), f(OV3[:, k])))
c3 = EXP[:, :3].sum(1); lines.append('PC1-3 cumulative: real %.2f, null median %.2f [%.2f-%.2f], p(null>=real)=%.3f' %
    (exp0[:3].sum(), np.median(c3), *np.percentile(c3, [2.5, 97.5]), (1 + (c3 >= exp0[:3].sum()).sum()) / (nPerm + 1)))
open(os.path.join(outdir, 'summary.txt'), 'w').write('\n'.join(lines) + '\n'); print('\n'.join(lines))
