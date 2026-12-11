"""Shuffled-outcome RMAP PCA (Python twin of rmap_pca.m).

RMAP_perm(v,s) = corr(FC_col(v,:)', I_s(perm)), I_s = (I_R + I_L)/2, one shared
permutation of the 250 VTA labels for all 1000 sweetspots (perm=identity is the
positive control and reproduces RMAP_SW_col). Each RMAP column is z-scored over
finite voxels, then PCA (voxels = observations, 1000 variables), no thresholding.
The 902629 x 1000 matrix is never stored: three block passes (stats, covariance,
scores).

usage: python rmap_pca.py <outdir> <seed|identity> [nPC=10]
"""
import os, sys, numpy as np, scipy.io as sio, nibabel as nib

# USER SETTING: set the environment variable RMAP_ROOT to the project folder holding SW_IMPRV/ and FC/ (README section 3)
ROOT = os.environ.get('RMAP_ROOT', '')
if not ROOT: sys.exit('Set the RMAP_ROOT environment variable first (README section 3).')
FC_MAT = ROOT + '/FC/GSP 1000 (Yeo 2011)_Full Set (Yeo 2011)/Fz_RENAME/FC_col.mat'
REF_NII = ROOT + '/FC/GSP 1000 (Yeo 2011)_Full Set (Yeo 2011)/Fz/comb_vta_1_func_seed_AvgR_Fz.nii'
BLOCK = 20000

outdir, mode = sys.argv[1], sys.argv[2]
nPC = int(sys.argv[3]) if len(sys.argv) > 3 else 10
os.makedirs(outdir, exist_ok=True)

# ---- permutation (saved so the MATLAB script uses the identical one)
if mode == 'identity':
    perm = np.arange(250)
else:
    perm = np.random.default_rng(int(mode)).permutation(250)
np.savetxt(os.path.join(outdir, 'perm_1based.csv'), perm + 1, fmt='%d')

# ---- improvement scores, 250 x 1000, columns in aa_R order (same as RMAP_SW_col)
aaR = sio.loadmat(ROOT + '/SW_IMPRV/Right/aa_R.mat', squeeze_me=True, struct_as_record=False)['aa_R']
aaL = sio.loadmat(ROOT + '/SW_IMPRV/Left/aa_L.mat', squeeze_me=True, struct_as_record=False)['aa_L']
I = np.empty((250, 1000))
for j in range(1000):
    I[:, j] = (sio.loadmat(ROOT + '/SW_IMPRV/Right/' + aaR[j].name)['I'].ravel() +
               sio.loadmat(ROOT + '/SW_IMPRV/Left/' + aaL[j].name)['I'].ravel()) / 2
I = I[perm, :]                       # shuffle VTA labels, same perm for every sweetspot
I = I - I.mean(0)
I = I / np.sqrt((I ** 2).sum(0))     # unit-norm columns -> corr = Fn @ I

FC = sio.loadmat(FC_MAT)['FC_col']   # 902629 x 250
nVox = FC.shape[0]
blocks = [(lo, min(nVox, lo + BLOCK)) for lo in range(0, nVox, BLOCK)]

def rmap_block(lo, hi):
    F = FC[lo:hi]
    Fc = F - F.mean(1, keepdims=True)
    den = np.sqrt((Fc ** 2).sum(1))
    good = den > 0                   # constant voxel -> NaN, as MATLAB corr
    R = np.full((hi - lo, 1000), np.nan)
    R[good] = (Fc[good] / den[good, None]) @ I
    return R, good

# pass 1: mask + per-column mean/std over finite voxels
good_all = np.zeros(nVox, bool); s1 = np.zeros(1000); n = 0
for lo, hi in blocks:
    R, g = rmap_block(lo, hi); good_all[lo:hi] = g
    s1 += R[g].sum(0); n += g.sum()
mu = s1 / n
s2 = np.zeros(1000)
for lo, hi in blocks:
    R, g = rmap_block(lo, hi); s2 += ((R[g] - mu) ** 2).sum(0)
sd = np.sqrt(s2 / (n - 1))

# pass 2: covariance of z-scored columns
C = np.zeros((1000, 1000)); zs = np.zeros(1000)
for lo, hi in blocks:
    R, g = rmap_block(lo, hi); Z = (R[g] - mu) / sd
    C += Z.T @ Z; zs += Z.sum(0)
zm = zs / n
C = (C - n * np.outer(zm, zm)) / (n - 1); C = (C + C.T) / 2
latent, U = np.linalg.eigh(C)
o = np.argsort(latent)[::-1]; latent = np.maximum(latent[o], 0); coeff = U[:, o]
for k in range(1000):               # sign rule: largest |loading| positive
    if coeff[np.argmax(np.abs(coeff[:, k])), k] < 0:
        coeff[:, k] = -coeff[:, k]
explained = 100 * latent / latent.sum()
loadings = coeff * np.sqrt(latent)[None, :]

# pass 3: scores for first nPC components, written to the 91x109x91 grid
vol = np.full((nVox, nPC), np.nan, dtype=np.float32)
W = coeff[:, :nPC]
for lo, hi in blocks:
    R, g = rmap_block(lo, hi); Z = (R[g] - mu) / sd
    sc = np.full((hi - lo, nPC), np.nan); sc[g] = (Z - zm) @ W
    vol[lo:hi] = sc
ref = nib.load(REF_NII)
for k in range(nPC):
    img = nib.Nifti1Image(vol[:, k].reshape(ref.shape, order='F'), ref.affine)
    img.set_data_dtype(np.float32)
    nib.save(img, os.path.join(outdir, 'Shuffled_PC%d.nii' % (k + 1)))

sio.savemat(os.path.join(outdir, 'PCA_results_py.mat'),
            dict(coeff=coeff, latent=latent, explained=explained, perm=perm + 1,
                 col_mean=mu, col_std=sd, nFiniteVoxels=n), do_compression=True)
print('finite voxels %d / %d' % (n, nVox))
print('loadings range [%.4f, %.4f]' % (loadings.min(), loadings.max()))
print('explained % PC1-10:', np.round(explained[:10], 3))
