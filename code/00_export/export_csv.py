"""Export the synthetic data in data/ to plain CSV (no MATLAB needed to read them).

usage:  python export_csv.py            (run from anywhere; paths are relative to this file)
writes: data/csv/sweetspot_centroids_MNI.csv
        data/csv/improvement_scores_{right,left,bilateral_mean}.csv   (250 VTAs x 1000 sweet-spots)
        data/csv/vta_order.csv
        data/csv/pca_explained_variance.csv
        data/csv/pca_sweetspot_loadings_PC1-PC4.csv

Ordering conventions (all from MATLAB dir(), i.e. lexical: 1, 10, 100, 1000, 101, ...):
  * sweet-spot j (column j) = row j of SW/*/aa_SW.mat = aa_R / aa_L = mean_XYZmm_col_*
  * VTA k (row k of every improvement vector) = row k of VTAS/aa_VTA_l.mat / aa_VTA_r.mat
    = the file comb_vta_<k>.nii (NOT row k of VTAS/Combined/aa.mat; see note at vta_order.csv below).
The CSVs carry the numeric IDs explicitly so the lexical order does not need to be reproduced.
"""
import os, re, csv, numpy as np, scipy.io as sio

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data')
OUT = os.path.join(D, 'csv'); os.makedirs(OUT, exist_ok=True)
L = lambda p, k: sio.loadmat(os.path.join(D, p), squeeze_me=True, struct_as_record=False)[k]
num = lambda s, pat: int(re.findall(pat, s)[0])

aaR = L('improvement_scores/Right/aa_R.mat', 'aa_R'); aaL = L('improvement_scores/Left/aa_L.mat', 'aa_L')
swR = L('sweetspots/Right/aa_SW.mat', 'aa_SW')
sw_id = [num(a.name, r'SW_(\d+)') for a in aaR]
assert sw_id == [num(a.name, r'SW_(\d+)') for a in aaL] == [num(a.name, r'SW_(\d+)') for a in swR]

vl = L('vtas/aa_VTA_l.mat', 'aa_VTA_l'); vr = L('vtas/aa_VTA_r.mat', 'aa_VTA_r'); vc = L('vtas/Combined/aa.mat', 'aa')
vta_id = [num(a.name, r'(\d+)') for a in vl]
assert vta_id == [num(a.name, r'(\d+)') for a in vr] == [num(a.name, r'(\d+)') for a in vc]

# sweet-spot centroids (MNI mm); left = native sampled side, right = non-linear L->R flip
cR = sio.loadmat(os.path.join(D, 'sweetspots/Right/mean_XYZmm_col_R.mat'))['mean_XYZmm_col']
cL = sio.loadmat(os.path.join(D, 'sweetspots/Left/mean_XYZmm_col_L.mat'))['mean_XYZmm_col']
with open(os.path.join(OUT, 'sweetspot_centroids_MNI.csv'), 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['column_index', 'sweetspot_id', 'L_x', 'L_y', 'L_z', 'R_x', 'R_y', 'R_z'])
    for j in range(len(sw_id)): w.writerow([j + 1, sw_id[j], *np.round(cL[j], 4), *np.round(cR[j], 4)])

# NOTE: combine_bilateral_vtas.m named its outputs by loop index over the lexically ordered aa_VTA_l, so
# comb_vta_<k> has the geometry of l_vta_<vta_id[k-1]>.  Improvement-score row k therefore belongs to
# l_vta_<vta_id[k]> / r_vta_<vta_id[k]> / comb_vta_<k>.  The FC matrix (Fz_RENAME/FC_col.mat) column k
# was built from comb_vta_<vta_id[k]>, i.e. a DIFFERENT VTA for most k (verified: centroids + r=1.0 maps).
with open(os.path.join(OUT, 'vta_order.csv'), 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['row_index', 'vta_id', 'left_file', 'right_file', 'combined_file_same_geometry',
                                   'FC_col_column_k_source_file'])
    for k in range(len(vta_id)): w.writerow([k + 1, vta_id[k], vl[k].name, vr[k].name, 'comb_vta_%d.nii' % (k + 1), vc[k].name])

IR = np.column_stack([sio.loadmat(os.path.join(D, 'improvement_scores/Right', a.name))['I'].ravel() for a in aaR])
IL = np.column_stack([sio.loadmat(os.path.join(D, 'improvement_scores/Left', a.name))['I'].ravel() for a in aaL])
for tag, X in [('right', IR), ('left', IL), ('bilateral_mean', (IR + IL) / 2)]:   # R-maps used bilateral_mean
    with open(os.path.join(OUT, 'improvement_scores_%s.csv' % tag), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['vta_id'] + ['SW_%d' % s for s in sw_id])
        for k in range(X.shape[0]): w.writerow([vta_id[k]] + ['%.6g' % v for v in X[k]])

P = sio.loadmat(os.path.join(D, 'pca/PCA_results_py.mat'))
e = P['explained'].ravel(); coeff = P['coeff']; lat = P['latent'].ravel()
with open(os.path.join(OUT, 'pca_explained_variance.csv'), 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['PC', 'eigenvalue', 'percent_explained', 'cumulative_percent'])
    for k in range(50): w.writerow([k + 1, '%.6g' % lat[k], '%.4f' % e[k], '%.4f' % e[:k + 1].sum()])
with open(os.path.join(OUT, 'pca_sweetspot_loadings_PC1-PC4.csv'), 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['column_index', 'sweetspot_id', 'PC1', 'PC2', 'PC3', 'PC4'])
    for j in range(len(sw_id)): w.writerow([j + 1, sw_id[j], *['%.6g' % v for v in coeff[j, :4]]])
print('wrote CSVs to', os.path.abspath(OUT)); print('PC1-3 %%: %s  cumulative %.2f' % (np.round(e[:3], 2), e[:3].sum()))
