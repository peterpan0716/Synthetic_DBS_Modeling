# Investigating DBS Network Mapping using Synthetic Modeling — code and synthetic data

Code and synthetic data for Kim et al., *Investigating Deep Brain Stimulation Network Mapping using Synthetic Modeling* (Human Brain Mapping, under review).

The study uses only synthetic data. We placed 1,000 synthetic bilateral "sweet-spots" and 250 synthetic bilateral VTAs in the STN (DISTAL atlas, MNI ICBM 2009b), assigned synthetic improvement scores to each VTA for each sweet-spot, and computed one R-map per sweet-spot from a normative functional connectome (GSP 1000). We then ran PCA across the 1,000 R-maps.

This repository contains:
- every script in the pipeline,
- the generated coordinates (VTA and sweet-spot centroids),
- all synthetic improvement scores,
- the PCA results (eigenvalues and per-sweet-spot loadings).

It does not contain the NIfTI volumes: the 2 × 250 VTAs, the 2 × 1,000 sweet-spots and the 1,000 R-maps (tens of GB). They can be regenerated with the scripts below, or obtained from the corresponding author.

---

## 1. Pipeline overview

| Step | What it does | Script(s) | Output in this repo |
|---|---|---|---|
| 1 | Generate 250 synthetic VTAs in the left STN, flip them to the right, and combine each pair into a bilateral seed | `code/01_vta_generation/generate_vtas.m` (Step 1 calls `ea_gen_pseudovtas.m`), `combine_bilateral_vtas.m`, `extract_vta_centroids_[left|right].m` | `data/vtas/VTA_[L|R]_Centroids_MNI.csv` |
| 2 | Generate 1,000 synthetic sweet-spots: spheres of radius 4.15 mm smoothed with a 1.5 mm kernel, sampled in the left STN and flipped non-linearly to the right | `code/02_sweetspot_generation/generate_sweetspots.m`, `compute_sweetspot_centroids.m` | `data/sweetspots/`, `data/csv/sweetspot_centroids_MNI.csv` |
| 3 | Compute a synthetic improvement score for every VTA × sweet-spot pair | `code/03_improvement_scores/ea_gen_pseudoimprovements.m`, `compute_improvement_scores.m` | `data/improvement_scores/`, `data/csv/improvement_scores_*.csv` |
| 4 | Seed-based FC map for each of the 250 combined VTA seeds (Lead Connectome Mapper, GSP 1000); stack into `FC_col.mat`; voxel-wise Pearson correlation between the 250 FC maps and the 250 improvement scores, giving one R-map per sweet-spot | `code/04_rmap/run_fc_batch.m` → `lead_connectome_mapper_jobs/lcm_job_[unix|windows].m`; `build_fc_matrix.m` (builds `FC_col.mat`); `compute_rmaps.m` + `compute_rmap.m` | (NIfTIs not included) |
| 5 | Z-score each R-map across voxels, then PCA with voxels as observations and the 1,000 R-maps as variables (`pca(...,'rows','complete')` keeps the 285,903 brain voxels); write PC maps | Version used in the paper (June 2024): `code/05_pca/check_pca_loadings.m` (final block) with `ea_get_PCA_graphs.m` (Fig. 2 scree/cumulative plot). PC maps: "Writing PC maps" block of `pca_write_pc_maps.m`. Recommended standalone equivalent: `rmap_pca.py` / `.m` run with the identity permutation, which reproduces the June 2024 result exactly. | `data/pca/` (`PCA_results_py.mat`, `loadings_06272024.mat`, `PCA_explained_06272024.mat`), `data/csv/pca_*.csv` |
| 6 | Manuscript figures | `code/06_figures/` (see section 1b) | — |
| 7 | Analyses added in revision | `code/07_revision_analyses/` (see section 1b) | — |
| 0 | Export the `.mat` data to CSV | `code/00_export/export_csv.py` | `data/csv/` |

### 1b. Script for each manuscript figure and analysis

| Manuscript item | Script |
|---|---|
| Fig. 2: scree and cumulative variance | `05_pca/ea_get_PCA_graphs.m` (scree subplot), on the PCA from `05_pca/check_pca_loadings.m` |
| Fig. 3A: PC maps | `05_pca/pca_write_pc_maps.m` ("Writing PC maps" block) |
| Fig. 3B: PC loadings on the STN | `06_figures/fig3b_stn_loadings/plot_stn_loadings.m` (reads `data/pca/loadings_06272024.mat`; set `pc = 1, 2 or 3`) |
| Fig. 4: comparison with the Yeo 7 networks | `06_figures/fig4_yeo7_networks/compare_yeo7_networks.m` (T-test block) |
| Fig. 5: Neurosynth decoding | `06_figures/fig5_neurosynth/prepare_neurosynth_maps.m` + the Neurosynth web decoder |
| Fig. 6: PD response map | `06_figures/fig6_pd_map/correlate_pc_maps_pd.m` (spatial correlations), `regress_pd_on_pc_maps.m` (linear model), `reconstruct_pd_map.m` (reconstructed map). The PD map (Sobesky et al.) is not ours to redistribute; obtain it from Lead-DBS / the original authors. |
| Fig. S1: thresholding at 0.5–2 SD | `06_figures/figS1_thresholding/threshold_sensitivity_pca.m` (reads `zscored_data_06272024.mat`, written by `05_pca/check_pca_loadings.m`) |
| Fig. S2: dominant connectivity pattern | Not included in this release; available from the corresponding author. |
| Revision: PCA of the 250 VTA FC maps | `07_revision_analyses/vta_fc_pca.m`, `write_vta_fc_pc_maps.m`, `plot_vta_fc_pca_scree.m`, `check_fc_matrix_consistency.m` |
| Revision: VTA distance vs FC similarity | `07_revision_analyses/vta_distance_vs_fc_similarity.m`, `plot_vta_distance_vs_fc_similarity.m` |
| Revision: permutation null | `05_pca/rmap_pca.py` (single shuffle), `07_revision_analyses/permutation_null_pca.py` (5,000 shuffles), `compare_original_vs_permuted_spearman.py` / `compare_original_vs_permuted_pearson.py` |

### VTAs (step 1): what the code computes

`ea_gen_pseudovtas.m` works as follows:
- **Seed points:** it takes 250 seed points at regular steps through the voxel list of the left-STN mask. Because the voxel list is in MATLAB index order, VTA IDs run roughly inferior to superior: ID correlates with centroid *z* at r = 0.95.
- **Jitter:** each seed is moved by N(0, 0.5 mm) along each axis.
- **Amplitude:** drawn from N(2.5, 0.5) mA, truncated at 0.
- **E-field:** the Lead-DBS FastField standard e-field for a Medtronic 3389 lead, scaled to that amplitude.
- **Binary VTA:** the e-field thresholded at the Lead-DBS `fastfield_ethresh` preference (0.2 V/mm = 200 V/m by default).

The right-hemisphere VTAs (`r_vta_<id>`) are the left VTAs mirrored with Lead-DBS's non-linear left–right flip. `combine_bilateral_vtas.m` merges each left/right pair into one bilateral seed.

### Improvement scores (step 3): what the code computes

`ea_gen_pseudoimprovements.m` does the following for each sweet-spot *s* and VTA *v*:

1. It finds the VTA voxels that lie within 1.5 × the sweet-spot voxel size of any non-zero sweet-spot voxel, using a KD-tree nearest-neighbour search in MNI mm.
2. If there are none, the score is NaN. NaN scores are later set to 0, which acts as a neutral null.
3. Otherwise the raw score is Σ (sweet-spot intensity × VTA value) over those voxels, divided by Σ VTA value over the remaining VTA voxels.

The non-zero raw scores are then:
- Gaussianized (`ea_normal`, Lead-DBS),
- shifted so their minimum is 0,
- rescaled to 0–100 by dividing by the maximum across all sweet-spots.

Each side is computed separately: left VTAs against left sweet-spots, and right against right. The R-maps use the bilateral mean `I = (I_R + I_L)/2`, which is the file `improvement_scores_bilateral_mean.csv`.

---

## 2. Data dictionary

All coordinates are in MNI ICBM 2009b NLIN ASYM space, in mm.

### `data/csv/` (plain text, recommended)
| File | Contents |
|---|---|
| `sweetspot_centroids_MNI.csv` | 1,000 rows: `column_index`, `sweetspot_id`, left centroid (`L_x,L_y,L_z`), right centroid (`R_x,R_y,R_z`). Each centroid is the mean of the voxels in the smoothed sphere. |
| `vta_order.csv` | 250 rows: VTA ID, the matching left and right VTA files, the combined seed with the same geometry, and the combined seed stored in column *k* of `FC_col.mat` |
| `improvement_scores_right.csv`, `_left.csv`, `_bilateral_mean.csv` | 250 rows (VTAs) × 1,000 columns (sweet-spots). Header `SW_<id>`; first column `vta_id`. |
| `pca_explained_variance.csv` | Eigenvalue, % and cumulative % explained for PCs 1–50 |
| `pca_sweetspot_loadings_PC1-PC4.csv` | PCA coefficients (`coeff`, unit-norm eigenvectors from `PCA_results_py.mat`) of each sweet-spot's R-map on PCs 1–4. Fig. 3B plots the scaled loadings in `data/pca/loadings_06272024.mat` (`coeff .* sqrt(latent)'`), which have the same pattern (r = 1 per PC) but a different scale. |

### `data/vtas/`
`VTA_[L|R]_Centroids_MNI.csv/.mat` (VTA ID, file name, centroid, number of voxels); `aa_VTA_[l|r].mat` and `Combined/aa.mat` (VTA file order).

### `data/sweetspots/`
`mean_XYZmm_col_[L|R].mat` (1000 × 3 centroids, mm); `mean_XYZvox_col_R.mat` (voxel space); `aa_SW.mat` (file order).

### `data/improvement_scores/`
Original MATLAB outputs: `[l|r]_SW_<id>_Kernel_15_Imprv_REV.mat`, each holding variable `I` (250 × 1). `aa_R.mat` and `aa_L.mat` give the sweet-spot order.

### `data/pca/loadings_06272024.mat`, `PCA_explained_06272024.mat`
The PCA used in the manuscript (June 2024): loadings (`coeff .* sqrt(latent)'`, 1000 sweet-spots × 1000 PCs, all within ±1) and % variance explained.

### `data/pca/PCA_results_py.mat`
Output of `rmap_pca.py` run with the identity permutation, which is the real data. Its explained variance is identical to `PCA_explained_06272024.mat`. It contains:
- `coeff` (1000 × 1000), `latent`, `explained`,
- the per-R-map voxel mean and SD used for z-scoring,
- the number of finite voxels (285,903).

### Ordering conventions
The MATLAB index files (`aa_*.mat`) list files in `dir()` order, which is lexical: 1, 10, 100, 1000, 101, …

- **Sweet-spots:** column *j* of every score matrix is row *j* of `aa_R`, `aa_L`, `aa_SW` and `mean_XYZmm_col_*`.
- **VTAs:** row *k* of every improvement vector is row *k* of `aa_VTA_l` / `aa_VTA_r`, i.e. files `l_vta_<id>` / `r_vta_<id>` with `id` = the *k*-th entry in lexical order. `combine_bilateral_vtas.m` names its output by loop index, so the combined seed with the same geometry is `comb_vta_<k>.nii` (plain *k*, not *id*). `vta_order.csv` lists all three names per row.
- **FC matrix:** column *k* of `FC_col.mat` holds the FC map of the *k*-th file in `data/vtas/Combined/aa.mat` (lexical order of `comb_vta_<n>.nii`); `vta_order.csv` lists that file for every *k* (`FC_col_column_k_source_file`).

The CSV files store the numeric IDs explicitly, so readers do not need to reproduce the lexical order.

---

## 3. Requirements

- MATLAB (R2020b or later) with the Statistics and Machine Learning Toolbox
- [Lead-DBS](https://www.lead-dbs.org), which includes SPM12. The scripts were written against Lead-DBS 2.6 "classic"; the batch jobs reference `leaddbs_2_6_classic`. Used for:
  - VTA modelling (FastField standard e-field, see step 1),
  - Lead Connectome Mapper (functional connectivity),
  - the DISTAL atlas,
  - `ea_flip_lr_nonlinear`, `ea_spherical_roi` and `ea_normal`.
- Normative connectome: GSP 1000 (Yeo 2011) "Full Set", as distributed for Lead-DBS / Lead Connectome Mapper.
- Python ≥ 3.8 with `numpy`, `scipy`, `nibabel` and `matplotlib`, for steps 5, 7 and 0.

**Paths.** The scripts contain no hard-coded paths. Each script that reads or writes project files starts with a **USER SETTINGS** block. Fill in the variable there; the script stops with an error until you do.

| Variable | Set it to |
|---|---|
| `RMAP_ROOT` (`root` in `rmap_pca.m`) | Project folder holding `VTAS/`, `SW/`, `SW_IMPRV/` and `FC/` (the folders the pipeline writes) |
| `MASK_DIR` | Folder holding the binarised DISTAL STN masks `lh_STN_bin.nii` and `rh_STN_bin.nii` |
| `FC_DIR` (`build_fc_matrix.m`) | Folder holding the 250 Fisher-z FC maps written by Lead Connectome Mapper |
| `DATA_DIR` (Fig. 3B script) | This repository's `data/` folder |

The Python scripts read the project folder from the `RMAP_ROOT` environment variable. Lead-DBS must be on the MATLAB path: lines marked `<-- add:` say where to add it. The Lead Connectome Mapper jobs locate Lead-DBS and its connectome folder themselves (`ea_getearoot`, `ea_space`). A few scripts are run from the folder holding their inputs, as their header comments state.

**Random seeds.** The VTA and sweet-spot generators were run without a fixed seed. Re-running them gives a new set of locations, so use the shipped coordinates and scores to reproduce the paper exactly.

---

## 4. Reproducing the main results

```bash
export RMAP_ROOT="<your project folder>"   # needed by the two PCA scripts
python code/00_export/export_csv.py                              # CSVs from the shipped .mat files
python code/05_pca/rmap_pca.py out/identity identity     # PCA of the real R-maps (needs FC_col.mat)
python code/07_revision_analyses/permutation_null_pca.py out/null 5000 1000   # permutation null
```

`FC_col.mat` is the 902,629 voxels × 250 VTAs matrix of Fisher-z functional connectivity, built from the combined VTA seeds with the GSP 1000 connectome. Regenerate it from the VTAs with Lead-DBS (Lead Connectome Mapper), or ask the corresponding author.

Expected result: the first three PCs explain **56.72 %, 29.50 % and 9.53 %** of the variance (95.76 % cumulative); PC4 explains 1.63 %.


## 5. Contact

Questions and requests for the NIfTI files should go to the corresponding author listed in the manuscript.

## 6. License

The code and synthetic data in this repository are released under the MIT License; see [`LICENSE`](LICENSE).
