% check_pca_loadings.m -- check of the z-scoring and loadings used for the manuscript PCA (Jun 2024).
% Input: RMAP_SW_col.mat (902,629 voxels x 1,000 R-maps; not shared because of size).
% The loadings / explained variance from this PCA are shared as data/pca/loadings_06272024.mat and
% data/pca/PCA_explained_06272024.mat. code/05_pca/rmap_pca.py reproduces them without MATLAB.

% Run from the folder holding RMAP_SW_col.mat. <-- add: cd(<that folder>)
% Writes zscored_data_06272024.mat (the z-scored R-maps used for the paper PCA; read by
% code/06_figures/figS1_thresholding/threshold_sensitivity_pca.m).

% load the raw R-maps, z-score them and check the z-scoring
load('RMAP_SW_col.mat')

GaranceZscoredData = ea_nanzscore(RMAP_SW_col');

figure, hist(mean(GaranceZscoredData, 'omitnan')) % now this is correct for mine
figure, hist(std(GaranceZscoredData, 'omitnan')) % idem

% Now running PCA
varnames = cell(1, size(GaranceZscoredData, 2));   % assign random names 
[varnames{1:end}] = deal('x'); 
ea_get_PCA_graphs(RMAP_SW_col', varnames, 'pcaresults') % this function z-scores data for us
% if you check the loading graph now, it seems like loadings are between 0 and 1
% NB: use set(gca, 'xlim', [0 20]) to show only first 20 PCs
% Let's confirm this by inspecting values... 

% so, running this instead should give same result (you can check)
% ea_get_PCA_graphs(GaranceZscoredData, varnames, 'pcaresults')

% now running PCA directly here to check loadings 
% code copied and pasted from ea_get_PCA_graphs
zscored_data = ea_nanzscore(RMAP_SW_col'); 
[coeff,score,latent,tsquared,explained,mu] = pca(zscored_data,'rows','complete');    

loadings = coeff .* repmat(sqrt(latent)', size(coeff,1), 1); 

% here we can confirm that loadings are indeed between 0 and 1
min(loadings(:))
max(loadings(:))
figure, hist(loadings(:))

% save outputs (file names as shared in data/pca/)
save('loadings_06272024.mat','loadings'); save('PCA_explained_06272024.mat','explained');
save('zscored_data_06272024.mat','zscored_data','-v7.3'); % input for Fig. S1 (threshold_sensitivity_pca.m)
