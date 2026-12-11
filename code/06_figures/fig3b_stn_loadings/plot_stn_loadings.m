%% PC Loading Mapping Figures
% Min JAe Kim 

%% ===== USER SETTINGS (edit before running) =====
% DATA_DIR: this repository's data/ folder
DATA_DIR = '';  % <-- add the full path here (see README section 3)
if isempty(DATA_DIR), error('Set DATA_DIR in the USER SETTINGS block of this file.'); end
%% ================================================
r_coor=load(fullfile(DATA_DIR,'sweetspots','Right','mean_XYZmm_col_R.mat'));
r_coor=r_coor.mean_XYZmm_col;

l_coor=load(fullfile(DATA_DIR,'sweetspots','Left','mean_XYZmm_col_L.mat'));
l_coor=l_coor.mean_XYZmm_col;

%
load(fullfile(DATA_DIR,'pca','loadings_06272024.mat'))
loadings_rev=loadings(:,1:3); %first three PCS
pc=1; % <-- set to 1, 2 or 3 to draw the PC1/PC2/PC3 panel of Fig. 3B

%% PC1 Corr. Coeff 
PC1_corr_coeff=[];
for i=1:1000
    PC1_corr_coeff=[PC1_corr_coeff;loadings_rev(i,pc)];
end 

% RGB colormap mapping
cmap_tb=turbo(length(PC1_corr_coeff)); % small - big 
[B,I] = sort(PC1_corr_coeff); %corr: small - big 
%r_rev=r_coor(I,:);
l_rev=l_coor(I,:);

%
resultfig=ea_mnifigure;
hold on
for i=1:length(PC1_corr_coeff)
    %ea_plotsphere([r_rev(i,1),r_rev(i,2),r_rev(i,3)],0.5,cmap_tb(i,:),'none');
    ea_plotsphere([l_rev(i,1),l_rev(i,2),l_rev(i,3)],0.5,cmap_tb(i,:),'none');
    i
end 
% Rotate the figure to a medial view of the left STN by hand to match Fig. 3B.

%%