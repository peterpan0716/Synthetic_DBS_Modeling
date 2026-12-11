%% Functional Modes Gradient Script
% This script extract principal components from the R-MAP collection (450
% RMAPS vs. voxel numbers)
% Min Jae Kim
%%
% Lead-DBS 2.6 (with SPM12) must be on the MATLAB path. <-- add: addpath(genpath(<your Lead-DBS folder>))
%% ===== USER SETTINGS (edit before running) =====
% RMAP_ROOT: project folder that contains VTAS/, SW/, SW_IMPRV/ and FC/
RMAP_ROOT = '';  % <-- add the full path here (see README section 3)
if isempty(RMAP_ROOT), error('Set RMAP_ROOT in the USER SETTINGS block of this file.'); end
%% ================================================


%% Creating R-MAP Matrix
load('aa_RMAP.mat');
load('FC_col.mat')

RMAP_temp=zeros(size(FC_col,1),1);
RMAP_Results=zeros(size(aa_RMAP,1),size(RMAP_temp,1));
for i=1:size(aa_RMAP,1)
    img=ea_load_nii(aa_RMAP(i).name);
    RMAP_vec=img.img(:)';
    idxi=find(isnan(RMAP_vec));
    RMAP_vec(idxi)=0;
    RMAP_Results(i,:)=RMAP_vec;
    i
end 
RMAP_SW_col=RMAP_Results;
save('RMAP_Results.mat','RMAP_SW_col','-v7.3');

%%
load('RMAP_Results.mat') % load RMAP results (rows = 1319 RMAPS, columns = voxel numbers)
[coeff,score,latent,tsquared,explained,mu]  = pca(RMAP_SW_col'); %
save('PCA_explained.mat','explained')
save('PCA_coeff.mat','coeff', '-v7.3')
%% Mapping PCA coefficents to original RMAP
test_pca=RMAP_SW_col'*coeff;

PC1=test_pca(:,1);
PC2=test_pca(:,2);
PC3=test_pca(:,3);
PC4=test_pca(:,4);

%%
scatter3(coeff(:,1),coeff(:,2),coeff(:,3),10,'filled')

%% Writing PC maps of RMAPs
 
 ROI=ea_load_nii('r_SW_718_Kernel_15_Imprv_REV.mat_RMAP.nii');
 ori=size(ROI.img);
 
for i=1:4
    titi="./RMAP_PC_"+string(i)+".nii";
    PC_RMAP=ROI;
    PC_RMAP.img=reshape(test_pca(:,i),ori);
    PC_RMAP.fname=char(titi);
    ea_write_nii(PC_RMAP);
end

%% Mapping RGB color based on RMAPS onto sweet spot locations

RGB_cell=cell(size(RMAP_SW_col,1),1);
for i=1:size(RMAP_SW_col,1)
%R = 1-norm(PC1-RMAP_SW_col(i,:)')/sqrt(numel(PC1)); %1st PC = Red 
R = corr(PC1,RMAP_SW_col(i,:)','Type','Pearson'); %1st PC = Red 
R = R/2+0.5;

G = corr(PC2,RMAP_SW_col(i,:)','Type','Pearson'); %2nd PC = Green 
G = G/2+0.5;

B = corr(PC3,RMAP_SW_col(i,:)','Type','Pearson');%3rd PC = Blue
B = B/2+0.5;

RGB_cell{i,1}=[R,G,B];
i
end 
save('RGB_cell.mat','RGB_cell');

%% When more than 3 PCs (e.g 4 PCs)
RGB_cell=cell(size(RMAP_SW_col,1),1);
for i=1:size(RMAP_SW_col,1)
%R = 1-norm(PC1-RMAP_SW_col(i,:)')/sqrt(numel(PC1)); %1st PC = Red 
R = corr(PC1,RMAP_SW_col(i,:)','Type','Pearson'); %1st PC = Red 
R = R/2+0.5;

G = corr(PC2,RMAP_SW_col(i,:)','Type','Pearson'); %2nd PC = Green 
G = G/2+0.5;

B = corr(PC3,RMAP_SW_col(i,:)','Type','Pearson');%3rd PC = Blue
B = B/2+0.5;

B = corr(PC4,RMAP_SW_col(i,:)','Type','Pearson');%3rd PC = Blue
B = B/2+0.5;



RGB_cell{i,1}=[R,G,B];
i
end 
save('RGB_cell.mat','RGB_cell');

%% Mapping RGB Colors onto the Sweet Spot Locations:
% sweet-spot centroids (copies are in this repository's data/sweetspots/Right/)
load(fullfile(RMAP_ROOT,'SW','Right','mean_XYZmm_col_R.mat'))
load(fullfile(RMAP_ROOT,'SW','Right','mean_XYZvox_col_R.mat'))
load('RGB_cell.mat');
%%
%% 
%% 
for i=1:size(RGB_cell,1)
    RGB=RGB_cell{i,1};
    scatter3(mean_XYZmm_col(i,1), mean_XYZmm_col(i,2), mean_XYZmm_col(i,3),100,'filled','MarkerFaceColor',RGB)
    hold on
end 
xlabel("X-Coordinate (mm)")
ylabel("Y-Coordinate (mm)")
zlabel("Z-Coordinate (mm)")
title("Sweet Spot Centroid Location | Weighted By PC Components")

OptionZ.FrameRate=15;OptionZ.Duration=10;OptionZ.Periodic=true;
ea_CaptureFigVid([-20,10;-110,10;-190,80;-290,10;-380,10], 'WellMadeVid',OptionZ)
%% RGB Decoder
RGB_ori=cell(size(RGB_cell));
for i=1:size(RGB_cell,1)
    RGB=RGB_cell{i,1};
    R=2*(RGB(1)-0.5);
    G=2*(RGB(2)-0.5);
    B=2*(RGB(3)-0.5);
    RGB_ori{i,1}=[R,G,B];
    i
end 
save('RGB_ori.mat','RGB_ori');


%% PC1 RGB Mapper
PC1_RGB=cell(size(RGB_cell,1),1);
for i=1:size(RGB_cell,1)
    RGB=RGB_ori{i,1};
    PC_temp=[0,0,0];
    if RGB(1)>0
       PC_temp(1)=RGB(1);
    end
    PC1_RGB{i,1}=PC_temp;
end 
save('PC1_RGB.mat','PC1_RGB');
%% PC2 RGB Mapper
PC2_RGB=cell(size(RGB_cell,1),1);
for i=1:size(RGB_cell,1)
    RGB=RGB_ori{i,1};
    PC_temp=[0,0,0];
    if RGB(2)>0
       PC_temp(2)=RGB(2);
    end
    PC2_RGB{i,1}=PC_temp;
end 
save('PC2_RGB.mat','PC2_RGB');
%% PC3 RGB Mapper
PC3_RGB=cell(size(RGB_cell,1),1);
for i=1:size(RGB_cell,1)
    RGB=RGB_ori{i,1};
    PC_temp=[0,0,0];
    if RGB(3)>0
       PC_temp(3)=RGB(3);
    end
    PC3_RGB{i,1}=PC_temp;
end 
save('PC3_RGB.mat','PC3_RGB');
%% PC4 RGB Mapper
PC4_RGB=cell(size(RGB_cell,1),1);
for i=1:size(RGB_cell,1)
    RGB=RGB_ori{i,1};
    PC_temp=[0,0,0];
    if RGB(4)>0
       PC_temp(4)=RGB(4);
    end
    PC4_RGB{i,1}=PC_temp;
end 
save('PC4_RGB.mat','PC4_RGB');
%% Mapper
for i=1:size(RGB_cell,1)
    RGB=PC1_RGB{i,1};
    scatter3(mean_XYZmm_col(i,1), mean_XYZmm_col(i,2), mean_XYZmm_col(i,3),100,'filled','MarkerFaceColor',RGB)
    hold on
end 
xlabel("X-Coordinate (mm)")
ylabel("Y-Coordinate (mm)")
zlabel("Z-Coordinate (mm)")
title("Sweet Spot Centroid Location | Weighted By PC1 Components")
%% Mapper Ver 2 (This removed all non-RGB colors)
for i=1:size(RGB_cell,1)
    RGB=PC3_RGB{i,1};
    if ~isequal(RGB,zeros(1,3))
        scatter3(mean_XYZmm_col(i,1), mean_XYZmm_col(i,2), mean_XYZmm_col(i,3),100,'filled','MarkerFaceColor',RGB)
        hold on
    end 
end 
xlabel("X-Coordinate (mm)")
ylabel("Y-Coordinate (mm)")
zlabel("Z-Coordinate (mm)")
title("Sweet Spot Centroid Location | Weighted By PC1 Components")