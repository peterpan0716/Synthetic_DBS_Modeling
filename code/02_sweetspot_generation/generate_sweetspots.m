%% Pseudo-Sweet Spot Generator Version.3
%% LAST EDITED: 12/07/2022
% Min Jae Kim
% Purpose: This code generates Pseudo-Sweet Spots Across the ROI Region
% (e.g STN)
% INPUT (MUST IN IN THE SAME DIRECTORY):
% (1) ROI Input (e.g STN)
% OUTPUT: 
% (1) SW.nii (Binarized Sweet Spot)
%% ===== USER SETTINGS (edit before running) =====
% MASK_DIR: folder with the binarised DISTAL STN masks (lh_STN_bin.nii)
MASK_DIR = '';  % <-- add the full path here (see README section 3)
if isempty(MASK_DIR), error('Set MASK_DIR in the USER SETTINGS block of this file.'); end
%% ================================================
ROI_in=fullfile(MASK_DIR,'lh_STN_bin.nii'); % binarised left STN mask (DISTAL atlas, MNI 2009b); sweet-spots are sampled on the left and flipped to the right
SW_r=4.15; %Radius of SW
nii=ea_load_nii(char(ROI_in)); %ROI Volume Input
nii_img=nii.img;
SW_num=1000; %1300; %150; %MAX:4000 VTAS
kn_y=1;
kn_s=1.5;
%% Loading Packages
nii=ea_load_nii(char(ROI_in)); %ROI Volume Input
nii_img=nii.img;
%% ea_spherical_roi
%% 
max_val=max(nii.img(:));
min_val=min(nii.img(:));
[X,Y,Z]=ind2sub(size(nii.img),find(nii.img(:)==max_val));
XYZvox=[X,Y,Z,ones(size(X,1),1)];
XYZmm=nii.mat*XYZvox';
XYZmm=XYZmm(1:3,:)';

XYZmm_flip=[];
for j=1:length(XYZmm)
     coor=XYZmm(j,:);
     flipr_coor=ea_flip_lr_nonlinear(coor);
     XYZmm_flip=[XYZmm_flip;flipr_coor];
end 

% Random Sampling 
k=SW_num;
n=size(X,1);
% NOTE: no seed was set in the original run; the sweet-spot centroids actually used are in data/csv/sweetspot_centroids_MNI.csv
y = randsample(n,k);

%
for ggg=1:SW_num 
    idxi=y(ggg); %randi(size(XYZmm,1)); %non random

    % One Side 
    coor=XYZmm(idxi,:);
    tit="./l_SW_"+string(ggg)+"_Kernel_0.nii";
    ea_spherical_roi(char(tit),coor,SW_r);

    SW=ea_load_nii(char(tit));
    SW_rev=SW;
    SW_rev.img=round(SW.img);
    SW_rev.dt=[4,0];
    SW_rev.fname=char(tit);
    ea_write_nii(SW_rev);
    %

    % Flip Side
    flipr_coor=ea_flip_lr_nonlinear(coor);
    flipr_tit="./r_SW_"+string(ggg)+"_Kernel_0.nii";
    ea_spherical_roi(char(flipr_tit),flipr_coor,SW_r);

    SW=ea_load_nii(char(flipr_tit));
    SW_rev=SW;
    SW_rev.img=round(SW.img);
    SW_rev.dt=[4,0];
    SW_rev.fname=char(flipr_tit);
    ea_write_nii(SW_rev);
    %% Kernel Impose (Optional)
    if kn_y==1
        %% Left Side 
        k0_l="l_SW_"+string(ggg)+"_Kernel_0.nii";
        k_15_l="l_SW_"+string(ggg)+"_Kernel_15.nii";
        spm_smooth(char(k0_l),char(k_15_l),[kn_s,kn_s,kn_s]);
        
        %% Right Side
        k0_r="r_SW_"+string(ggg)+"_Kernel_0.nii";
        k_15_r="r_SW_"+string(ggg)+"_Kernel_15.nii";
        spm_smooth(char(k0_r),char(k_15_r),[kn_s,kn_s,kn_s]);

    end 
    %SW=ea_load_nii(char(tit));
    %SW.img(SW.img==min(SW.img(:)))=0; %making sure to make it binary
    %ea_write_nii(SW)
end 


