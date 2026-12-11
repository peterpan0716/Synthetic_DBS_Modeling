%% Combined VTA Seed
% This code combines right and left VTAS into one seed1
% Lead-DBS 2.6 (with SPM12) must be on the MATLAB path. <-- add: addpath(genpath(<your Lead-DBS folder>))
% Run from the VTAS folder (holds aa_VTA_l.mat, aa_VTA_r.mat and the l_/r_vta_*.nii files).
load('aa_VTA_l.mat')
load('aa_VTA_r.mat')
temp=ea_load_nii(char(ea_space+"bb.nii"));
%%
for gg=1:size(aa_VTA_l,1)

l_vta=ea_load_nii(aa_VTA_l(gg).name);
re_l_vta_tit=char("re_"+aa_VTA_l(gg).name);

r_vta=ea_load_nii(aa_VTA_r(gg).name);
re_r_vta_tit=char("re_"+aa_VTA_r(gg).name);

%% Reslicing Images to Template Vox-Size
ea_reslice_nii(aa_VTA_l(gg).name,re_l_vta_tit,temp.voxsize);
ea_reslice_nii(aa_VTA_r(gg).name,re_r_vta_tit,temp.voxsize);

%% Binarizing Resliced Image 
re_l_vta=ea_load_nii(re_l_vta_tit);
re_l_vta.img=round(re_l_vta.img);
re_l_vta_rv=re_l_vta;
re_l_vta_rv.fname=re_l_vta_tit;
ea_write_nii(re_l_vta_rv);

re_r_vta=ea_load_nii(re_r_vta_tit);
re_r_vta.img=round(re_r_vta.img);
re_r_vta_rv=re_r_vta;
re_r_vta_rv.fname=re_r_vta_tit;
ea_write_nii(re_r_vta_rv);
%% Images: Vox -> MMI 
% Template (bb.nii)
nii_2=temp;
mat_2=nii_2.mat;

hand=cell(2,1);
hand{1,1}=re_l_vta_tit;
hand{2,1}=re_r_vta_tit;

pcavox_cell=cell(2,1);

for kk=1:2
% Resliced VTAs
nii=ea_load_nii(hand{kk,1}); %STN Volume Input
max_val=max(nii.img(:));
min_val=min(nii.img(:));
[X,Y,Z]=ind2sub(size(nii.img),find(nii.img(:)>min_val));
XYZvox=[X,Y,Z,ones(size(X,1),1)];
XYZmm=nii.mat*XYZvox';
%% convertion
pcavox = zeros(nii_2.dim);
transf=inv(mat_2);
for i = 1:size(XYZmm,2)
    coors=transf*XYZmm(:,i);
    coors=floor(coors(1:3));
    pcavox(coors(1),coors(2),coors(3))=1;  
end 
pcavox_cell{kk,1}=pcavox;
end 
%% Writing 
pca_tot=round(pcavox_cell{1,1}+pcavox_cell{2,1});
VTA_rev=nii_2;
VTA_rev.img=pca_tot;
out_tit= "comb_vta_"+string(gg)+".nii";
VTA_rev.fname=char(out_tit);
ea_write_nii(VTA_rev);
end 
