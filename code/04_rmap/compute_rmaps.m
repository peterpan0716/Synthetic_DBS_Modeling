
%% R-MAP Analysis
% Min Jae Kim
% Last Revised: 09/22/2022 
%% 

%% 
%% ===== USER SETTINGS (edit before running) =====
% RMAP_ROOT: project folder that contains VTAS/, SW/, SW_IMPRV/ and FC/
RMAP_ROOT = '';  % <-- add the full path here (see README section 3)
if isempty(RMAP_ROOT), error('Set RMAP_ROOT in the USER SETTINGS block of this file.'); end
%% ================================================
% FC_col (902,629 voxels x 250 VTAs) must be in the workspace. <-- add: load(fullfile(RMAP_ROOT,'FC','GSP 1000 (Yeo 2011)_Full Set (Yeo 2011)','Fz_RENAME','FC_col.mat'))
load(fullfile(RMAP_ROOT,'SW_IMPRV','Left','aa_L.mat'));
load(fullfile(RMAP_ROOT,'SW_IMPRV','Right','aa_R.mat'));

RMAP_temp=NaN(size(FC_col,1),1);

for kk=1:size(aa_R,1) %1:size(aa,1)
    tit=erase(aa_R(kk).name,'_Imprv.mat');
    IMPRV_R=load(aa_R(kk).name); %this loads clinical improvement score
    IMPRV_L=load(aa_L(kk).name); %this loads clinical improvement score
    I=(IMPRV_R.I+IMPRV_L.I)./2;

    RMAP_temp=NaN(size(FC_col,1),1);
    tic
    for i=1:size(FC_col,1)
        X=FC_col(i,:)';
        RMAP_temp(i,1)=corr(X,I,'Type','Pearson');
    end 
    toc
    %RMAP_SW_col(kk,:)=RMAP_temp';
    RMAP_img=reshape(RMAP_temp,ori);

    RMAP=V;
    RMAP.img=RMAP_img;
    RMAP.fname=char("./"+string(tit)+"_RMAP.nii");
    ea_write_nii(RMAP);
    kk
    %save('RMAP_SW_col.mat','RMAP_SW_col','-v7.3');
end 

%%
clear all


    

