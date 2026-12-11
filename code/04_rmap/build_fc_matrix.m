%% R-MAP Analysis
% Min Jae Kim
% Last Revised: 09/22/2022 
%% 

% Lead-DBS 2.6 (with SPM12) must be on the MATLAB path. <-- add: addpath(genpath(<your Lead-DBS folder>))
%% ===== USER SETTINGS (edit before running) =====
% FC_DIR: folder with the 250 Fisher-z FC maps (*_func_seed_AvgR_Fz.nii) from Lead Connectome Mapper, and aa.mat = dir() list of them
FC_DIR = '';  % <-- add the full path here (see README section 3)
if isempty(FC_DIR), error('Set FC_DIR in the USER SETTINGS block of this file.'); end
%% ================================================
cd(FC_DIR)
load('aa.mat')

V=ea_load_nii(aa(1).name);
ori=size(V.img); %[91,109,91];

rs=size(V.img(:),1);
cs=size(aa,1);
NaN_temp=NaN(rs,cs);

for i=1:size(aa,1)
    V=ea_load_nii(aa(i).name);
    V_img=V.img(:);
    NaN_temp(:,i)=V_img;
end 

FC_col=NaN_temp;
save('FC_col.mat','FC_col'); % Saving FC Map & 
clearvars -except V ori FC_col
%% 
%load('FC_col.mat')
% <-- add: load the list of improvement-score files (variable aa) here.
%     This unilateral block was used in the pilot only; the R-maps in the paper were made with compute_rmaps.m.

RMAP_temp=NaN(size(FC_col,1),1);

for kk=1:size(aa,1) %1:size(aa,1)
    tit=erase(aa(kk).name,'_Imprv.mat');
    load(aa(kk).name) %this loads clinical improvement score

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


    