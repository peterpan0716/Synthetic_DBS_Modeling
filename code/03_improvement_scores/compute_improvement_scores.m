%% Analysis Code (Bilateral Version)
% Min Jae Kim
% N.B: THIS IS UNILATERAL! Make sure both VTAs and SW loaded are on
% ipsilateral side
%% ===== USER SETTINGS (edit before running) =====
% RMAP_ROOT: project folder that contains VTAS/, SW/, SW_IMPRV/ and FC/
RMAP_ROOT = '';  % <-- add the full path here (see README section 3)
if isempty(RMAP_ROOT), error('Set RMAP_ROOT in the USER SETTINGS block of this file.'); end
%% ================================================
%% Left Side
cd(fullfile(RMAP_ROOT,'VTAS'))
load(fullfile(RMAP_ROOT,'VTAS','aa_VTA_l.mat')) 
load(fullfile(RMAP_ROOT,'SW','Left','aa_SW.mat')) 
VTA_cell_l=cell(1,1);
for i=1:size(aa_VTA_l,1)
    VTA_cell_l{i,1}=aa_VTA_l(i).name; %char(string(aa_VTA_l(i).folder)+"/"+string(aa_VTA_l(i).name));
end 
listout.vtas=VTA_cell_l;

Imprv_cells=cell(length(aa_SW),1);
reforce=1;
for kk=1:size(aa_SW,1) %% 445
    sweetspots=cell(1,1);
    sweetspots{1,1}=char(string(aa_SW(kk).folder)+"/"+string(aa_SW(kk).name));
    sweetspot_weights=[1];
    useVTAvsEfields = 'vtas'; % set to 'efields' to use efields instead (both are always generated in step 1
    if ~exist(['data',filesep,'improvements.mat'],'file') || reforce
        I=ea_gen_pseudoimprovements(listout.(useVTAvsEfields),sweetspots,sweetspot_weights);
        I(isnan(I))=0; % neutral null
        nz_idx=find(I~=0);
        I_norm=ea_normal(I(nz_idx),1,1,1,'TRUE');
        I_norm=I_norm-min(I_norm);
        I(nz_idx)=I_norm;
        %I=I./5.6108; %dividing by the maximum value of entire distribution 
        %I=ea_normal(I,1,1,1,'TRUE'); % gaussianize improvements
        %%
        tit=erase(aa_SW(kk).name,".nii")+"_Imprv_REV.mat";
        Imprv_cells{kk,1}=tit;
        save(tit,'I')
        new_tit=fullfile(RMAP_ROOT,'SW_IMPRV','Left',tit);
        movefile(tit,new_tit);
    end 
    kk
end 

cd(fullfile(RMAP_ROOT,'SW_IMPRV','Left'));
% Normalizing by maximum values
I_rev=[];
for i=1:length(aa_SW)
    load(Imprv_cells{i,1})
    I_rev=[I_rev;I];
end 

maxi=max(I_rev);
for i=1:length(aa_SW)
    load(Imprv_cells{i,1})
    I=(I./maxi).*100;
    save(Imprv_cells{i,1},'I')
end 
%% Right Side  [completed for release: mirrors the Left block with r_ VTAs and SW/Right]
cd(fullfile(RMAP_ROOT,'VTAS'))
load(fullfile(RMAP_ROOT,'VTAS','aa_VTA_r.mat')) 
load(fullfile(RMAP_ROOT,'SW','Right','aa_SW.mat')) 
VTA_cell_r=cell(1,1);
for i=1:size(aa_VTA_r,1)
    VTA_cell_r{i,1}=aa_VTA_r(i).name; %char(string(aa_VTA_r(i).folder)+"/"+string(aa_VTA_r(i).name));
end 
listout.vtas=VTA_cell_r;

Imprv_cells=cell(length(aa_SW),1);
reforce=1;
for kk=1:size(aa_SW,1) %% 445
    sweetspots=cell(1,1);
    sweetspots{1,1}=char(string(aa_SW(kk).folder)+"/"+string(aa_SW(kk).name));
    sweetspot_weights=[1];
    useVTAvsEfields = 'vtas'; % set to 'efields' to use efields instead (both are always generated in step 1
    if ~exist(['data',filesep,'improvements.mat'],'file') || reforce
        I=ea_gen_pseudoimprovements(listout.(useVTAvsEfields),sweetspots,sweetspot_weights);
        I(isnan(I))=0; % neutral null
        nz_idx=find(I~=0);
        I_norm=ea_normal(I(nz_idx),1,1,1,'TRUE');
        I_norm=I_norm-min(I_norm);
        I(nz_idx)=I_norm;
        %I=I./5.6108; %dividing by the maximum value of entire distribution 
        %I=ea_normal(I,1,1,1,'TRUE'); % gaussianize improvements
        %%
        tit=erase(aa_SW(kk).name,".nii")+"_Imprv_REV.mat";
        Imprv_cells{kk,1}=tit;
        save(tit,'I')
        new_tit=fullfile(RMAP_ROOT,'SW_IMPRV','Right',tit);
        movefile(tit,new_tit);
    end 
    kk
end 

cd(fullfile(RMAP_ROOT,'SW_IMPRV','Right'));
% Normalizing by maximum values
I_rev=[];
for i=1:length(aa_SW)
    load(Imprv_cells{i,1})
    I_rev=[I_rev;I];
end 

maxi=max(I_rev);
for i=1:length(aa_SW)
    load(Imprv_cells{i,1})
    I=(I./maxi).*100;
    save(Imprv_cells{i,1},'I')
end 
