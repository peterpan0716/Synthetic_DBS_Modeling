%% Pseudo-VTA & Clinical Improvement
% Andreas Horn & Min Jae Kim
% 
% Lead-DBS 2.6 (with SPM12) must be on the MATLAB path. <-- add: addpath(genpath(<your Lead-DBS folder>))
% <-- add: addpath(<this repository's code/01_vta_generation and code/03_improvement_scores folders>) for ea_gen_pseudovtas / ea_gen_pseudoimprovements
%% ===== USER SETTINGS (edit before running) =====
% MASK_DIR: folder with the binarised DISTAL STN masks (lh_STN_bin.nii, rh_STN_bin.nii)
MASK_DIR = '';  % <-- add the full path here (see README section 3)
if isempty(MASK_DIR), error('Set MASK_DIR in the USER SETTINGS block of this file.'); end
%% ================================================

%% set parameters:
reforce = 1; % set to 1 to make sure everything is recalculated
% Params for Step 1: Calculate Pseudo VTAs
amp.mean=2.5; % average vta amplitude
amp.jit=0.5; % jitter of vta amplitudes
numvtas=250; % how many vtas to generate
vta_jit=0.5; % jitter of spatial spread
roidef=fullfile(MASK_DIR,'lh_STN_bin.nii');
%fullfile(ea_space([],'atlases'),'DISTAL Nano (Ewert 2017)','rh','STN.nii.gz'); % area to cover by VTAs

%% run code
%% Step 1: Calculate Pseudo VTAs
mkdir('data');
if ~exist(['data',filesep,'generated_stimvols.mat'],'file') || reforce
    listout=ea_gen_pseudovtas('data',roidef,... % mask defining area covered by VTAs
        numvtas,... % number of vtas
        amp,...
        vta_jit); % VTA spread / jitter
    save(['data',filesep,'generated_stimvols.mat'],'listout');
else
    load(['data',filesep,'generated_stimvols.mat']);
end

%% Step 2: Generate Pseudo-Sweet Spots
ROI_in=fullfile(MASK_DIR,'rh_STN_bin.nii'); %ROI Input File name (.nii);
SW_r=4.15; %Radius of SW
nii=ea_load_nii(char(ROI_in)); %ROI Volume Input
nii_img=nii.img;
SW_num=1000; %1300; %150; %MAX:4000 VTAS

%% Step 3: Get Pseudo Improvements

% <-- add: load the sweet-spot file list (variable aa_SW) here, i.e. SW/<side>/aa_SW.mat from the sweet-spot step.
%     The scores used in the paper were computed with code/03_improvement_scores/compute_improvement_scores.m.
load(fullfile('data','generated_stimvols.mat'))  % written by Step 1 above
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
        save(tit,'I')
    end 
    kk
end 