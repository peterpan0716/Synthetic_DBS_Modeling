%% Functional Connectivity (FC) Batch Controller
% Min Jae Kim
aa=dir;
% Lead-DBS 2.6 (with SPM12) must be on the MATLAB path. <-- add: addpath(genpath(<your Lead-DBS folder>))
% Run from the folder holding the combined VTA seeds (comb_vta_*.nii); lead_connectome_mapper_jobs/ must be on the path.
%% Windows (one combined seed per job)
parfor i=1:size(aa,1) %65:125
    vta_vals=".\"+aa(i).name;
    lcm_job_windows(vta_vals)
end

%% macOS / Linux (one combined seed per job)
parfor i=1:125 %size(aa,1) %65:125
    vta_vals="./"+aa(i).name;
    lcm_job_unix(vta_vals)
end

%% Earlier two-seed variant (separate left/right seeds; lead_job_3 / lead_job_3_win). Not used for the paper and not included.
load('aa.mat')
parfor i=1:250 %size(aa,1) %65:125
    tit=erase(aa(i).name,"l_");
    L="./"+"l_"+tit;
    R="./"+"r_"+tit;

    vta_vals=cell(1,2);
    vta_vals{1,1}=char(L);
    vta_vals{1,2}=char(R);

    lead_job_3(vta_vals)
end

%%
parfor i=125:250 %size(aa,1) %65:125
    tit=erase(aa(i).name,"l_");
    L=".\"+"l_"+tit;
    R=".\"+"r_"+tit;

    vta_vals=cell(1,2);
    vta_vals{1,1}=char(L);
    vta_vals{1,2}=char(R);

    lead_job_3_win(vta_vals)
end

