% Fig. 6 uses the PD (STN/GPi DBS) improvement map: Sobesky-stn_gpi_theirmap_agree.nii.
% Other maps tried during exploration: OCD-Li2020-Rmap_combined.nii, Reich-memory_network.nii, NHB2021_DepressionCircuit_t_flipped_LR.nii
V1=ea_load_nii('RMAP_PC_3.nii');
PD=ea_load_nii('Sobesky-stn_gpi_theirmap_agree.nii');
OCD=ea_load_nii('OCD-Li2020-Rmap_combined.nii');
Memory=ea_load_nii('Reich-memory_network.nii');
DEP=ea_load_nii('NHB2021_DepressionCircuit_t_flipped_LR.nii');

[r,p]=corr(V1.img(:),PD.img(:),'Type','Spearman',Rows="complete")

%PC1
%PD=-0.4732,p<0.0001 %PD benefit (R^2)
%OCD=-0.4580,p<0.0001 %OCD benefit(R)
%Memory=0.4218,p<0.0001 %cognitive decline (worsening)(T)
%Depression=-0.3708,p<0.0001 %depression (worsening) (T)

%PC2
%PD,r=0.4712,p<0.0001
%OCD,r= -0.2233,p<0.0001
%Memory,r=0.3352,p<0.0001
%Depression=-0.5436,p<0.0001

%PC3
%PD, r=-0.3945,p<0.0001
%OCD, r=-0.4455, p<0.0001
%Memory, r= 0.0457,p<0.0001
%Depression, r=-0.3787,p<0.001