% Fig. 6 uses the PD (STN/GPi DBS) improvement map: Sobesky-stn_gpi_theirmap_agree.nii.
% Other maps tried during exploration: OCD-Li2020-Rmap_combined.nii, Reich-memory_network.nii, NHB2021_DepressionCircuit_t_flipped_LR.nii
%% Load template / outcome map
nii_y = ea_load_nii('Sobesky-stn_gpi_theirmap_agree.nii');
y = double(nii_y.img(:));

%% Load predictor maps
nii_x1 = ea_load_nii('RMAP_PC_1.nii');
nii_x2 = ea_load_nii('RMAP_PC_2.nii');
nii_x3 = ea_load_nii('RMAP_PC_3.nii');

x1 = double(nii_x1.img(:));
x2 = double(nii_x2.img(:));
x3 = double(nii_x3.img(:));

%% Valid voxels
valid = ~isnan(y) & ~isnan(x1) & ~isnan(x2) & ~isnan(x3);

yv = y(valid);
Xv = [x1(valid), x2(valid), x3(valid)];

%% Fit regression
mdl = fitlm(Xv, yv);

%% Extract coefficients
beta0 = mdl.Coefficients.Estimate(1);
beta1 = mdl.Coefficients.Estimate(2);
beta2 = mdl.Coefficients.Estimate(3);
beta3 = mdl.Coefficients.Estimate(4);

%% Recreate fitted map across all valid voxels
yhat = nan(size(y));   % keep invalid voxels as NaN
yhat(valid) = beta0 + beta1*x1(valid) + beta2*x2(valid) + beta3*x3(valid);

%% Put back into NIfTI volume shape
nii_fit = nii_y;
nii_fit.img = reshape(yhat, size(nii_y.img));

%% Output filename
nii_fit.fname = 'NHB2021_DepressionCircuit_t_flipped_LR.nii';

%% Write NIfTI
ea_write_nii(nii_fit);

disp('Fitted map written successfully.')