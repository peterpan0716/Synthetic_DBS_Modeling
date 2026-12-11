% Fig. 6 uses the PD (STN/GPi DBS) improvement map: Sobesky-stn_gpi_theirmap_agree.nii.
% Other maps tried during exploration: OCD-Li2020-Rmap_combined.nii, Reich-memory_network.nii, NHB2021_DepressionCircuit_t_flipped_LR.nii
% Make sure all are column vectors
y=ea_load_nii('Sobesky-stn_gpi_theirmap_agree.nii');
y  = y.img(:);
%
x1=ea_load_nii('RMAP_PC_1.nii');
x1=x1.img(:);
x2=ea_load_nii('RMAP_PC_2.nii');
x2=x2.img(:);
x3=ea_load_nii('RMAP_PC_3.nii');
x3=x3.img(:);
%
x1 = x1(:);
x2 = x2(:);
x3 = x3(:);

% Remove NaNs if present
valid = ~isnan(y) & ~isnan(x1) & ~isnan(x2) & ~isnan(x3);

yv  = y(valid);
Xv  = [x1(valid), x2(valid), x3(valid)];

% Fit multiple linear regression
mdl = fitlm(Xv, yv);

% Coefficients
beta0 = mdl.Coefficients.Estimate(1); % intercept
beta1 = mdl.Coefficients.Estimate(2);
beta2 = mdl.Coefficients.Estimate(3);
beta3 = mdl.Coefficients.Estimate(4);

% p-values
p0 = mdl.Coefficients.pValue(1);
p1 = mdl.Coefficients.pValue(2);
p2 = mdl.Coefficients.pValue(3);
p3 = mdl.Coefficients.pValue(4);

% R-squared
R2 = mdl.Rsquared.Ordinary;
adjR2 = mdl.Rsquared.Adjusted;

disp(mdl)