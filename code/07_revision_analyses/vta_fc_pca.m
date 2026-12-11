function [zscored_data, loadings, summary] = vta_fc_pca()
% vta_fc_pca
% -------------------------------------------------------------------------
% Load 250 matched whole-brain Fisher-z functional-connectivity fingerprints:
%   comb_vta_1_func_seed_AvgR_Fz.nii ... comb_vta_250_func_seed_AvgR_Fz.nii
%
% 1. Check identical NIfTI grids and construct a common FINITE-ONLY mask.
% 2. Within that common mask, z-score the spatial voxel values of EACH FC
%    fingerprint independently (sample standard deviation, N-1).
% 3. Concatenate into zscored_data [N_shared_voxels x 250], column i = VTA i.
% 4. Perform UNTHRESHOLDED PCA on these 250 standardized variables, with
%    voxels as observations (equivalent to pca(...,'rows','complete')).
% 5. Calculate signed PCA correlation loadings = coeff .* sqrt(latent)'.
%    Signed loadings MUST fall in [-1, 1] (within numeric tolerance).
%    Absolute and squared loadings MUST fall in [0, 1].
%
% NO z-score, Fisher-z, PCA-loading, or VTA threshold is applied.
% NaN and Inf voxels are removed by the common finite mask. Exact zero
% values are RETAINED by default, including potential zero-padded voxels.
%
% Important: PC signs are arbitrary; negative signed loadings are normal.
% This script checks magnitude bounds without clamping or altering values.
%
% PCA uses an eigendecomposition of the 250 x 250 sample covariance matrix,
% accumulated in blocks to avoid constructing a second full double matrix.
% It is algebraically equivalent to covariance PCA on zscored_data.
%
% Requires SPM12 (spm_vol and spm_read_vols); no other toolbox is needed.
% QUIET CONSOLE MODE: only the final numerical summary is printed.
% IMPORTANT: call with a trailing semicolon to avoid MATLAB displaying
% the very large first output, zscored_data, as ans:
%   [~,~,summary] = vta_fc_pca();
% -------------------------------------------------------------------------

%% Settings
%% ===== USER SETTINGS (edit before running) =====
% RMAP_ROOT: project folder that contains VTAS/, SW/, SW_IMPRV/ and FC/
RMAP_ROOT = '';  % <-- add the full path here (see README section 3)
if isempty(RMAP_ROOT), error('Set RMAP_ROOT in the USER SETTINGS block of this file.'); end
%% ================================================
fcDir = [RMAP_ROOT '/FC/' ...
    'GSP 1000 (Yeo 2011)_Full Set (Yeo 2011)/Fz'];
outDir = fullfile(fcDir, '250VTA_Unthresholded_FC_PCA');

vtaIDs          = (1:250)';
affineTolerance = 1e-4;
blockSize       = 20000;     % rows per block for PCA covariance
loadingTol      = 1e-4;      % numerical QC tolerance, NOT a data threshold

% IMPORTANT: false means only nonfinite voxels are excluded. No zero or
% magnitude filtering is performed, exactly as requested.
excludeAllZeroBackground = false;

if ~exist(outDir,'dir'), mkdir(outDir); end
assert(exist('spm_vol','file')~=0 && exist('spm_read_vols','file')~=0, ...
    'Add SPM12 to the MATLAB path before running.');

m = numel(vtaIDs);
files = cell(m,1);
commonFinite = [];
allZeroMask = [];
refV = [];
nonfiniteVoxelCounts = zeros(m,1);

%% Pass 1: identify finite voxels common to all 250 maps
for k = 1:m
    id = vtaIDs(k);
    f = fullfile(fcDir, sprintf('comb_vta_%d_func_seed_AvgR_Fz.nii',id));
    assert(exist(f,'file')==2,'Missing FC fingerprint: %s',f);
    V = spm_vol(f);
    assert(numel(V)==1,'Expected one volume in %s',f);
    if isempty(refV)
        refV = V;
    else
        assert(isequal(V.dim(1:3),refV.dim(1:3)) && ...
            max(abs(V.mat(:)-refV.mat(:)))<=affineTolerance, ...
            'Voxel dimensions/affine disagree at VTA %d; reslice first.',id);
    end
    Y = spm_read_vols(V);
    y = Y(:);
    good = isfinite(y);
    nonfiniteVoxelCounts(k) = nnz(~good);
    if isempty(commonFinite)
        commonFinite = good;
        allZeroMask = good & (y==0);
    else
        commonFinite = commonFinite & good;
        allZeroMask = allZeroMask & good & (y==0);
    end
    files{k} = f;
end

commonMask = commonFinite;
if excludeAllZeroBackground
    % Optional and OFF by default: eliminate voxels equal to zero in ALL maps.
    % This is a background-mask operation, NOT a connectivity threshold.
    commonMask = commonMask & ~allZeroMask;
end
n = nnz(commonMask);
assert(n >= m+1, 'Not enough common finite voxels for PCA.');
nAllZero = nnz(allZeroMask & commonFinite);


%% Pass 2: z-score all finite voxel intensities, concatenate columnwise
% Each column is z-scored over exactly the SAME voxels used by PCA.
% This guarantees per-column sample variance ~= 1, so signed PCA
% correlation loadings are mathematically bounded by [-1, 1].
zscored_data = zeros(n,m,'single');
rawMeans = zeros(m,1);
rawStd = zeros(m,1);
for k = 1:m
    Y = spm_read_vols(spm_vol(files{k}));
    v = double(Y(commonMask));
    assert(all(isfinite(v)),'Unexpected nonfinite values for VTA %d.',vtaIDs(k));
    rawMeans(k) = mean(v);
    rawStd(k) = std(v,0);  % N-1 denominator, MATLAB zscore default
    assert(isfinite(rawStd(k)) && rawStd(k)>0, ...
        'FC fingerprint for VTA %d is constant on the common mask.',vtaIDs(k));
    zscored_data(:,k) = single((v-rawMeans(k))/rawStd(k));
end

% Verify matrix dimensions and column standardization (single precision).
assert(isequal(size(zscored_data),[n,m]),'Matrix has unexpected shape.');
columnMeans = mean(double(zscored_data),1);
columnStds  = std(double(zscored_data),0,1);
maxAbsMean  = max(abs(columnMeans));
maxAbsStdError = max(abs(columnStds-1));
assert(maxAbsMean < 1e-4 && maxAbsStdError < 1e-4, ...
    'Column z-score validation failed.');

%% Unthresholded PCA: 250 x 250 sample covariance, blockwise
C = zeros(m,m);
for lo = 1:blockSize:n
    hi = min(n,lo+blockSize-1);
    B = double(zscored_data(lo:hi,:));
    C = C + B'*B;
end
% Adjust for tiny floating-point residual means from single storage.
C = (C - n*(columnMeans(:)*columnMeans(:)'))/(n-1);
C = (C+C')/2;

% eig is equivalent to PCA for centered data; coeff columns are eigenvectors.
[U,D] = eig(C,'vector');
[latent,idx] = sort(real(D),'descend');
coeff = real(U(:,idx));
assert(all(latent > -1e-5), 'Substantial negative covariance eigenvalue.');
latent = max(latent,0);  % only roundoff correction, not data thresholding

% Consistent (arbitrary) sign convention: largest entry of each PC positive.
for pc = 1:m
    [~,imax] = max(abs(coeff(:,pc)));
    if coeff(imax,pc) < 0
        coeff(:,pc) = -coeff(:,pc);
    end
end

explained = 100 * latent/sum(latent);
mu = columnMeans;  % analog of MATLAB pca() mu; near zero by construction

% Correlation loadings for standardized variables, as in supplied script.
loadings = bsxfun(@times,coeff,sqrt(latent(:)'));
loadings_abs = abs(loadings);
loadings_squared = loadings.^2;

%% Loading-range checks (SIGNED vs ABSOLUTE vs SQUARED)
signedMin = min(loadings(:));
signedMax = max(loadings(:));
absMin = min(loadings_abs(:));
absMax = max(loadings_abs(:));
sqMin = min(loadings_squared(:));
sqMax = max(loadings_squared(:));

passSigned  = (signedMin >= -1-loadingTol) && (signedMax <= 1+loadingTol);
passAbs     = (absMin >= -loadingTol) && (absMax <= 1+loadingTol);
passSquared = (sqMin >= -loadingTol) && (sqMax <= 1+loadingTol);
assert(passSigned && passAbs && passSquared, ...
    'PCA loadings out of theoretical bounds: inspect data and PCA.');

%% Save matrix, PCA results, and QC (MAT file may be large)
summary = struct();
summary.N_VTAs = m;
summary.N_Voxels = n;
summary.N_AllZeroVoxelsAcrossMaps = nAllZero;
summary.N_NonfinitePerMap = nonfiniteVoxelCounts;
summary.FiniteOnly_NoThresholding = ~excludeAllZeroBackground;
summary.OnlySharedFiniteVoxelsUsed = true;
summary.MaxAbsColumnMean = maxAbsMean;
summary.MaxAbsColumnSDMinusOne = maxAbsStdError;
summary.SignedLoadingsRange = [signedMin signedMax];
summary.AbsoluteLoadingsRange = [absMin absMax];
summary.SquaredLoadingsRange = [sqMin sqMax];
summary.SignedLoadingsWithinMinusOnePlusOne = passSigned;
summary.AbsoluteLoadingsWithinZeroOne = passAbs;
summary.SquaredLoadingsWithinZeroOne = passSquared;
summary.PCA_Description = 'Covariance eigendecomposition of unthresholded spatially z-scored FC maps';

matPath = fullfile(outDir,'250VTA_Unthresholded_Zscored_FC_and_PCA.mat');
save(matPath,'zscored_data','commonMask','vtaIDs','files', ...
    'rawMeans','rawStd','columnMeans','columnStds', ...
    'coeff','latent','explained','mu', ...
    'loadings','loadings_abs','loadings_squared','summary','-v7.3');

% Human-readable exports: variable rows, PC columns.
varnames = arrayfun(@(x)sprintf('PC%d',x),1:m,'UniformOutput',false);
T = array2table(loadings,'VariableNames',varnames);
T = addvars(T,vtaIDs,'Before',1,'NewVariableNames','VTA_ID');
writetable(T,fullfile(outDir,'PCA_SignedLoadings.csv'));
TAbs = array2table(loadings_abs,'VariableNames',varnames);
TAbs = addvars(TAbs,vtaIDs,'Before',1,'NewVariableNames','VTA_ID');
writetable(TAbs,fullfile(outDir,'PCA_AbsoluteLoadings_0to1.csv'));
TExplained = table((1:m)',latent,explained,cumsum(explained), ...
    'VariableNames',{'PC','Eigenvalue','PercentVariance','CumulativePercent'});
writetable(TExplained,fullfile(outDir,'PCA_VarianceExplained.csv'));

%% QC histograms and explained-variance plot
fig1 = figure('Color','w','Position',[100 100 950 550]);
histogram(loadings(:),80,'FaceColor',[.22 .45 .72],'EdgeColor','none');
xlim([-1 1]);
xlabel('Signed PCA loading (variable-PC correlation)');
ylabel('Count');
title('Unthresholded PCA Signed Loadings'); grid on; box off;
exportgraphics(fig1,fullfile(outDir,'Signed_Loadings_Histogram.png'),'Resolution',300);
savefig(fig1,fullfile(outDir,'Signed_Loadings_Histogram.fig'));

fig2 = figure('Color','w','Position',[130 130 950 550]);
histogram(loadings_abs(:),80,'FaceColor',[.22 .55 .40],'EdgeColor','none');
xlim([0 1]);
xlabel('Absolute PCA loading (0 to 1)');
ylabel('Count');
title('Unthresholded PCA Absolute Loadings'); grid on; box off;
exportgraphics(fig2,fullfile(outDir,'Absolute_Loadings_Histogram.png'),'Resolution',300);
savefig(fig2,fullfile(outDir,'Absolute_Loadings_Histogram.fig'));

fig3 = figure('Color','w','Position',[160 160 950 550]);
nPlot = min(30,m);
bar(1:nPlot,explained(1:nPlot),'FaceColor',[.22 .45 .72],'EdgeColor','none');
xlabel('Principal component');
ylabel('Variance explained (%)');
title('Variance Explained by the First 30 PCs'); grid on; box off;
exportgraphics(fig3,fullfile(outDir,'PCA_VarianceExplained.png'),'Resolution',300);
savefig(fig3,fullfile(outDir,'PCA_VarianceExplained.fig'));

%% Final console output (only summary, no progress or matrix printing)
fprintf('\n===========================================================\n');
fprintf('250 VTA FC FINGERPRINT PCA | UNTHRESHOLDED\n');
fprintf('-----------------------------------------------------------\n');
fprintf('Matrix size                : %d voxels x %d VTAs\n',n,m);
fprintf('All-zero voxels retained   : %d\n',nAllZero);
fprintf('Maximum |column mean|      : %.3g\n',maxAbsMean);
fprintf('Maximum |column SD - 1|    : %.3g\n',maxAbsStdError);
fprintf('Signed PCA loading range   : %.6f to %.6f [%s, -1 to 1]\n', ...
    signedMin,signedMax,passfail(passSigned));
fprintf('Absolute loading range     : %.6f to %.6f [%s, 0 to 1]\n', ...
    absMin,absMax,passfail(passAbs));
fprintf('Squared loading range      : %.6f to %.6f [%s, 0 to 1]\n', ...
    sqMin,sqMax,passfail(passSquared));
fprintf('Variance explained, PC1    : %.2f%%\n',explained(1));
fprintf('Variance explained, PC1-10 : %.2f%%\n',sum(explained(1:min(10,m))));
fprintf('Output MAT file            : %s\n',matPath);
fprintf('===========================================================\n\n');
end

function label = passfail(tf)
if tf
    label = 'PASS';
else
    label = 'FAIL';
end
end
