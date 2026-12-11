function outputFiles = write_vta_fc_pc_maps()
% WRITE_VTA_FC_PC_MAPS
% -------------------------------------------------------------------------
% Write PC1, PC2, and PC3 whole-brain NIfTI maps from the PCA already
% calculated by vta_fc_pca.m.
%
% Each voxel's PC score is (zscored_data(voxel,:) - mu) * coeff(:,pc).
% Thus these are spatial PCA SCORE maps, not per-VTA correlation loadings.
%
% Uses the exact voxel mask and reference NIfTI saved during PCA. No
% additional thresholding, PCA fitting, or FC-map rereading is performed.
% Reads the large zscored_data matrix in blocks to conserve memory.
%
% Only outputs: VTA_FC_PC1.nii, VTA_FC_PC2.nii, VTA_FC_PC3.nii.
% Outside the common finite mask: NaN (not interpreted as PC score 0).
%
% Requires SPM12. Run as: write_vta_fc_pc_maps();
% -------------------------------------------------------------------------

%% ===== USER SETTINGS (edit before running) =====
% RMAP_ROOT: project folder that contains VTAS/, SW/, SW_IMPRV/ and FC/
RMAP_ROOT = '';  % <-- add the full path here (see README section 3)
if isempty(RMAP_ROOT), error('Set RMAP_ROOT in the USER SETTINGS block of this file.'); end
%% ================================================
fcDir = [RMAP_ROOT '/FC/' ...
    'GSP 1000 (Yeo 2011)_Full Set (Yeo 2011)/Fz'];
pcaDir = fullfile(fcDir, '250VTA_Unthresholded_FC_PCA');
matPath = fullfile(pcaDir, '250VTA_Unthresholded_Zscored_FC_and_PCA.mat');
blockSize = 20000;

assert(exist(matPath, 'file') == 2, 'PCA MAT file not found: %s', matPath);
assert(exist('spm_vol', 'file') ~= 0 && exist('spm_write_vol', 'file') ~= 0, ...
    'SPM12 must be on the MATLAB path.');

% Small PCA metadata are loaded to memory; large matrix stays on disk.
S = load(matPath, 'coeff', 'mu', 'commonMask', 'files', 'explained');
M = matfile(matPath);
[nVox, nVTA] = size(M, 'zscored_data');
assert(nVox == nnz(S.commonMask), 'Saved mask / FC matrix voxel count mismatch.');
assert(size(S.coeff,1) == nVTA && size(S.coeff,2) >= 3, ...
    'Saved PCA coefficients are not compatible with the FC matrix.');

refFile = S.files{1};
if isstring(refFile), refFile = char(refFile); end
assert(exist(refFile, 'file') == 2, 'Reference NIfTI not found: %s', refFile);
Vref = spm_vol(refFile);
assert(numel(Vref) == 1, 'Reference NIfTI must contain one volume.');
assert(prod(double(Vref.dim(1:3))) == numel(S.commonMask), ...
    'Reference image dimensions disagree with saved commonMask.');

% PCA centers each of the 250 variables across voxel observations.
mu = reshape(double(S.mu), 1, []);
assert(numel(mu) == nVTA, 'Saved PCA mean has an incorrect length.');
PCcoeff = double(S.coeff(:,1:3));

% Store only the 3 component scores, not another full 250-column matrix.
score3 = zeros(nVox,3,'single');
for lo = 1:blockSize:nVox
    hi = min(nVox, lo+blockSize-1);
    Xblock = double(M.zscored_data(lo:hi,:));
    Xblock = bsxfun(@minus, Xblock, mu);
    score3(lo:hi,:) = single(Xblock * PCcoeff);
end

outputFiles = cell(3,1);
for pc = 1:3
    img = nan(Vref.dim(1:3), 'single');
    img(S.commonMask) = score3(:,pc);

    Vout = Vref;
    outputFiles{pc} = fullfile(pcaDir, sprintf('VTA_FC_PC%d.nii', pc));
    Vout.fname = outputFiles{pc};
    Vout.dt = [16 0];      % float32, permits positive and negative scores
    Vout.pinfo = [1; 0; 0];
    Vout.descrip = sprintf('Unthresholded VTA FC PCA spatial score PC%d', pc);
    spm_write_vol(Vout, img);
end

fprintf('\nVTA FC PC maps saved (%d voxels, %d VTAs):\n', nVox, nVTA);
for pc = 1:3
    fprintf('  PC%d: %.2f%% variance | %s\n', ...
        pc, S.explained(pc), outputFiles{pc});
end
end
