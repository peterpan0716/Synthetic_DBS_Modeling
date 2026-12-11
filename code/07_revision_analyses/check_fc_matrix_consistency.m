function report = check_fc_matrix_consistency()
% SANITY_CHECK_FC_COL_VS_PCA_MATRIX
% Check whether the 250-column, spatially z-scored PCA input matrix
% matches FC_col.mat, allowing for raw-versus-z-scored representations.
% NO thresholding. Does not rerun PCA or create figures.
%
% The files must refer to the SAME voxels, in the SAME order, and the same
% VTA IDs in the same order. Matching dimensions alone cannot prove this.

%% ===== USER SETTINGS (edit before running) =====
% RMAP_ROOT: project folder that contains VTAS/, SW/, SW_IMPRV/ and FC/
RMAP_ROOT = '';  % <-- add the full path here (see README section 3)
if isempty(RMAP_ROOT), error('Set RMAP_ROOT in the USER SETTINGS block of this file.'); end
%% ================================================
pcaDir = [RMAP_ROOT '/FC/' ...
    'GSP 1000 (Yeo 2011)_Full Set (Yeo 2011)/Fz/' ...
    '250VTA_Unthresholded_FC_PCA'];
oldMAT = [RMAP_ROOT '/FC/' ...
    'GSP 1000 (Yeo 2011)_Full Set (Yeo 2011)/Fz_RENAME/FC_col.mat'];
fcDir = [RMAP_ROOT '/FC/' ...
    'GSP 1000 (Yeo 2011)_Full Set (Yeo 2011)/Fz'];
tolerance = 1e-4;

assert(isfile(oldMAT), 'Cannot find %s',oldMAT);
assert(isfolder(pcaDir), 'Cannot find PCA output directory %s',pcaDir);

% Discover which previously saved PCA MAT actually holds zscored_data.
matFiles = dir(fullfile(pcaDir,'*.mat'));
pcaMAT = '';
for f = 1:numel(matFiles)
    candidate = fullfile(matFiles(f).folder,matFiles(f).name);
    contents = whos('-file',candidate);
    if ismember('zscored_data',{contents.name})
        pcaMAT = candidate;
        break;
    end
end
assert(~isempty(pcaMAT), [ ...
    'Could not find saved variable zscored_data in %s. ' ...
    'Set pcaMAT manually to its actual MAT file.'],pcaDir);

pcaInfo = whos('-file',pcaMAT);
P = load(pcaMAT,'zscored_data');
X = P.zscored_data;
[nVox,nVTAs] = size(X);
assert(nVTAs==250,'Expected 250 columns in zscored_data, got %d.',nVTAs);

report = struct();
report.PCAMAT = pcaMAT;
report.OldMAT = oldMAT;
report.PCASize = size(X);
report.Match = false;

fprintf('\n=======================================================\n');
fprintf('FC_col.mat vs newly assembled PCA matrix: sanity check\n');
fprintf('=======================================================\n');
fprintf('Saved PCA matrix: %d voxels x %d VTAs\n',nVox,nVTAs);
fprintf('PCA MAT: %s\n\n',pcaMAT);

oldInfo = whos('-file',oldMAT);
fprintf('Variables in FC_col.mat:\n');
for k=1:numel(oldInfo)
    fprintf('  %-26s %-18s %s\n',oldInfo(k).name, ...
        mat2str(oldInfo(k).size),oldInfo(k).class);
end
fprintf('\n');

oldNames = {oldInfo.name};
if ismember('FC_col',oldNames)
    oldVar = 'FC_col';
else
    % If there is only one numeric 2D variable, examine that one.
    candidates = find(arrayfun(@(w) numel(w.size)==2 && ...
        any(strcmp(w.class,{'double','single','logical'})),oldInfo));
    if numel(candidates)~=1
        fprintf('No unambiguous FC matrix found in FC_col.mat.\n');
        fprintf('Inspect the listed variables before making a comparison.\n');
        return;
    end
    oldVar = oldInfo(candidates).name;
end

O = load(oldMAT,oldVar);
C = O.(oldVar);
report.OldVariable = oldVar;
report.OldSize = size(C);
fprintf('Examining old variable: %s [%s]\n',oldVar,mat2str(size(C)));

if isvector(C)
    fprintf('\nIMPORTANT: FC_col is a VECTOR, not a 250-fingerprint matrix.\n');
    fprintf('A %d-element vector cannot equal an %d x 250 matrix.\n',numel(C),nVox);
    if numel(C)==nVox
        fprintf('Its length matches the number of PCA voxels. It may be a\n');
        fprintf('single fingerprint or voxel-reference column, but this\n');
        fprintf('does NOT establish matching voxel order or 250 maps.\n');
    end
    fprintf('Inspect what FC_col represents in your earlier workflow.\n');
    return;
end

if size(C,1)==nVTAs && size(C,2)==nVox
    C = C.';
    fprintf('Transposed old matrix from 250 x voxels to voxels x 250.\n');
end

% If the old data include the full NIfTI volume rather than just the PCA
% mask, apply the saved common finite-voxel mask, when one exists.
if size(C,1)~=nVox && size(C,2)==nVTAs && ...
        ismember('commonMask',{pcaInfo.name})
    S = load(pcaMAT,'commonMask');
    mask = logical(S.commonMask(:));
    if numel(mask)==size(C,1) && nnz(mask)==nVox
        C = C(mask,:);
        fprintf('Selected %d voxels using saved PCA commonMask.\n',nVox);
    end
end

if ~isequal(size(C),size(X))
    fprintf('\nSIZE MISMATCH: old %s, PCA %s.\n', ...
        mat2str(size(C)),mat2str(size(X)));
    fprintf('Cannot compare numeric values before aligning voxel rows.\n');
    return;
end

fprintf('Matrix dimensions match: %d x %d.\n',size(C,1),size(C,2));
fprintf('Comparing columns in their CURRENT order (VTA 1...250).\n');

perVTA = nan(nVTAs,4); % max |old-new|; max |zold-new|; r; nFinite
for k=1:nVTAs
    a = double(C(:,k));
    b = double(X(:,k));
    ok = isfinite(a)&isfinite(b);
    if nnz(ok)~=nVox
        fprintf('VTA %d: only %d/%d voxel pairs finite.\n',k,nnz(ok),nVox);
        % A common-voxel comparison is only valid with exactly matched rows.
        if nnz(ok)<3, continue; end
    end
    a = a(ok); b = b(ok);
    if std(a,0)==0 || std(b,0)==0, continue; end
    az = (a-mean(a))/std(a,0);
    perVTA(k,:) = [max(abs(a-b)), max(abs(az-b)), ...
        corr(az,b,'Type','Pearson'), nnz(ok)];
end

report.PerVTA = perVTA;
report.MaxRawDifference = max(perVTA(:,1));
report.MaxZscoredDifference = max(perVTA(:,2));
report.MinZscoredCorrelation = min(perVTA(:,3));
report.N_VTAsWithFullFiniteData = sum(perVTA(:,4)==nVox);
report.Match = all(perVTA(:,4)==nVox) && ...
    all(perVTA(:,2)<tolerance);

fprintf('\n================ FINAL NUMERICAL CHECK ================\n');
fprintf('Same dimensions:                 YES\n');
fprintf('Full finite data, VTA columns:  %d / %d\n', ...
    report.N_VTAsWithFullFiniteData,nVTAs);
fprintf('Max |old raw - saved PCA Z|:    %.8g\n',report.MaxRawDifference);
fprintf('Max |zscore(old) - saved PCA Z|: %.8g\n',report.MaxZscoredDifference);
fprintf('Min columnwise Pearson r:       %.8f\n',report.MinZscoredCorrelation);
if report.Match
    fprintf('RESULT: PASS. Matrices match after column z-scoring.\n');
else
    fprintf('RESULT: NOT MATCHED (or different voxel order/mask).\n');
end
fprintf('Tolerance: %.1g\n',tolerance);
fprintf('=======================================================\n');

% Independent verification against 3 actual FC NIfTI files, only if the
% PCA MAT contains a mask that unambiguously indexes the NIfTI grid.
if ismember('commonMask',{pcaInfo.name}) && ...
        exist('spm_vol','file')~=0 && exist('spm_read_vols','file')~=0
    S = load(pcaMAT,'commonMask');
    mask = logical(S.commonMask(:));
    fprintf('\nIndependent NIfTI check (VTAs 1, 125, 250):\n');
    for k=[1 125 250]
        filename=fullfile(fcDir,sprintf('comb_vta_%d_func_seed_AvgR_Fz.nii',k));
        if ~isfile(filename), continue; end
        vv = spm_vol(filename);
        if prod(vv.dim(1:3))~=numel(mask) || nnz(mask)~=nVox
            fprintf('  VTA %d: commonMask incompatible with NIfTI dimensions.\n',k);
            continue;
        end
        img = spm_read_vols(vv);
        a = double(img(mask));
        if ~all(isfinite(a))
            fprintf('  VTA %d: nonfinite voxels on common mask.\n',k);
            continue;
        end
        az = (a-mean(a))/std(a,0);
        err = max(abs(az-double(X(:,k))));
        fprintf('  VTA %3d: max |zscore(NIfTI)-saved Z| = %.8g\n',k,err);
    end
end
end
