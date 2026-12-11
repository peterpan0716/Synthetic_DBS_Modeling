function T = extract_vta_centroids_right()
% ============================================================
% Extract MNI Centroid Coordinates for Right VTA NIfTI Files
%
% Files: r_vta_1.nii through r_vta_250.nii
%
% REQUIREMENTS
%   - SPM12 (or Lead-DBS with SPM available)
%
% METHOD
%   - Process r_vta_1.nii through r_vta_250.nii
%   - Optionally verify filenames against aa_VTA_r.mat
%   - Ignore paths stored in the MAT file
%   - Use the directory specified below
%   - Identify VTA voxels with values > 0
%   - Calculate geometric centroid in voxel space
%   - Convert centroid to MNI mm using NIfTI affine
%
% OUTPUTS
%   VTA_R_Centroids_MNI.csv
%   VTA_R_Centroids_MNI.mat
%
% Min Jae Kim
% ============================================================

%% ------------------------------------------------------------
% DIRECTORY
% -------------------------------------------------------------

%% ===== USER SETTINGS (edit before running) =====
% RMAP_ROOT: project folder that contains VTAS/, SW/, SW_IMPRV/ and FC/
RMAP_ROOT = '';  % <-- add the full path here (see README section 3)
if isempty(RMAP_ROOT), error('Set RMAP_ROOT in the USER SETTINGS block of this file.'); end
%% ================================================
vtaDir = fullfile(RMAP_ROOT,'VTAS');

matFile = fullfile(vtaDir, 'aa_VTA_r.mat');

outputCSV = fullfile(vtaDir, 'VTA_R_Centroids_MNI.csv');
outputMAT = fullfile(vtaDir, 'VTA_R_Centroids_MNI.mat');

N = 250;

%% ------------------------------------------------------------
% OPTIONAL MAT FILE VERIFICATION
% -------------------------------------------------------------

matNames = {};

if exist(matFile, 'file')

    S = load(matFile);

    if isfield(S, 'aa_VTA_r')

        matNames = {S.aa_VTA_r.name};

        fprintf('Filenames in MAT file: %d\n', numel(matNames));

    else

        warning('aa_VTA_r variable not found. Processing NIfTI files directly.');

    end

else

    fprintf('aa_VTA_r.mat not found. Processing NIfTI files directly.\n');

end

fprintf('\n============================================\n');
fprintf('RIGHT VTA MNI CENTROID EXTRACTION\n');
fprintf('============================================\n');

fprintf('Directory: %s\n', vtaDir);
fprintf('Expected VTAs: %d\n', N);

%% ------------------------------------------------------------
% INITIALIZE OUTPUT
% -------------------------------------------------------------

VTA_ID = (1:N)';

Filename = cell(N, 1);

Centroid_X = nan(N, 1);
Centroid_Y = nan(N, 1);
Centroid_Z = nan(N, 1);

N_Voxels = zeros(N, 1);

Status = cell(N, 1);

%% ------------------------------------------------------------
% PROCESS EACH VTA
% -------------------------------------------------------------

for i = 1:N

    % Explicit numerical ordering
    fname = sprintf('r_vta_%d.nii', i);

    Filename{i} = fname;

    % Optional MAT filename verification
    if ~isempty(matNames)

        if ~ismember(fname, matNames)

            warning('Filename not found in MAT: %s', fname);

        end

    end

    % Build path using specified directory ONLY
    niiFile = fullfile(vtaDir, fname);

    % Check file existence
    if ~exist(niiFile, 'file')

        warning('NIfTI missing: %s', niiFile);

        Status{i} = 'Missing NIfTI';

        continue;

    end

    %% Load NIfTI

    try

        V = spm_vol(niiFile);

        Y = spm_read_vols(V);

        %% Identify positive VTA voxels

        mask = isfinite(Y) & (Y > 0);

        nvox = nnz(mask);

        N_Voxels(i) = nvox;

        if nvox == 0

            warning('Empty VTA: %s', fname);

            Status{i} = 'Empty VTA';

            continue;

        end

        %% Extract voxel coordinates

        [x, y, z] = ind2sub(size(Y), find(mask));

        %% Compute geometric centroid in voxel coordinates

        voxelCentroid = [
            mean(x);
            mean(y);
            mean(z);
            1
        ];

        %% Convert voxel centroid to MNI coordinates (mm)

        mniCentroid = V.mat * voxelCentroid;

        Centroid_X(i) = mniCentroid(1);
        Centroid_Y(i) = mniCentroid(2);
        Centroid_Z(i) = mniCentroid(3);

        Status{i} = 'OK';

        fprintf( ...
            'VTA %3d | X = %8.3f  Y = %8.3f  Z = %8.3f | Voxels = %d\n', ...
            i, ...
            Centroid_X(i), ...
            Centroid_Y(i), ...
            Centroid_Z(i), ...
            nvox ...
        );

    catch ME

        warning('Error processing %s: %s', fname, ME.message);

        Status{i} = 'Error';

    end

end

%% ------------------------------------------------------------
% CREATE OUTPUT TABLE
% -------------------------------------------------------------

T = table( ...
    VTA_ID, ...
    Filename, ...
    Centroid_X, ...
    Centroid_Y, ...
    Centroid_Z, ...
    N_Voxels, ...
    Status ...
);

%% ------------------------------------------------------------
% SAVE RESULTS
% -------------------------------------------------------------

writetable(T, outputCSV);

save(outputMAT, 'T', ...
    'Centroid_X', ...
    'Centroid_Y', ...
    'Centroid_Z', ...
    'N_Voxels');

%% ------------------------------------------------------------
% SUMMARY
% -------------------------------------------------------------

nSuccess = sum(strcmp(Status, 'OK'));

fprintf('\n============================================\n');
fprintf('EXTRACTION COMPLETE\n');
fprintf('============================================\n');

fprintf('Total VTAs:       %d\n', N);
fprintf('Successful:       %d\n', nSuccess);
fprintf('Failed / Empty:   %d\n', N - nSuccess);

fprintf('\nCSV: %s\n', outputCSV);
fprintf('MAT: %s\n', outputMAT);

fprintf('============================================\n\n');

end