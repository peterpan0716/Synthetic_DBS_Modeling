function [pairTable, summary] = vta_distance_vs_fc_similarity()
% ANALYZE_COMBINEDVTA_DISTANCE_FC_SPEARMAN_ONLY
% -------------------------------------------------------------------------
% ONLY analysis:
%   X: Mean bilateral VTA centroid distance (MNI mm)
%   Y: Whole-brain FC-map SPATIAL Spearman correlation
%   Association across the unique VTA pairs: SPEARMAN rho (not Pearson).
%   P-value: two-sided, 5,000 VTA-label Mantel permutations.
%
% Plot: every unique VTA pair, a DOTTED black OLS straight line,
%       y-axis 0 to 1, NO legend, NO annotation for plot elements.
%
% CRITICAL: VTA geometry is derived from the CORRECT matching masks:
%   VTAS/Combined/comb_vta_<ID>.nii
%   Fz/comb_vta_<ID>_func_seed_AvgR_Fz.nii
% It never uses the mismatched l_vta_<ID> / r_vta_<ID> files.
%
% By default, reads the already-generated, validated COMBINED-VTA result
% MAT file (fast; no repeated NIfTI work). If that MAT is absent, it
% performs ONLY this analysis directly from the matching NIfTIs.
%
% FC spatial Spearman is calculated over the common set of finite,
% nonzero voxels (NaN and Inf excluded) across ALL included FC maps.
% The black OLS line fits RAW x/y values for display; the reported
% association coefficient and permutation test use rank correlations.
%
% USAGE:
%   [pairTable, summary] = vta_distance_vs_fc_similarity();
%
% REQUIRES: Statistics and Machine Learning Toolbox; SPM12 only if
%           computing from NIfTIs rather than the saved combined result.
% -------------------------------------------------------------------------

%% Settings
%% ===== USER SETTINGS (edit before running) =====
% RMAP_ROOT: project folder that contains VTAS/, SW/, SW_IMPRV/ and FC/
RMAP_ROOT = '';  % <-- add the full path here (see README section 3)
if isempty(RMAP_ROOT), error('Set RMAP_ROOT in the USER SETTINGS block of this file.'); end
%% ================================================
vtaDir = fullfile(RMAP_ROOT,'VTAS','Combined');
fcDir = [RMAP_ROOT '/FC/' ...
         'GSP 1000 (Yeo 2011)_Full Set (Yeo 2011)/Fz'];

priorMAT = fullfile(fcDir,'CombinedVTA_Dice_Distance_vs_FC_Spearman', ...
    'CombinedVTA_AllPairs_Dice_Distance_FCSpatialSpearman.mat');
outDir = fullfile(fcDir,'CombinedVTA_Distance_vs_FC_Spearman_ONLY');

nRequested = 250;
nPerm = 5000;
useSavedCombinedResults = true;    % fastest; set false to rebuild from NIfTIs
excludeZeroPaddedVoxels = true;
minCommonFCVoxels = 1000;
affineTolerance = 1e-4;

if ~exist(outDir,'dir'), mkdir(outDir); end
assert(exist('tiedrank','file')~=0 && exist('pdist','file')~=0 && ...
       exist('squareform','file')~=0 && exist('corr','file')~=0, ...
    'Statistics and Machine Learning Toolbox required.');

%% Load proven combined-VTA data or calculate from source NIfTI files.
if useSavedCombinedResults && exist(priorMAT,'file')==2
    fprintf('\nLoading matched COMBINED-VTA results (no NIfTI rereading)...\n%s\n',priorMAT);
    S = load(priorMAT,'pairTable','ids','DM','fcR','summary');
    assert(isfield(S,'ids') && isfield(S,'DM') && isfield(S,'fcR'), ...
        'Cached MAT lacks IDs, distance matrix, or FC similarity matrix.');
    ids = S.ids(:);
    DM = double(S.DM);
    fcR = double(S.fcR);
    n = numel(ids);
    assert(n>=4 && isequal(size(DM),[n,n]) && isequal(size(fcR),[n,n]), ...
        'Cached matrix dimensions disagree with VTA IDs.');
    assert(numel(unique(ids))==n,'Duplicate VTA IDs in cached data.');
    [ii,jj] = find(triu(true(n),1));
    idx = sub2ind([n,n],ii,jj);
    if isfield(S,'pairTable')
        old = S.pairTable;
        assert(height(old)==numel(idx) && ...
            isequal(old.VTA_1(:),ids(ii)) && isequal(old.VTA_2(:),ids(jj)), ...
            'Cached pairTable is not aligned with the saved matrices.');
        assert(max(abs(double(old.MeanBilateralCentroidDistance_mm(:)) ...
            -DM(idx)))<1e-5, ...
            'Cached pairTable distances differ from the distance matrix.');
        assert(max(abs(double(old.FC_SpatialSpearmanR(:)) ...
            -fcR(idx)))<1e-5, ...
            'Cached pairTable FC similarities differ from the FC matrix.');
    end
    nFCVoxels = NaN;
    if isfield(S,'summary') && isfield(S.summary,'N_FCCommonVoxels')
        nFCVoxels = S.summary.N_FCCommonVoxels;
    end
    fprintf('Loaded %d matched VTAs and %d unique pairs.\n',n,numel(idx));
else
    fprintf('\nRecomputing from matching COMBINED VTA and FC NIfTIs...\n');
    assert(exist('spm_vol','file')~=0 && exist('spm_read_vols','file')~=0, ...
        'SPM12 must be available when computing from NIfTIs.');

    ids = zeros(0,1);
    leftXYZ = zeros(0,3);
    rightXYZ = zeros(0,3);
    fcFiles = cell(0,1);
    commonMask = [];
    refV = [];

    % Identify valid matched pairs, extract hemisphere-specific centroids
    % directly from COMBINED masks, and build shared FC mask.
    for id = 1:nRequested
        vtaFile = fullfile(vtaDir,sprintf('comb_vta_%d.nii',id));
        fcFile  = fullfile(fcDir,sprintf('comb_vta_%d_func_seed_AvgR_Fz.nii',id));
        if exist(vtaFile,'file')~=2 || exist(fcFile,'file')~=2
            warning('Missing matched combined VTA or FC file for ID %d. Skipping.',id);
            continue;
        end

        V = spm_vol(vtaFile);
        F = spm_vol(fcFile);
        assert(numel(V)==1 && numel(F)==1,'Expected single-volume NIfTI for ID %d.',id);
        Z = spm_read_vols(V);
        positive = find(isfinite(Z) & Z>0);
        assert(~isempty(positive),'Combined VTA %d is empty.',id);
        [vx,vy,vz] = ind2sub(size(Z),positive);
        world = V.mat * [double(vx(:))';double(vy(:))'; ...
                         double(vz(:))';ones(1,numel(positive))];
        left = world(1,:)<0;
        right = world(1,:)>0;
        assert(any(left) && any(right), ...
            'Combined VTA %d is not bilateral in MNI coordinates.',id);
        cL = mean(world(1:3,left),2)';
        cR = mean(world(1:3,right),2)';

        if ~isempty(refV) && ...
           (~isequal(F.dim(1:3),refV.dim(1:3)) || ...
             max(abs(F.mat(:)-refV.mat(:)))>affineTolerance)
            error('FC grid/affine mismatch for VTA %d. Reslice FC maps first.',id);
        end
        Y = spm_read_vols(F);
        good = isfinite(Y(:));  % removes NaN and Inf
        if excludeZeroPaddedVoxels, good = good & (Y(:)~=0); end
        assert(any(good),'No valid FC voxels for VTA %d.',id);

        if isempty(refV), refV = F; end
        if isempty(commonMask), commonMask = good;
        else, commonMask = commonMask & good;
        end

        ids(end+1,1) = id; %#ok<AGROW>
        leftXYZ(end+1,:) = cL; %#ok<AGROW>
        rightXYZ(end+1,:) = cR; %#ok<AGROW>
        fcFiles{end+1,1} = fcFile; %#ok<AGROW>
        if mod(numel(ids),25)==0
            fprintf('  Checked %d matched VTAs\n',numel(ids));
        end
    end
    n = numel(ids);
    nFCVoxels = nnz(commonMask);
    assert(n>=4 && nFCVoxels>=minCommonFCVoxels, ...
        'Insufficient valid VTAs or common finite FC voxels.');
    fprintf('Valid VTAs: %d | Shared FC voxels: %d\n',n,nFCVoxels);

    % Rank each FC map over exactly the same finite, nonzero voxels.
    rankZ = zeros(nFCVoxels,n,'single');
    for k = 1:n
        Y = spm_read_vols(spm_vol(fcFiles{k}));
        r = tiedrank(double(Y(commonMask)));
        r = r-mean(r);
        rNorm = norm(r);
        assert(isfinite(rNorm) && rNorm>0, ...
            'FC map for VTA %d is constant over common brain voxels.',ids(k));
        rankZ(:,k) = single(r/rNorm);
        if mod(k,25)==0 || k==n
            fprintf('  Spatial Spearman: %d/%d FC maps ranked\n',k,n);
        end
    end
    fcR = double(rankZ'*rankZ);
    fcR = max(-1,min(1,(fcR+fcR')/2));
    fcR(1:n+1:end)=1;
    clear rankZ
    DL = squareform(pdist(leftXYZ,'euclidean'));
    DR = squareform(pdist(rightXYZ,'euclidean'));
    DM = (DL+DR)/2;
end

%% ONLY mean bilateral distance versus FC spatial Spearman.
n = numel(ids);
[ii,jj] = find(triu(true(n),1));
idx = sub2ind([n,n],ii,jj);
distance = double(DM(idx));
fcSpatialSpearman = double(fcR(idx));
assert(all(isfinite(distance)) && all(isfinite(fcSpatialSpearman)), ...
    'Distance or FC-similarity array contains NaNs or Infs.');

pairTable = table(ids(ii),ids(jj),distance,fcSpatialSpearman, ...
    'VariableNames',{'VTA_1','VTA_2', ...
    'MeanBilateralCentroidDistance_mm','FC_SpatialSpearmanR'});

%% Spearman ACROSS PAIRS + label-permutation (Mantel) inference.
% Rank both predictor and outcome across i<j; never permute pair rows.
x = tiedrank(distance);
y = tiedrank(fcSpatialSpearman);
x = x-mean(x);
y = y-mean(y);
nx = norm(x);
ny = norm(y);
assert(nx>0 && ny>0,'Cannot correlate a constant predictor/outcome.');
obsRho = (x'*y)/(nx*ny);

symRankY = zeros(n,n);
symRankY(idx) = y;
symRankY = symRankY+symRankY';

oldRng = rng;
restoreRng = onCleanup(@()rng(oldRng)); %#ok<NASGU>
rng(1,'twister');
permRho = zeros(nPerm,1);
fprintf('Running %d two-sided VTA-label Mantel permutations...\n',nPerm);
for k = 1:nPerm
    p = randperm(n);
    tmp = symRankY(p,p);
    permRho(k) = (x'*tmp(idx))/(nx*ny);
    if mod(k,1000)==0, fprintf('  Permutation %d/%d\n',k,nPerm); end
end
mantelP = (1+sum(abs(permRho)>=abs(obsRho)))/(nPerm+1);

% Dotted line is straight OLS fitted on the UNRANKED point cloud.
% It is a visual trend, not the model used for Spearman's rho / p-value.
fitCoef = polyfit(distance,fcSpatialSpearman,1);

%% Export exactly one scatter plot -- no legend.
fig = figure('Color','w','Position',[100 100 1000 720]);
scatter(distance,fcSpatialSpearman,8,'filled', ...
    'MarkerFaceColor',[0.18 0.48 0.72], ...
    'MarkerEdgeColor','none','MarkerFaceAlpha',0.10);
hold on;
xFit = linspace(min(distance),max(distance),200);
plot(xFit,polyval(fitCoef,xFit),'k:','LineWidth',2.8); % DOTTED
xlabel('Mean Bilateral VTA Centroid Distance (mm)');
ylabel('Whole-Brain Functional Connectivity Spatial Similarity (Spearman R)');
title('Distance-Dependent Similarity of VTA Whole-Brain Functional Connectivity', ...
    'FontWeight','bold','FontSize',14);
ylim([0 1]);
yticks(0:0.1:1);
legend off; % NO "Unique VTA pairs" / "OLS linear fit" annotation
grid on;
box off;
ax = gca;
set(ax,'FontSize',12,'LineWidth',1);
if isprop(ax,'Toolbar')
    try
        ax.Toolbar.Visible = 'off';
    catch
        % Some MATLAB versions do not expose toolbar visibility.
    end
end
set(fig,'ToolBar','none');

figBase = fullfile(outDir,'MeanBilateralDistance_vs_FCSpatialSpearman_Spearman');
exportgraphics(fig,[figBase '.png'],'Resolution',300);
savefig(fig,[figBase '.fig']);

%% Save only relevant statistics and pairwise values.
summary = struct();
summary.N_ValidVTAs = n;
summary.N_UniquePairs = height(pairTable);
summary.N_CommonFCVoxels = nFCVoxels;
summary.ValidVTA_IDs = ids;
summary.DistanceDefinition = ...
    'Mean of left/right centroid distances calculated from COMBINED bilateral VTAs';
summary.FCMetric = 'Whole-brain FC spatial Spearman across finite, nonzero common voxels';
summary.AssociationMetric = 'Spearman rho across unique VTA pairs';
summary.SpearmanRho = obsRho;
summary.MantelP = mantelP;
summary.N_Permutations = nPerm;
summary.Permutation = 'Two-sided, exchange combined VTA labels of full FC-similarity matrix';
summary.LineType = 'Dotted straight OLS fit to unranked pairs (visual only)';
summary.OLS_Slope = fitCoef(1);
summary.OLS_Intercept = fitCoef(2);
summary.OutputDirectory = outDir;

% Manuscript-ready figure caption with the ACTUAL Spearman correlation and
% its matching Mantel permutation p-value. Never reuse Pearson statistics.
% The caption is exported as editable text and printed to the console.
figureCaption = sprintf([ ...
    'Figure X. Distance-dependent similarity of VTA whole-brain functional connectivity. ' ...
    'Across %d bilateral stimulation volumes, each point represents one of %d unique VTA pairs. ' ...
    'Anatomical separation was quantified as the mean Euclidean distance between the ' ...
    'left- and right-hemisphere VTA centroids in MNI space. ' ...
    'Functional connectivity similarity was quantified using spatial Spearman correlation ' ...
    'between whole-brain Fisher-z connectivity fingerprints derived from the GSP-1000 ' ...
    'normative resting-state connectome. Greater anatomical separation was associated ' ...
    'with reduced whole-brain connectivity similarity (Spearman rho = %.3f, ' ...
    'two-sided Mantel permutation p = %.4g; %d permutations). ' ...
    'The dotted black line represents the ordinary least-squares linear fit.' ...
    ], n, height(pairTable), obsRho, mantelP, nPerm);
summary.FigureCaption = figureCaption;

captionPath = fullfile(outDir,'FigureCaption_Distance_vs_FC_Spearman.txt');
fid = fopen(captionPath,'wt');
assert(fid ~= -1,'Could not create caption file: %s',captionPath);
fprintf(fid,'%s\n',figureCaption);
fclose(fid);

writetable(pairTable,fullfile(outDir, ...
    'MeanBilateralDistance_vs_FCSpatialSpearman_Pairs.csv'));
save(fullfile(outDir,'MeanBilateralDistance_vs_FCSpatialSpearman.mat'), ...
    'pairTable','summary','ids','DM','fcR','permRho','fitCoef','-v7.3');

fprintf('\n==========================================================\n');
fprintf('COMBINED VTA DISTANCE vs WHOLE-BRAIN FC SPATIAL SPEARMAN\n');
fprintf('VTAs:                  %d\n',n);
fprintf('Unique pairs:          %d\n',height(pairTable));
fprintf('Across-pair Spearman:  rho = % .4f\n',obsRho);
fprintf('Mantel p (two-sided):  %.6f  (%d permutations)\n',mantelP,nPerm);
fprintf('OLS visualization:     y = %.6f*x + %.6f\n',fitCoef(1),fitCoef(2));
fprintf('Y limits:              [0, 1]\n');
fprintf('Figure caption:        %s\n',captionPath);
fprintf('Saved to:              %s\n',outDir);
fprintf('==========================================================\n\n');
fprintf('MANUSCRIPT FIGURE CAPTION (computed values):\n%s\n\n',figureCaption);
end
