function summary = rmap_pca(outDir, permCSV, nPC)
% SHUFFLED_RMAP_PCA
% RMAP_perm(v,s) = corr(FC_col(v,:)', I_s(perm)), I_s = (I_R + I_L)/2.
% ONE shared permutation of the 250 VTA labels is applied to every one of the
% 1000 sweetspots (permutation = identity reproduces RMAP_SW_col).
% Each RMAP column is z-scored over its finite voxels (sample SD, N-1), then
% PCA with voxels as observations and the 1000 RMAPs as variables
% (== pca(zscored_data,'rows','complete')). NO thresholding.
% PC sign rule: the largest |loading| of each PC is made positive.
%
% The 902629 x 1000 matrix is never stored; three block passes
% (column stats, 1000x1000 covariance, PC scores). Needs SPM12 (spm_vol,
% spm_write_vol).
%
% permCSV: 250x1 file of 1-based indices (e.g. perm_1based.csv written by
%          rmap_pca.py), so MATLAB and Python use the SAME shuffle.
%          Pass '' to draw a new one with rng(20260423).
%
%   summary = rmap_pca(outDir, permCSV, 10);

if nargin < 3, nPC = 10; end
%% ===== USER SETTINGS (edit before running) =====
% root: project folder that contains VTAS/, SW/, SW_IMPRV/ and FC/
root = '';  % <-- add the full path here (see README section 3)
if isempty(root), error('Set root in the USER SETTINGS block of this file.'); end
%% ================================================

fcMat = [root '/FC/GSP 1000 (Yeo 2011)_Full Set (Yeo 2011)/Fz_RENAME/FC_col.mat'];
refNii = [root '/FC/GSP 1000 (Yeo 2011)_Full Set (Yeo 2011)/Fz/comb_vta_1_func_seed_AvgR_Fz.nii'];
blockSize = 20000;
if ~exist(outDir,'dir'), mkdir(outDir); end
assert(exist('spm_vol','file')~=0 && exist('spm_write_vol','file')~=0, ...
    'Add SPM12 to the MATLAB path before running.');

%% Permutation
if isempty(permCSV)
    rng(20260423); perm = randperm(250)';
    writematrix(perm, fullfile(outDir,'perm_1based.csv'));
else
    perm = readmatrix(permCSV); perm = perm(:);
end
assert(isequal(sort(perm),(1:250)'), 'perm must be a permutation of 1:250');

%% Improvement scores (250 x 1000), columns in aa_R order (== RMAP_SW_col)
S = load([root '/SW_IMPRV/Right/aa_R.mat']); aaR = S.aa_R;
S = load([root '/SW_IMPRV/Left/aa_L.mat']);  aaL = S.aa_L;
I = zeros(250,1000);
for j = 1:1000
    R_ = load([root '/SW_IMPRV/Right/' aaR(j).name]);
    L_ = load([root '/SW_IMPRV/Left/'  aaL(j).name]);
    I(:,j) = (R_.I(:) + L_.I(:))./2;
end
I = I(perm,:);                          % shuffle VTA labels, same for all sweetspots
I = I - mean(I,1);
I = I ./ sqrt(sum(I.^2,1));             % unit-norm columns -> corr = Fn * I

S = load(fcMat); FC = S.FC_col; clear S;   % 902629 x 250
nVox = size(FC,1);
starts = 1:blockSize:nVox;

%% Pass 1: column mean / SD over finite voxels
s1 = zeros(1,1000); n = 0;
for lo = starts
    [R,g] = rmapBlock(FC,lo,min(nVox,lo+blockSize-1),I);
    s1 = s1 + sum(R(g,:),1); n = n + nnz(g);
end
mu = s1./n; s2 = zeros(1,1000);
for lo = starts
    [R,g] = rmapBlock(FC,lo,min(nVox,lo+blockSize-1),I);
    s2 = s2 + sum((R(g,:)-mu).^2,1);
end
sd = sqrt(s2./(n-1));

%% Pass 2: covariance of z-scored columns
C = zeros(1000); zs = zeros(1,1000);
for lo = starts
    [R,g] = rmapBlock(FC,lo,min(nVox,lo+blockSize-1),I);
    Z = (R(g,:)-mu)./sd;
    C = C + Z'*Z; zs = zs + sum(Z,1);
end
zm = zs./n;
C = (C - n*(zm'*zm))./(n-1); C = (C+C')/2;
[U,D] = eig(C,'vector');
[latent,idx] = sort(real(D),'descend');
coeff = real(U(:,idx)); latent = max(latent,0);
for k = 1:1000
    [~,im] = max(abs(coeff(:,k)));
    if coeff(im,k) < 0, coeff(:,k) = -coeff(:,k); end
end
explained = 100*latent./sum(latent);
loadings = coeff .* repmat(sqrt(latent)',1000,1);

%% Pass 3: PC scores of first nPC components -> NIfTI on the FC grid
vol = nan(nVox,nPC,'single'); W = coeff(:,1:nPC);
for lo = starts
    hi = min(nVox,lo+blockSize-1);
    [R,g] = rmapBlock(FC,lo,hi,I);
    Z = (R(g,:)-mu)./sd;
    sc = nan(hi-lo+1,nPC); sc(g,:) = (Z-zm)*W;
    vol(lo:hi,:) = single(sc);
end
V = spm_vol(refNii);
for k = 1:nPC
    Vo = V; Vo.fname = fullfile(outDir,sprintf('Shuffled_PC%d_mat.nii',k));
    Vo.dt = [16 0]; Vo.pinfo = [1;0;0]; Vo.descrip = 'Shuffled RMAP PC score';
    spm_write_vol(Vo,reshape(double(vol(:,k)),V.dim(1:3)));
end

save(fullfile(outDir,'PCA_results_mat.mat'),'coeff','latent','explained','perm', ...
    'mu','sd','n','-v7.3');
summary = struct('nFinite',n,'explained',explained(1:10),'minLoading',min(loadings(:)), ...
    'maxLoading',max(loadings(:)));
fprintf('finite voxels %d / %d\nloadings range [%.4f, %.4f]\nexplained PC1-10 (%%): %s\n', ...
    n,nVox,min(loadings(:)),max(loadings(:)),mat2str(round(explained(1:10)',3)));
end

function [R,good] = rmapBlock(FC,lo,hi,I)
F  = FC(lo:hi,:);
Fc = F - mean(F,2);
den = sqrt(sum(Fc.^2,2));
good = den > 0;                          % constant voxel -> NaN, as MATLAB corr()
R = nan(hi-lo+1,1000);
R(good,:) = (Fc(good,:)./den(good)) * I;
end
