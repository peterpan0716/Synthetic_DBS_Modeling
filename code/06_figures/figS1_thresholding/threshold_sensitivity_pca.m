function threshold_sensitivity_pca()
% threshold_sensitivity_pca
% -------------------------------------------------------------------------
% Repeats the R-map PCA after thresholding the R-maps at four SD levels (up to 2 SD):
%     0.5, 1.0, 1.5, 2.0 SD
%
% Creates ONLY TWO FIGURES, modeled on the supplied example:
%   Figure A: Scree plot (eigenvalue vs. principal component)
%   Figure B: CUMULATIVE explained variance (%) vs. principal component
%
% Each figure overlays all four threshold levels using different colors,
% connected lines, and open circles. Both show PCs 1 through 25.
%
% Input: zscored_data_06272024.mat, written by code/05_pca/check_pca_loadings.m.
% Input and output location: the folder containing THIS function.
% Usage: threshold_sensitivity_pca
%
% Matching the original PCA analysis:
% - Use the first 1,000 columns of zscored_data.
% - For each column, calculate mean +/- k*SD ignoring NaNs.
% - Keep values >= the upper cutoff or <= the lower cutoff.
% - Replace other values with 0, while retaining original NaNs.
% - Exclude any row containing NaNs, as in pca(...,'Rows','complete').
% - Do NOT additionally z-score after thresholding.
%
% Scree eigenvalues are computed from the centered covariance matrix.
% These are mathematically equivalent to pca(...,'Rows','complete') latent.
% -------------------------------------------------------------------------

    workDir  = fileparts(mfilename('fullpath'));
    dataFile = fullfile(workDir, 'zscored_data_06272024.mat');

    thresholds = 0.5:0.5:2.0;
    nColumns   = 1000;
    nShowPCs   = 25;

    if ~isfile(dataFile)
        error('Cannot find %s. Put this function beside zscored_data_06272024.mat.', dataFile);
    end

    fprintf('Loading: %s\n', dataFile);
    S = load(dataFile, 'zscored_data');
    if ~isfield(S, 'zscored_data')
        error('The input MAT-file does not contain zscored_data.');
    end
    if size(S.zscored_data, 2) < nColumns
        error('Expected >= %d columns; found %d.', nColumns, size(S.zscored_data, 2));
    end

    X = double(S.zscored_data(:, 1:nColumns));
    clear S

    % Determine thresholds using the original (unthresholded) values.
    colMean = mean(X, 1, 'omitnan');
    colSD   = std(X, 0, 1, 'omitnan');

    % Exactly the same complete-case rows across all thresholds.
    nTotalRows = size(X, 1);
    X = X(all(~isnan(X), 2), :);
    if any(~isfinite(X(:)))
        error('Input has non-finite values other than NaN.');
    end
    nRows = size(X, 1);
    if nRows < 2
        error('Need at least two rows with no NaNs.');
    end
    fprintf('Complete-case rows: %d / %d | Columns: %d\n', ...
            nRows, nTotalRows, nColumns);

    nT    = numel(thresholds);
    nPC   = min([nShowPCs, nColumns, nRows - 1]);
    scree = nan(nPC, nT);
    cumulativeExplained = nan(nPC, nT);

    % Start from original complete-case matrix; thresholds increase, so
    % zeroing entries in place gives the same result as separate runs.
    for t = 1:nT
        k = thresholds(t);
        for j = 1:nColumns
            lo = colMean(j) - k * colSD(j);
            hi = colMean(j) + k * colSD(j);
            xj = X(:, j);
            xj(xj > lo & xj < hi) = 0;
            X(:, j) = xj;
        end

        % Covariance eigenvalues = pca latent eigenvalues (centered PCA).
        columnSum = sum(X, 1);
        C = (X.' * X - (columnSum.' * columnSum) / nRows) / (nRows - 1);
        C = (C + C.') / 2;
        eigenvalues = sort(real(eig(C)), 'descend');
        eigenvalues = max(eigenvalues, 0); % Numerical roundoff only.

        totalVariance = sum(eigenvalues);
        if totalVariance <= 0
            error('No variance left after thresholding at %.1f SD.', k);
        end

        explainedEachPC = (eigenvalues / totalVariance) * 100;
        scree(:, t) = eigenvalues(1:nPC);
        cumulativeExplained(:, t) = cumsum(explainedEachPC(1:nPC));

        fprintf('%.1f SD | PC1 = %.2f%% | PC1-5 = %.2f%% | PC1-%d = %.2f%%\n', ...
                k, explainedEachPC(1), sum(explainedEachPC(1:min(5,nPC))), ...
                nPC, cumulativeExplained(end,t));
    end

    % Plot style matches plot_vta_fc_pca_scree.m (colors = one per SD).
    pcs = 1:nPC;
    colors = lines(nT);
    names = arrayfun(@(v) sprintf('%.1f SD', v), thresholds, ...
                     'UniformOutput', false);

    % A -- Scree plot (eigenvalue vs. PC)
    fA = figure('Color','w','Position',[100 100 560 420]);
    axA = axes('Parent', fA); hold(axA, 'on');
    for t = 1:nT
        plot(axA, pcs, scree(:, t), '-o', 'Color', colors(t,:), ...
            'LineWidth', 3, 'MarkerSize', 10, ...
            'MarkerFaceColor', colors(t,:), 'DisplayName', names{t});
    end
    xlabel(axA, 'Principal Component');
    ylabel(axA, 'Eigenvalue');
    xlim(axA, [0.5 nPC+0.5]); ylim(axA, [0 max(scree(:))*1.05]);
    formatAxes(axA);
    legend(axA, 'show', 'Location', 'northeast', 'Box', 'off');
    hold(axA, 'off');

    % B -- Cumulative variance explained (%)
    fB = figure('Color','w','Position',[700 100 560 420]);
    axB = axes('Parent', fB); hold(axB, 'on');
    for t = 1:nT
        plot(axB, pcs, cumulativeExplained(:, t), '-o', 'Color', colors(t,:), ...
            'LineWidth', 3, 'MarkerSize', 10, ...
            'MarkerFaceColor', colors(t,:), 'DisplayName', names{t});
    end
    xlabel(axB, 'Principal Component');
    ylabel(axB, 'Cumulative Variance Explained (%)');
    xlim(axB, [0.5 nPC+0.5]); ylim(axB, [0 100]);
    formatAxes(axB);
    legend(axB, 'show', 'Location', 'southeast', 'Box', 'off');
    hold(axB, 'off');

    exportgraphics(fA, fullfile(workDir, 'RMAP_PCA_Scree_ThresholdOverlay_to2SD.png'), ...
                   'Resolution', 300);
    savefig(fA, fullfile(workDir, 'RMAP_PCA_Scree_ThresholdOverlay_to2SD.fig'));
    exportgraphics(fB, fullfile(workDir, 'RMAP_PCA_CumulativeVariance_ThresholdOverlay_to2SD.png'), ...
                   'Resolution', 300);
    savefig(fB, fullfile(workDir, 'RMAP_PCA_CumulativeVariance_ThresholdOverlay_to2SD.fig'));
    fprintf('\nSaved two figures (.fig and .png) to:\n%s\n', workDir);
end

function formatAxes(ax)
    set(ax, 'FontSize', 18, 'Box', 'off', 'TickDir', 'out', 'LineWidth', 1);
    grid(ax, 'on'); set(ax, 'GridAlpha', 0.15);
end
