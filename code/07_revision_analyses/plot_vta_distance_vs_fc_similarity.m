%% plot_vta_distance_vs_fc_similarity.m
% Regenerates the distance vs. whole-brain FC spatial similarity scatter from the
% saved pair table (same style as vta_distance_vs_fc_similarity.m)
% and adds the in-plot statistics annotation.
% Statistics: Spearman rho is recomputed here from the 31,125 pairs; the two-sided
% Mantel permutation p-value (5000 permutations) is taken from the saved analysis
% (FigureCaption_Distance_vs_FC_Spearman.txt), not recomputed.

clear; clc;

%% ===== USER SETTINGS (edit before running) =====
% RMAP_ROOT: project folder that contains VTAS/, SW/, SW_IMPRV/ and FC/
RMAP_ROOT = '';  % <-- add the full path here (see README section 3)
if isempty(RMAP_ROOT), error('Set RMAP_ROOT in the USER SETTINGS block of this file.'); end
%% ================================================
pairCSV = [RMAP_ROOT '/FC/' ...
    'GSP 1000 (Yeo 2011)_Full Set (Yeo 2011)/Fz/' ...
    'CombinedVTA_Distance_vs_FC_Spearman_ONLY/' ...
    'MeanBilateralDistance_vs_FCSpatialSpearman_Pairs.csv'];
outDir  = pwd;  % <-- folder where the figure is written (default: current folder)
mantelP = 0.0002;                       % saved result, 5000 permutations, two-sided

T = readtable(pairCSV);
distance = T.MeanBilateralCentroidDistance_mm;
fcSim    = T.FC_SpatialSpearmanR;
rho      = corr(distance, fcSim, 'Type', 'Spearman');
fprintf('Pairs: %d | Spearman rho = %.4f\n', height(T), rho);

fitCoef = polyfit(distance, fcSim, 1);  % dotted OLS line, visual only

fig = figure('Color','w','Position',[100 100 1000 720]);
scatter(distance, fcSim, 8, 'filled', ...
    'MarkerFaceColor',[0.18 0.48 0.72], 'MarkerEdgeColor','none', 'MarkerFaceAlpha',0.10);
hold on;
xFit = linspace(min(distance), max(distance), 200);
plot(xFit, polyval(fitCoef, xFit), 'k:', 'LineWidth', 2.8);
xlabel('Mean Bilateral VTA Centroid Distance (mm)');
ylabel('Whole-Brain Functional Connectivity Spatial Similarity (Spearman R)');
title('Distance-Dependent Similarity of VTA Whole-Brain Functional Connectivity', ...
    'FontWeight','bold','FontSize',14);
xlim([0 14]); ylim([0 1]); yticks(0:0.1:1);
grid on; box off; legend off;
ax = gca; set(ax,'FontSize',12,'LineWidth',1);

% In-plot annotation (as in the manuscript figure)
txt = sprintf('r = %s%.3f; two-sided Mantel permutation p = %.4f', char(8722), abs(rho), mantelP);
text(ax, 0.5, 0.10, txt, 'FontSize', 16, 'VerticalAlignment','middle');

try, ax.Toolbar.Visible = 'off'; catch, end
set(fig,'ToolBar','none');

exportgraphics(fig, fullfile(outDir,'Distance_VTA_annotated.png'), 'Resolution',300);
savefig(fig, fullfile(outDir,'Distance_VTA_annotated.fig'));
