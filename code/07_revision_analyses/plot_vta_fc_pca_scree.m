%% plot_vta_fc_pca_scree.m
% Two separate figures from the 250-VTA whole-brain FC PCA:
%   (1) scree plot (% variance explained per PC)
%   (2) cumulative % variance explained
% No in-plot text annotations: only markers, lines, axes, and axis labels.

clear; clc;

%% ===== USER SETTINGS (edit before running) =====
% RMAP_ROOT: project folder that contains VTAS/, SW/, SW_IMPRV/ and FC/
RMAP_ROOT = '';  % <-- add the full path here (see README section 3)
if isempty(RMAP_ROOT), error('Set RMAP_ROOT in the USER SETTINGS block of this file.'); end
%% ================================================
pcaDir = [RMAP_ROOT '/FC/' ...
          'GSP 1000 (Yeo 2011)_Full Set (Yeo 2011)/Fz/250VTA_Unthresholded_FC_PCA'];
outDir = pcaDir;          % where PNG/FIG are saved
nPC    = 15;              % number of PCs to display (max 250)

T   = readtable(fullfile(pcaDir,'PCA_VarianceExplained.csv'));
ev  = T.Eigenvalue;         % scree: raw eigenvalues

cum = T.CumulativePercent;
x   = 1:nPC;

lineCol = [0 0 0];

%% (1) Scree plot
f1 = figure('Color','w','Position',[100 100 560 420]);
plot(x, ev(x), '-o', 'Color',lineCol, 'LineWidth',3, ...
    'MarkerSize',10, 'MarkerFaceColor',lineCol);
xlabel('Principal Component');
ylabel('Eigenvalue');
xlim([0.5 nPC+0.5]); ylim([0 max(ev(x))*1.05]);
set(gca,'FontSize',18,'Box','off','TickDir','out','LineWidth',1);
grid on; set(gca,'GridAlpha',0.15);

%% (2) Cumulative variance explained
f2 = figure('Color','w','Position',[700 100 560 420]);
plot(x, cum(x), '-o', 'Color',lineCol, 'LineWidth',3, ...
    'MarkerSize',10, 'MarkerFaceColor',lineCol);
xlabel('Principal Component');
ylabel('Cumulative Variance Explained (%)');
xlim([0.5 nPC+0.5]); ylim([0 100]);
set(gca,'FontSize',18,'Box','off','TickDir','out','LineWidth',1);
grid on; set(gca,'GridAlpha',0.15);

%% Save
exportgraphics(f1, fullfile(outDir,'VTA_FC_PCA_Scree_Eigenvalue.png'), 'Resolution',300);
exportgraphics(f2, fullfile(outDir,'VTA_FC_PCA_CumulativeVariance.png'), 'Resolution',300);
savefig(f1, fullfile(outDir,'VTA_FC_PCA_Scree_Eigenvalue.fig'));
savefig(f2, fullfile(outDir,'VTA_FC_PCA_CumulativeVariance.fig'));

%% (3) Combined: scree (left) + cumulative (right) in one figure
f3 = figure('Color','w','Position',[100 100 1120 420]);
tl = tiledlayout(f3,1,2,'TileSpacing','compact','Padding','compact');

ax1 = nexttile(tl);
plot(ax1, x, ev(x), '-o', 'Color',lineCol, 'LineWidth',1.5, ...
    'MarkerSize',6, 'MarkerFaceColor',lineCol);
xlabel(ax1,'Principal component'); ylabel(ax1,'Eigenvalue');
xlim(ax1,[0.5 nPC+0.5]); ylim(ax1,[0 max(ev(x))*1.05]);
set(ax1,'FontSize',12,'Box','off','TickDir','out','LineWidth',1);
grid(ax1,'on'); set(ax1,'GridAlpha',0.15);

ax2 = nexttile(tl);
plot(ax2, x, cum(x), '-o', 'Color',lineCol, 'LineWidth',1.5, ...
    'MarkerSize',6, 'MarkerFaceColor',lineCol);
xlabel(ax2,'Principal component'); ylabel(ax2,'Cumulative variance explained (%)');
xlim(ax2,[0.5 nPC+0.5]); ylim(ax2,[0 100]);
set(ax2,'FontSize',12,'Box','off','TickDir','out','LineWidth',1);
grid(ax2,'on'); set(ax2,'GridAlpha',0.15);

exportgraphics(f3, fullfile(outDir,'VTA_FC_PCA_Scree_Eigenvalue_and_Cumulative.png'), 'Resolution',300);
savefig(f3, fullfile(outDir,'VTA_FC_PCA_Scree_Eigenvalue_and_Cumulative.fig'));
