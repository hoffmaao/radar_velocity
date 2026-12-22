function flexure_hmc_figure(opts)
%FLEXURE_HMC_FIGURE The sampled flexure posteriors: E', nu, and the synthetic recoveries.
%
%   (a) E' = E/(1 - nu^2) per line for every data combination of
%       scripts/diagnostics/flexure_hmc.m: GPS heights alone, the radar
%       alone at an assumed nu of 0.30 and 0.45, GPS and radar jointly, and
%       jointly with ApRES. Dot the median, thick bar the 68% and thin bar
%       the 95% interval.
%   (b) nu from the joint fits, where it is sampled.
%   (c) the synthetic runs against their injected truth (E' 3.7 GPa).
%
%   A run that fails the convergence gate (R-hat, ESS, step halving) is
%   drawn as an open grey marker at its median with no interval: shown, so
%   nothing is hidden, but not read as a measurement.
%
%   Reads opts.dir (figs/hmc/fhmc_<job>.mat, saved by the server job
%   script); writes EAGER_2022_flexure_hmc.png.

if nargin < 1, opts = struct(); end
here = fileparts(mfilename('fullpath'));
addpath(fileparts(fileparts(here))); addpath(here);
if ~isfield(opts, 'dir') || isempty(opts.dir), opts.dir = vdef.figureDir('hmc'); end
if ~isfield(opts, 'out_dir') || isempty(opts.out_dir), opts.out_dir = vdef.figureDir(); end

modes = {'gps', 'radar30', 'radar45', 'joint', 'jointap'};
% TeX nu, no parentheses: TeX pads them, and a Unicode nu reads as v in this font
mname = {'GPS', 'Radar \nu=0.30', 'Radar \nu=0.45', 'Joint', 'Joint + ApRES'};
mcol = [0.35 0.35 0.35; 0.165 0.471 0.839; 0.10 0.30 0.60; 0.698 0.094 0.169; 0.85 0.45 0.10];
mmk = {'s', 'o', 'o', 'd', '^'};
lines = 1:4; grey = [0.6 0.6 0.6]; ink = [0 0 0];
FS = 10; LFS = 11;

[h, GRL] = grl_figure(170, 132); set(0, 'CurrentFigure', h);

% (a) E' per line and data combination
ax = axes('parent', h, 'Position', [0.10 0.19 0.40 0.75]); hold(ax, 'on');
y = 0; yt = []; ytl = {}; hl = gobjects(1, numel(modes));
for k = lines
  for m = 1:numel(modes)
    y = y + 1;
    R = loadrun(opts.dir, sprintf('%s_GL%d', modes{m}, k));
    if isempty(R), continue; end
    draw_row(ax, R.Ep_q, y, R.gate_pass, mcol(m,:), mmk{m}, grey);
  end
  yt(end+1) = y - (numel(modes) - 1)/2; ytl{end+1} = sprintf('GL%d', k); %#ok<AGROW>
  y = y + 1;
  if k < lines(end), plot(ax, [0.1 100], (y + 0.0)*[1 1], '-', 'Color', [0.85 0.85 0.85], 'LineWidth', 0.5); end
end
set(ax, 'XScale', 'log', 'XLim', [0.15 30], 'YLim', [0.3 y - 0.3], 'YDir', 'reverse', 'YTick', yt, 'YTickLabel', ytl, ...
  'FontSize', FS, 'TickDir', 'out', 'Box', 'off', 'XColor', ink, 'YColor', ink, 'XTick', [0.3 1 3 10 30]);
grid(ax, 'on'); set(ax, 'YGrid', 'off', 'GridAlpha', 0.15);
xlabel(ax, 'Modulus E'' (GPa)', 'FontSize', LFS);
title(ax, '(a)', 'FontWeight', 'normal', 'FontSize', LFS, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.005 0]);
% the key from stand-in markers, filled: a mode's last drawn row may be a
% failed (open grey) run and would mislabel the mode
for m = 1:numel(modes)
  hl(m) = plot(ax, NaN, NaN, mmk{m}, 'MarkerSize', 7, 'MarkerFaceColor', mcol(m,:), 'MarkerEdgeColor', 'w');
end
hl(end+1) = plot(ax, NaN, NaN, 'o', 'MarkerSize', 7, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', grey);
% below the panels, clear of every row
legend(ax, hl, [mname {'Not converged'}], 'Position', [0.06 0.005 0.90 0.05], 'NumColumns', 6, 'FontSize', 9, 'Box', 'off');

% (b) nu from the joint fits
ax = axes('parent', h, 'Position', [0.60 0.59 0.37 0.35]); hold(ax, 'on');
y = 0; yt = [];
for k = lines
  for m = find(ismember(modes, {'joint', 'jointap'}))
    y = y + 1;
    R = loadrun(opts.dir, sprintf('%s_GL%d', modes{m}, k));
    if isempty(R), continue; end
    draw_row(ax, R.nu_q, y, R.gate_pass, mcol(m,:), mmk{m}, grey);
  end
  yt(end+1) = y - 0.5; y = y + 0.6; %#ok<AGROW>
end
plot(ax, 0.3*[1 1], [0 y + 1], ':', 'Color', ink, 'LineWidth', 0.8);    % elastic ice
plot(ax, 0.5*[1 1], [0 y + 1], '--', 'Color', grey, 'LineWidth', 0.8);  % incompressible
set(ax, 'XLim', [0 0.52], 'YLim', [0.3 y], 'YDir', 'reverse', 'YTick', yt, 'YTickLabel', ytl, 'FontSize', FS, ...
  'TickDir', 'out', 'Box', 'off', 'XColor', ink, 'YColor', ink);
grid(ax, 'on'); set(ax, 'YGrid', 'off', 'GridAlpha', 0.15);
xlabel(ax, 'Poisson ratio', 'FontSize', LFS);
title(ax, '(b)', 'FontWeight', 'normal', 'FontSize', LFS, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.005 0]);

% (c) synthetic recoveries against the injected truth
ax = axes('parent', h, 'Position', [0.60 0.19 0.37 0.27]); hold(ax, 'on');
syn = {'syn_gps', 'GPS', 1; 'syn_radar', 'Radar', 2; 'syn_joint30', 'Joint', 4; 'syn_jointap', 'Joint + ApRES', 5};
for j = 1:size(syn, 1)
  R = loadrun(opts.dir, syn{j,1});
  if isempty(R), continue; end
  draw_row(ax, R.Ep_q, j, R.gate_pass, mcol(syn{j,3},:), mmk{syn{j,3}}, grey);
end
plot(ax, 3.7*[1 1], [0 size(syn, 1) + 1], '-', 'Color', ink, 'LineWidth', 1.0);   % the truth
set(ax, 'XScale', 'log', 'XLim', [1 12], 'YLim', [0.4 size(syn, 1) + 0.6], 'YDir', 'reverse', 'YTick', 1:size(syn, 1), ...
  'YTickLabel', syn(:,2), 'FontSize', FS, 'TickDir', 'out', 'Box', 'off', 'XColor', ink, 'YColor', ink, 'XTick', [1 2 3.7 6 10]);
grid(ax, 'on'); set(ax, 'YGrid', 'off', 'GridAlpha', 0.15);
xlabel(ax, 'Recovered E'' (GPa)', 'FontSize', LFS);
title(ax, '(c)', 'FontWeight', 'normal', 'FontSize', LFS, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.005 0]);

out_fn = fullfile(opts.out_dir, 'EAGER_2022_flexure_hmc.png');
print(h, out_fn, '-dpng', sprintf('-r%d', GRL.dpi)); close(h);
fprintf('Wrote %s\n', out_fn);
end

function R = loadrun(d, job)
R = []; f = fullfile(d, sprintf('fhmc_%s.mat', job));
if exist(f, 'file'), S = load(f); R = S.R; end
end

function draw_row(ax, q, y, pass, col, mk, grey)
% q = [2.5 16 50 84 97.5] percentiles
if pass
  plot(ax, q([1 5]), [y y], '-', 'Color', col, 'LineWidth', 1.0);
  plot(ax, q([2 4]), [y y], '-', 'Color', col, 'LineWidth', 3.0);
  plot(ax, q(3), y, mk, 'MarkerSize', 7, 'MarkerFaceColor', col, 'MarkerEdgeColor', 'w', 'LineWidth', 0.8);
else
  plot(ax, q(3), y, mk, 'MarkerSize', 7, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', grey, 'LineWidth', 1.0);
end
end
