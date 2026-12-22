function T = apres_site_profile(opts)
%APRES_SITE_PROFILE The radar's tidal response against depth AT an ApRES site, as a table.
%
%   The radar half of scripts/figures/apres_radar_depth.py: every block of
%   every line whose centre lies within opts.radius of the site, read from
%   the coherent tidal stack (scripts/diagnostics/tidal_stack.m) at each of
%   its depths, pooled first within each line and then across the lines,
%   each by inverse variance with the stack's own pass-jackknife errors.
%   The lines share no passes, so the line values are independent and
%   their scatter about the pooled value (scatter, chi2dof) is a real test
%   of the formal error; the blocks within one line share every pass and
%   are pooled as such - their mean, not a sample of independent draws.
%
%   The response is the column change between the stack's phase reference
%   and each depth, in mm per metre of tide. A reference offset is constant
%   in depth, so it moves dh but not the strain the figure differentiates.
%
%   opts (all optional): .site ('GA04'), .radius [m] (300), .file
%   ('tidal_stack_nozc.mat' in vdef.figureDir), .field ('a_t'), .sd_field
%   ('a_t_sd'), .out (data/EAGER_2022_<site>_radar_depth_profile.csv).
%   Writes the CSV and returns it as a table.
%
%   Columns: depth_m, pooled, formal (1/sqrt(sum w)), scatter (weighted
%   rms of the line values about the pool), chi2dof (of the line values
%   about the pool), coh (mean coherent-sum peak F_t of the cells used),
%   nval (cells used), then v_<line>, e_<line> per line.

if nargin < 1, opts = struct(); end
here = fileparts(mfilename('fullpath')); root = fileparts(fileparts(here));
addpath(root); addpath(fullfile(fileparts(here), 'figures'));     % read_apres_xy
def = struct('site', 'GA04', 'radius', 300, 'file', 'tidal_stack_nozc.mat', 'field', 'a_t', ...
  'sd_field', 'a_t_sd', 'out', '');
fn = fieldnames(def);
for i = 1:numel(fn), if ~isfield(opts, fn{i}) || isempty(opts.(fn{i})), opts.(fn{i}) = def.(fn{i}); end, end
if isempty(opts.out), opts.out = fullfile(root, 'data', sprintf('EAGER_2022_%s_radar_depth_profile.csv', opts.site)); end

AP = read_apres_xy(fullfile(root, 'data', 'gis', 'eastwind_2022_2023_apres_xy.txt'));
s = AP(strcmp({AP.name}, opts.site));
assert(~isempty(s), 'site %s not in the ApRES coordinate file', opts.site);
S = load(vdef.figureDir(opts.file)); OUT = S.OUT;
ps = projcrs(3031);
z = round(OUT(1).zsel(:)); nz = numel(z); nl = numel(OUT);     % nominal depths (the stack's zsel)
V = nan(nz, nl); E = nan(nz, nl); F = nan(nz, nl); N = zeros(nz, nl);
names = cell(1, nl);
for k = 1:nl
  O = OUT(k); names{k} = strrep(O.name, 'EAGER_2022_', '');
  % each line reads its nearest bin to the nominal depth, so the grids
  % differ by a fraction of a bin; refuse anything coarser than that
  assert(numel(O.zsel) == nz && max(abs(O.zsel(:) - z)) < 1, '%s is on a different depth grid', O.name);
  [x, y] = projfwd(ps, O.lat(:), O.lon(:));
  nb = find(hypot(x - s.x, y - s.y) <= opts.radius);
  if isempty(nb), continue; end
  a = 1e3*O.(opts.field)(:, nb); sd = 1e3*O.(opts.sd_field)(:, nb); w = 1./sd.^2;
  ok = isfinite(a) & isfinite(w) & w > 0; w(~ok) = 0; a(~ok) = 0;
  V(:, k) = sum(w.*a, 2) ./ sum(w, 2);
  % the blocks of one line share their passes: the line's error is their
  % mean error, not the error of independent draws
  sd(~ok) = NaN; E(:, k) = mean(sd, 2, 'omitnan');
  Ft = O.F_t(:, nb); Ft(~ok) = NaN; F(:, k) = mean(Ft, 2, 'omitnan');
  N(:, k) = sum(ok, 2);
  fprintf('%s: %d block(s) within %.0f m of %s\n', names{k}, numel(nb), opts.radius, opts.site);
end
W = 1./E.^2; W(~isfinite(W) | ~isfinite(V)) = 0; V0 = V; V0(W == 0) = 0;
pooled = sum(W.*V0, 2) ./ sum(W, 2); formal = 1./sqrt(sum(W, 2));
nlines = sum(W > 0, 2);
r = (V0 - pooled).*sqrt(W);
chi2dof = sum(r.^2, 2) ./ max(nlines - 1, 1);
scatter = sqrt(sum(W.*(V0 - pooled).^2, 2) ./ sum(W, 2));
bad = nlines == 0; pooled(bad) = NaN; formal(bad) = NaN; chi2dof(nlines < 2) = NaN; scatter(bad) = NaN;
T = table(z, pooled, formal, scatter, chi2dof, mean(F, 2, 'omitnan'), sum(N, 2), ...
  'VariableNames', {'depth_m', 'pooled', 'formal', 'scatter', 'chi2dof', 'coh', 'nval'});
for k = 1:nl
  T.(['v_' names{k}]) = V(:, k); T.(['e_' names{k}]) = E(:, k);
end
T = T(~bad, :);
writetable(T, opts.out);
fprintf('Wrote %s: %d depths, %s within %.0f m, from %s (%s)\n', opts.out, height(T), opts.site, ...
  opts.radius, opts.file, opts.field);
end
