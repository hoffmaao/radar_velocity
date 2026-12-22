function OUT = elastic_modulus_strain(opts)
%ELASTIC_MODULUS_STRAIN The effective modulus from the radar alone: no receiver heights in it.
%
%   scripts/diagnostics/elastic_modulus.m fits the beam to the receivers'
%   surface admittance, and its joint cases add the englacial strain to
%   those rows. The joint fit is not a test of agreement: the surface rows
%   are far more precise than the strain rows, so the joint modulus IS the
%   surface modulus whatever the radar says. This driver makes the second,
%   independent estimate. Per line:
%
%     observable  the gradient of tidal strain with depth, g(x) =
%                 d2a/dz2, of the stack's response a(x, z) referenced at
%                 60 m (tidal_stack_nozc_ref60.mat, a_t): per 200 m block,
%                 the curvature of a quadratic fitted to a over depth from
%                 opts.z_top (70 m) to opts.base_gap (30 m) above the ice
%                 base, its sigma the delete-one-pass jackknife of the
%                 same fit (a_t_jk). Nothing above 70 m enters, and a term
%                 uniform or linear in depth cannot reach a curvature.
%     model       g = -nu/(1-nu) * w''(x), w the beam of
%                 vdef.beamFlexure on the tracked bed (the thickness
%                 profile saved with the surface fits; it is the radar's),
%                 vdef.invertElasticModulus strain only, kind 'gradient'.
%     amplitude   fixed at 1: the freely floating shelf follows the tide.
%                 That is an assumption about the far field, not a
%                 receiver measurement.
%     free        E* and the clamp position.
%
%   Then, as scripts/figures/elasticity_map.m does for the receivers, a
%   1 km patch slides along the line and the modulus is refitted inside it
%   with the rest of the beam at the line's own strain fit, beside a
%   constant-modulus control (synthetic gradients from that fit with the
%   line's own sigmas, same patches).
%
%   The four lines share no passes, so their profiled misfits add: the
%   combined modulus is the minimum of the sum, its interval where the sum
%   rises by one (in units of each line's own s2).
%
%   WHAT AGREEMENT WOULD LOOK LIKE. At these lines' noise the estimator is
%   not unbiased: noise in a gradient profile reads as curvature, and
%   curvature as a softer beam (scripts/test_beam_flexure.m, check 18). So
%   the receivers' modulus is not compared with the radar's number
%   directly but through the estimator: opts.n_mc times, each line's
%   gradients are drawn from the RECEIVERS' beam (its modulus and clamp,
%   amplitude 1) with the line's own sigmas, and pushed through the same
%   strain-only fit and the same combination. OUT.mc holds the moduli that
%   come back; the radar is consistent with the receivers if its combined
%   modulus is an ordinary draw from them.
%
%   Along-track positions are carried in the coordinate the saved fits
%   use; it is a coordinate only (the clamp is fitted), and the figure
%   draws the result against distance along the survey.
%
%   opts, all optional:
%     .fit_file    saved surface fits, for the thickness profiles and the
%                  receivers-only moduli printed beside the radar's
%                  (default flexure_fit_cats.mat in vdef.figureDir)
%     .stack_file  default tidal_stack_nozc_ref60.mat
%     .z_top, .base_gap   depth interval of the quadratic [m] (70, 30)
%     .patch_w     patch width [m] (default 1000)
%     .n_mc        draws of the receivers'-beam Monte Carlo (default 100;
%                  0 skips it)
%     .nu          Poisson's ratio (default: vdef.beamFlexure's)
%     .out_dir     default vdef.figureDir()
%
%   Writes <figs>/elasticity_strain_gradient.mat (OUT). Draw it with
%   scripts/figures/elasticity_profile.py.
%
%   See also elastic_modulus, vdef.invertElasticModulus, tidal_stack.

if nargin < 1 || isempty(opts), opts = struct(); end
here = fileparts(mfilename('fullpath')); addpath(fileparts(fileparts(here)));
def = struct('fit_file', 'flexure_fit_cats.mat', 'stack_file', 'tidal_stack_nozc_ref60.mat', ...
  'z_top', 70, 'base_gap', 30, 'patch_w', 1000, 'n_mc', 100, 'nu', [], 'out_dir', vdef.figureDir());
fn = fieldnames(def);
for i = 1:numel(fn), if ~isfield(opts, fn{i}), opts.(fn{i}) = def.(fn{i}); end, end
F = load(fullfile(opts.out_dir, opts.fit_file)); F = F.(char(fieldnames(F)));
S = load(fullfile(opts.out_dir, opts.stack_file)); S = S.OUT;
cA = find(strcmp(F.cases, 'a(x) only'), 1);
E_GRID = logspace(log10(0.05e9), log10(30e9), 61);
X0_GRID = -6000:250:1000;
rand('seed', 11); randn('seed', 11);   %#ok<RAND> % the control is reproducible

LN = struct('name', {}, 'x', {}, 'along', {}, 'lat', {}, 'lon', {}, 'g', {}, 'g_sd', {}, 'fit', {}, ...
  'E_gps', {}, 'E_gps_lo', {}, 'E_gps_hi', {}, 'g_gps', {}, 'io', {}, 'xc', {}, 'E', {}, 'lo', {}, 'hi', {}, 'Ec', {});
for i = 1:numel(F.lines)
  O = S(strcmp({S.name}, F.lines(i).name));
  if isempty(O), continue; end
  Rg = F.fits{cA, i};
  [g, gs] = strain_gradient(O, opts.z_top, opts.base_gap);
  x = O.x_sea(:);
  ok = isfinite(g) & isfinite(gs) & gs > 0;
  bw = median(diff(sort(O.along(:))));
  io = struct('h', Rg.h_spec, 'amplitude', 1, 'E_grid', E_GRID, 'x0_grid', X0_GRID(X0_GRID < max(x(ok))), ...
    'strain', struct('x', x(ok), 'y', g(ok), 'sigma', gs(ok), 'kind', 'gradient', 'avg_width', bw));
  if ~isempty(opts.nu), io.beam = struct('nu', opts.nu); end
  R = vdef.invertElasticModulus([], [], io);
  nm = strrep(F.lines(i).name, 'EAGER_2022_', '');
  fprintf(['\n=== %s: %d blocks, gradient %+.1f to %+.1f e-7 per m^2 (median sigma %.1f) ===\n' ...
    'radar only     E* = %5.2f GPa [%.2f, %.2f], clamp %+.2f km, chi2 %.2f, interior %d\n' ...
    'receivers only E* = %5.2f GPa [%.2f, %.2f], clamp %+.2f km\n'], nm, nnz(ok), 1e7*min(g(ok)), 1e7*max(g(ok)), ...
    1e7*median(gs(ok)), R.E/1e9, R.E_lo/1e9, R.E_hi/1e9, R.x0/1e3, R.chi2_strain, R.interior, ...
    Rg.E/1e9, Rg.E_lo/1e9, Rg.E_hi/1e9, Rg.x0/1e3);

  % what the receivers' beam predicts for these blocks: the same model at their modulus and clamp
  % (a search confined to 0.1% of it), whatever the data
  ig = io; ig.E_grid = Rg.E*[0.999 1 1.001]; ig.x0_grid = Rg.x0;
  Rm = vdef.invertElasticModulus([], [], ig);
  fprintf('receivers'' beam against the radar gradients: chi2 %.2f (radar''s own fit %.2f)\n', Rm.chi2_strain, R.chi2_strain);

  % local modulus: 1 km patches, the rest of the beam at this line's own strain fit
  xs = sort(x(ok)); xc = xs(:).';
  Ei = nan(size(xc)); loi = Ei; hii = Ei; Eci = Ei;
  yc = R.strain_model + R.strain_sigma .* randn(size(R.strain_sigma));
  base = io; base.x0_grid = R.x0; base.E_grid = logspace(log10(R.E/12), log10(R.E*12), 31);
  base.strain.x = R.strain_x; base.strain.y = R.strain_obs; base.strain.sigma = R.strain_sigma;
  for p = 1:numel(xc)
    po = base; po.E_patch = struct('lo', xc(p) - opts.patch_w/2, 'hi', xc(p) + opts.patch_w/2, 'E_ref', R.E);
    Rp = vdef.invertElasticModulus([], [], po);
    Ei(p) = Rp.E;
    if Rp.interior, loi(p) = Rp.E_lo; hii(p) = Rp.E_hi; end
    pc = po; pc.strain.y = yc;
    Rc = vdef.invertElasticModulus([], [], pc);
    Eci(p) = Rc.E;
  end
  fprintf('%9s %8s %8s %8s %10s\n', 'x km', 'E GPa', 'lo', 'hi', 'control');
  for p = 1:numel(xc)
    fprintf('%9.2f %8.2f %8.2f %8.2f %10.2f\n', xc(p)/1e3, Ei(p)/1e9, loi(p)/1e9, hii(p)/1e9, Eci(p)/1e9);
  end
  along = interp1(x, O.along(:), xc); lat = interp1(x, O.lat(:), xc); lon = interp1(x, O.lon(:), xc);
  LN(end+1) = struct('name', F.lines(i).name, 'x', x, 'along', O.along(:), 'lat', O.lat(:), 'lon', O.lon(:), ...
    'g', g, 'g_sd', gs, 'fit', R, 'E_gps', Rg.E, 'E_gps_lo', Rg.E_lo, 'E_gps_hi', Rg.E_hi, ...
    'g_gps', struct('x', Rm.strain_x, 'g', Rm.strain_model, 'sigma', Rm.strain_sigma, 'chi2', Rm.chi2_strain), 'io', io, ...
    'xc', struct('x', xc, 'along', along, 'lat', lat, 'lon', lon), 'E', Ei, 'lo', loi, 'hi', hii, 'Ec', Eci); %#ok<AGROW>
end

% the lines together: they share no passes, so the profiled misfits add
C = struct('radar', combine(arrayfun(@(l) l.fit, LN, 'UniformOutput', false), E_GRID), ...
           'gps', combine(F.fits(cA, :), E_GRID));
fprintf('\n%d lines together: radar only E* = %.2f GPa [%.2f, %.2f]; receivers only %.2f [%.2f, %.2f]\n', numel(LN), ...
  C.radar.E/1e9, C.radar.E_lo/1e9, C.radar.E_hi/1e9, C.gps.E/1e9, C.gps.E_lo/1e9, C.gps.E_hi/1e9);
dJ = interp1(log10(E_GRID), C.radar.J, log10(C.gps.E));
fprintf('the receivers'' modulus sits at delta-chi2 %.1f on the radar''s combined misfit (%.1f sigma)\n', dJ, sqrt(max(dJ, 0)));

% the receivers' modulus through the radar's estimator
MC = struct('E', [], 'E_line', [], 'p_below', NaN);
if opts.n_mc > 0
  MC.E = nan(opts.n_mc, 1); MC.E_line = nan(opts.n_mc, numel(LN));
  for q = 1:opts.n_mc
    fits = cell(1, numel(LN));
    for i = 1:numel(LN)
      io = LN(i).io; io.strain.x = LN(i).g_gps.x; io.strain.sigma = LN(i).g_gps.sigma;
      io.strain.y = LN(i).g_gps.g + LN(i).g_gps.sigma .* randn(size(LN(i).g_gps.sigma));
      fits{i} = vdef.invertElasticModulus([], [], io); MC.E_line(q, i) = fits{i}.E;
    end
    cq = combine(fits, E_GRID); MC.E(q) = cq.E;
  end
  MC.p_below = mean(MC.E <= C.radar.E);
  pr = @(v) interp1(linspace(0, 1, numel(v)), sort(v), [0.05 0.5 0.95]);
  v = pr(MC.E);
  fprintf(['\nreceivers'' beams through the radar''s estimator, %d draws: combined E* median %.2f GPa, 5-95%% %.2f to %.2f;\n' ...
    '%.0f%% of draws come back at or below the radar''s %.2f GPa\n'], opts.n_mc, v(2)/1e9, v(1)/1e9, v(3)/1e9, 100*MC.p_below, C.radar.E/1e9);
  for i = 1:numel(LN)
    v = pr(MC.E_line(:, i));
    fprintf('  %s alone: median %.2f GPa, 5-95%% %.2f to %.2f (radar %.2f)\n', strrep(LN(i).name, 'EAGER_2022_', ''), ...
      v(2)/1e9, v(1)/1e9, v(3)/1e9, LN(i).fit.E/1e9);
  end
end
OUT = struct('lines', rmfield(LN, 'io'), 'combined', C, 'mc', MC, 'E_grid', E_GRID, 'opts', opts);
fo = fullfile(opts.out_dir, 'elasticity_strain_gradient.mat');
save(fo, 'OUT'); fprintf('saved %s\n', fo);
end

function [g, gs] = strain_gradient(O, z_top, base_gap)
% Per block: curvature in depth of the response over z_top..base - base_gap, and its pass jackknife.
z = O.zsel(:); nb = size(O.a_t, 2); g = nan(nb, 1); gs = nan(nb, 1);
for b = 1:nb
  m = z >= z_top & z <= O.base(b) - base_gap & isfinite(O.a_t(:, b));
  if nnz(m) < 6, continue; end
  zz = z(m) - mean(z(m));
  p = polyfit(zz, O.a_t(m, b), 2); g(b) = 2*p(1);
  jk = [];
  for k = 1:size(O.a_t_jk, 3)
    a = O.a_t_jk(m, b, k);
    if all(isfinite(a)), q = polyfit(zz, a, 2); jk(end+1) = 2*q(1); end %#ok<AGROW>
  end
  n = numel(jk);
  if n > 3, gs(b) = sqrt((n-1)/n * sum((jk - mean(jk)).^2)); end
end
end

function c = combine(fits, E_grid)
% Sum of the lines' profiled misfits, each in units of its own s2; the interval where it rises by one.
J = zeros(size(E_grid)); n = 0;
for i = 1:numel(fits)
  R = fits{i};
  if isempty(R) || ~isfinite(R.s2), continue; end
  J = J + interp1(log10(R.E_grid), (R.J_profile - min(R.J_profile)) / R.s2, log10(E_grid), 'linear', NaN); n = n + 1;
end
[jm, im] = min(J); lE = log10(E_grid); lo = NaN; hi = NaN;
k = find(J(1:im) > jm + 1, 1, 'last');
if ~isempty(k), lo = 10^interp1(J([k k+1]), lE([k k+1]), jm + 1); end
k = im - 1 + find(J(im:end) > jm + 1, 1, 'first');
if ~isempty(k), hi = 10^interp1(J([k-1 k]), lE([k-1 k]), jm + 1); end
c = struct('E', E_grid(im), 'E_lo', lo, 'E_hi', hi, 'J', J - jm, 'n', n);
end
