function OUT = elasticity_map(opts)
%ELASTICITY_MAP E* along the line, where the data can actually resolve it.
%
%   Slides a 1 km patch along each usable line and refits the modulus
%   INSIDE the patch only (vdef.invertElasticModulus E_patch mode), with
%   everything else held at the line's global joint fit: E_ref outside the
%   patch, the clamp fixed at the global x0, both observables in the
%   misfit. The result is a resolution-honest local E*(x): per-patch
%   profile-likelihood intervals, and NaN bounds wherever the data cannot
%   know the answer.
%
%   WHAT "APPROPRIATE" MEANS HERE, made visible rather than argued:
%     - Flexure is NONLOCAL. A patch narrower than the ~1.2 km flexural
%       length reports a smoothed average, so neighbouring patches are
%       correlated and the profile has ~3 independent elements at most.
%     - The constraint DIES SEAWARD. Where the shelf floats flat, bending
%       moment and curvature both vanish and D = M/kappa is 0/0; patches
%       there come back unconstrained (open markers, no whiskers), which
%       is the correct answer and the reason a full-line "map" would
%       overstate what the survey knows.
%     - A PATCH PINNED TO A SEARCH-GRID EDGE is drawn the same way. Its
%       optimum lies outside the space that was searched, so the boundary
%       value it returns is not a measurement; the map reads R.interior
%       and shows it as unresolved rather than as a number.
%     - A CONSTANT-TRUTH CONTROL runs beside the data: synthetic
%       observations from the line's own global fit with the line's own
%       sigmas, through the identical patch pipeline. Structure in the
%       real profile is only worth discussing where it exceeds what the
%       control invents from noise. The control bounds the INVERSION's
%       false structure, not the data's systematics - with chi2_strain
%       above 1 the real scatter is expected to exceed it.
%
%   Fits come from scripts/diagnostics/elastic_modulus.m via opts.fit
%   (pass the saved OUT to skip the refit), same as the other figures.
%
%   opts, all optional:
%     .fit         OUT struct from elastic_modulus. Archived structs from
%                  before OUT.block and OUT.constrained existed are still
%                  redrawable: the block falls back to the 200-sample
%                  default those runs used, and the averaging gate is
%                  applied here instead of read.
%     .out_dir     where the png goes
%     .patch_w     patch width [m] (default 1000)
%     .tag         suffix for the two .png names (default '')
%     .mp_dir, .products, .block   passed through when refitting
%
%   Run on the server:
%     /opt/sw/matlab/2024b/bin/matlab -batch \
%       "addpath('<code>/scripts/figures'); elasticity_map"

if nargin < 1 || isempty(opts), opts = struct(); end
here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
addpath(root);
addpath(fullfile(root,'scripts','diagnostics'));
addpath(here);                          % grl_figure, map helpers

if ~isfield(opts,'out_dir') || isempty(opts.out_dir)
  opts.out_dir = vdef.figureDir();
end
if ~isfield(opts,'patch_w') || isempty(opts.patch_w), opts.patch_w = 1000; end
if ~isfield(opts,'fit'), opts.fit = []; end
if ~isfield(opts,'tag') || isempty(opts.tag), opts.tag = ''; end

if isempty(opts.fit)
  dopts = struct();
  for f = {'mp_dir','products','block'}
    if isfield(opts, f{1}), dopts.(f{1}) = opts.(f{1}); end
  end
  D = elastic_modulus(dopts);
else
  D = opts.fit;
end
L = D.lines; R = D.fits; CASE = 1;
nL = numel(L);
% Block width the fits used. Older saved OUT structs predate this field;
% they were all built at the 200-sample default, so fall back to it rather
% than refusing to redraw an archived run.
if isfield(D,'block') && ~isempty(D.block)
  avg_w = D.block * 2.5;
else
  avg_w = 200 * 2.5;
  fprintf('fit struct predates OUT.block - assuming the 500 m default\n');
end

% The averaging gate the driver computes once for both result figures
% (see OUT.constrained in elastic_modulus). Read, not recomputed, so this
% figure and elasticity_results cannot disagree on it - except for saved
% runs that predate the field, where the original criterion is applied
% here so an archived fit can still be redrawn.
if isfield(D,'constrained') && ~isempty(D.constrained)
  con = D.constrained(CASE,:);
else
  fprintf('fit struct predates OUT.constrained - applying the gate here\n');
  con = false(1,nL);
  for i = 1:nL
    Ri = R{CASE,i};
    if isempty(Ri), continue; end
    x2a = Ri.chi2red;
    if Ri.has_strain && isfinite(Ri.chi2_shape), x2a = Ri.chi2_shape; end
    con(i) = isfinite(Ri.E_hi) && isfinite(x2a) && x2a < 3;
  end
end

rand('seed', 7); randn('seed', 7);   %#ok<RAND> % control is reproducible

P = struct('name',{},'xc',{},'E',{},'lo',{},'hi',{},'Ec',{},'glob',{}, ...
           'lat',{},'lon',{},'x0',{});
for i = 1:nL
  if ~con(i), continue; end
  Rg = R{CASE,i};
  ok = isfinite(L(i).a) & isfinite(L(i).a_std) & L(i).a_std > 0;
  xa = L(i).x_sea(ok); ya = L(i).a(ok); sa = L(i).a_std(ok);

  % The patches inherit the GLOBAL fit's dataset weights: the joint fit
  % re-scales each dataset's sigmas from its own residuals (opts.rescale
  % in vdef.invertElasticModulus), and re-deriving that per patch would
  % let each patch choose its own balance between the two observables.
  % Saved fits from before the field carry unit scales.
  ka = 1; ks = 1;
  if isfield(Rg,'sigma_scale_shape'),  ka = Rg.sigma_scale_shape;  end
  if isfield(Rg,'sigma_scale_strain'), ks = Rg.sigma_scale_strain; end
  base = struct('h', Rg.h_spec, 'sigma', sa*ka, 'avg_width', avg_w, ...
    'E_grid', logspace(log10(Rg.E/12), log10(Rg.E*12), 31), ...
    'x0_grid', Rg.x0);
  hasS = Rg.has_strain;
  if hasS
    base.strain = struct('x', L(i).s_x, 'y', L(i).s_y, ...
      'sigma', L(i).s_sig*ks, 'ref_depth', Rg.strain_spec.ref_depth, ...
      'avg_width', avg_w);
    % the observable's interval, nuisance term and block, for fits that echo them
    for fld = {'top_depth', 'fit_offset', 'avg_width'}
      if isfield(Rg.strain_spec, fld{1}), base.strain.(fld{1}) = Rg.strain_spec.(fld{1}); end
    end
  end

  % Control observations: the global fit's own predictions plus the
  % line's own noise, so control and data differ ONLY in whether the ice
  % put structure there.
  yc = Rg.w_model + sa.*randn(size(sa));
  if hasS
    sc = Rg.strain_model + L(i).s_sig.*randn(size(L(i).s_sig));
  end

  xc = xa(:).';
  Ei = nan(size(xc)); loi = Ei; hii = Ei; Eci = Ei;
  for p = 1:numel(xc)
    po = base;
    po.E_patch = struct('lo', xc(p)-opts.patch_w/2, ...
                        'hi', xc(p)+opts.patch_w/2, 'E_ref', Rg.E);
    Rp = vdef.invertElasticModulus(xa, ya, po);
    % A patch whose optimum sits on a search-grid edge has no support:
    % report it as unresolved (the map's open-marker state) rather than
    % as the boundary value, which reads as a measurement.
    Ei(p) = Rp.E;
    if Rp.interior, loi(p) = Rp.E_lo; hii(p) = Rp.E_hi; end
    pc = po; pc.sigma = sa*ka;
    if hasS, pc.strain.y = sc; end
    Rc = vdef.invertElasticModulus(xa, yc, pc);
    Eci(p) = Rc.E;
  end
  P(end+1) = struct('name', L(i).name, 'xc', xc, 'E', Ei, ...
    'lo', loi, 'hi', hii, 'Ec', Eci, 'glob', Rg.E, ...
    'lat', L(i).lat(ok), 'lon', L(i).lon(ok), 'x0', Rg.x0); %#ok<AGROW>

  fprintf('\n=== %s: local E* (patch %.0f m, clamp fixed %.2f km, E_ref %.2f GPa) ===\n', ...
    strrep(L(i).name,'EAGER_2022_',''), opts.patch_w, Rg.x0/1e3, Rg.E/1e9);
  fprintf('%9s %8s %8s %8s %10s\n','x_sea km','E GPa','lo','hi','control');
  for p = 1:numel(xc)
    fprintf('%9.2f %8.2f %8.2f %8.2f %10.2f\n', xc(p)/1e3, ...
      Ei(p)/1e9, loi(p)/1e9, hii(p)/1e9, Eci(p)/1e9);
  end
end
assert(~isempty(P), 'no line passed the constraint gate');
OUT = P;
% the patch results, so the map view can be redrawn without the scan
save(fullfile(opts.out_dir, sprintf('elasticity_patches%s.mat', opts.tag)), 'P');

%% Draw
cols = [0.11 0.42 0.69; 0.89 0.47 0.10; 0.20 0.60 0.25; 0.75 0.20 0.30];
linecol = @(nm) cols(mod(find(strcmp({'EAGER_2022_GL1','EAGER_2022_GL2', ...
  'EAGER_2022_GL3','EAGER_2022_GL4'}, nm), 1)-1, size(cols,1))+1, :);
grey = [0.62 0.62 0.62];

[hf, GRL] = grl_figure(170, 120.9);
set(0,'CurrentFigure',hf);

% (a) the local modulus, with unresolved patches shown as exactly that
ax1 = axes('parent',hf,'Position',[0.09 0.42 0.87 0.52]);
hold(ax1,'on'); hleg = []; lleg = {};
YL = [0.2 60];
for k = 1:numel(P)
  cc = linecol(P(k).name);
  for p = 1:numel(P(k).xc)
    xk = P(k).xc(p)/1e3;
    if isfinite(P(k).lo(p)) && isfinite(P(k).hi(p))
      plot(ax1, [xk xk], [P(k).lo(p) P(k).hi(p)]/1e9, '-', ...
        'Color', cc, 'LineWidth', 1.5);
      plot(ax1, xk, P(k).E(p)/1e9, 'o', 'Color', cc, ...
        'MarkerSize', 5, 'MarkerFaceColor', cc);
    else
      % Unconstrained: the honest rendering is an open marker with no
      % whisker, not a bar to the axis that reads as an interval.
      plot(ax1, xk, P(k).E(p)/1e9, 'o', 'Color', grey, 'MarkerSize', 5);
    end
  end
  hleg(end+1) = plot(ax1, P(k).xc/1e3, P(k).Ec/1e9, ':', ...
    'Color', cc, 'LineWidth', 1.1); %#ok<AGROW>
  lleg{end+1} = sprintf('%s control', strrep(P(k).name,'EAGER_2022_','')); %#ok<AGROW>
  plot(ax1, [min(P(k).xc) max(P(k).xc)]/1e3, [1 1]*P(k).glob/1e9, '-', ...
    'Color', [cc 0.35], 'LineWidth', 0.9);
end
set(ax1,'YScale','log'); ylim(ax1, YL); grid(ax1,'on'); box(ax1,'on');
ylabel(ax1,'Local E* (GPa)');
set(ax1,'XTickLabel',[]);
title(ax1,'(a)');
legend(ax1, hleg, lleg, 'Location','NorthEast');
% Excluded lines carry no patch values to draw, but absence without trace
% is the reading the map view's grey convention exists to prevent - so the
% profile panel says so in words instead of fabricating markers.
excl = {};
for i = 1:nL
  if ~con(i) && ~isempty(R{CASE,i})
    excl{end+1} = strrep(L(i).name,'EAGER_2022_',''); %#ok<AGROW>
  end
end
if ~isempty(excl)
  text(ax1, 0.02, 0.06, sprintf('%s gated out - no patch values fitted', ...
    strjoin(excl, ', ')), 'Units','normalized', 'FontSize', 8, ...
    'Color', grey);
  fprintf('profile panels: %s gated out - annotated, no patch values\n', ...
    strjoin(excl, ', '));
end

% (b) the resolution profile: how much the data say, patch by patch
ax2 = axes('parent',hf,'Position',[0.09 0.09 0.87 0.27]);
hold(ax2,'on');
for k = 1:numel(P)
  cc = linecol(P(k).name);
  spand = log10(P(k).hi ./ P(k).lo);
  fin = isfinite(spand);
  plot(ax2, P(k).xc(fin)/1e3, spand(fin), 'o-', 'Color', cc, ...
    'MarkerSize', 4, 'MarkerFaceColor', cc, 'LineWidth', 1.1);
end
grid(ax2,'on'); box(ax2,'on');
xlabel(ax2,'Seaward distance (km)');
ylabel(ax2,'Interval width (decades)');
title(ax2,'(b)');
xl = get(ax1,'XLim'); set(ax2,'XLim', xl);

if ~exist(opts.out_dir,'dir'), mkdir(opts.out_dir); end
out_fn = fullfile(opts.out_dir, sprintf('EAGER_2022_elasticity_map%s.png', opts.tag));
print(hf, out_fn, '-dpng', sprintf('-r%d', GRL.dpi));
fprintf('\nWrote %s\n', out_fn);

%% Map view: local E* beside the tidal response of the column (scripts/figures/elasticity_map_view.m)
elasticity_map_view(struct('out_dir', opts.out_dir, 'patches', sprintf('elasticity_patches%s.mat', opts.tag), 'tag', opts.tag));

end
