function export_fine_igrams(opts)
%EXPORT_FINE_IGRAMS Complex block means of every pass pair, fine along track and in depth.
%
%   The input of scripts/diagnostics/site_comparison.py: for each 2022
%   line, every gate-passing pair (the gates of tidal_stack.m) multilooked
%   (vdef.multilook) and averaged with vdef.complexBlocks in blocks of
%   opts.block columns at opts.zsel depths, phase-referenced both near the
%   surface (the chain's default, ~5 m) and at 60 m. The surface-coupled
%   build only: nothing is coaligned.
%
%   opts.along_shift: a struct array with .name and .shift [m], one shift per
%   pass (scripts/diagnostics/site_comparison.py, from along_track_lag.m):
%   where the ice of the main frame has moved to, along the product, at that
%   pass. Each pass is resampled there first (Fourier shift), so pairs compare
%   the same ice instead of the same GPS position. opts.tag names the file.
%
%   Writes <figs>/fine_igrams<tag>.mat with X(line): name, lat, lon, along,
%   z, kz (phase per metre of column change),
%   base (ice base per block), pairs, I5, W5, I60, W60 (depth x block x pair), and per pass:
%   tmid, tide, tide_q, ref_y (block x pass, cross-track position [m]).
%
%   Run on the server:
%     matlab -batch "addpath('<code>/scripts/diagnostics'); export_fine_igrams"
if nargin < 1, opts = struct(); end
here = fileparts(mfilename('fullpath')); root = fileparts(fileparts(here));
addpath(root, here, fullfile(root, 'opr_vvel'));
def = struct('block', 50, 'zsel', 10:5:300, 'along_shift', [], 'tag', '', 'mp_dir', '', 'lines', {{}});
fn = fieldnames(def);
for i = 1:numel(fn), if ~isfield(opts, fn{i}), opts.(fn{i}) = def.(fn{i}); end, end
PD = vdef.productDirs(); if ~isempty(opts.mp_dir), PD.mp_dir = opts.mp_dir; end   % another channel's products
C = vdef.constants(); P = vdef.firnColumn(vdef.defaultParams());
X = struct([]);
lines_ = vdef.surveyLines(); if ~isempty(opts.lines), lines_ = opts.lines; end
for pn_ = lines_
  pn = pn_{1};
  param = vvel_defaults(struct('vvel', struct('pass_name', pn))); o = param.vvel;
  D = load(fullfile(PD.mp_dir, [pn '_multipass03.mat']), 'data', 'pass', 'param_multipass');
  assert(~vdef.zmotionApplied(D.param_multipass), '%s: needs the surface-coupled build', pn);
  pm = D.param_multipass.multipass;
  if isfield(pm, 'pass_en_mask') && ~isempty(pm.pass_en_mask), en = find(pm.pass_en_mask); else, en = 1:numel(D.pass); end
  % windows are set in columns of the standard 2.5 m products: a finer one gets as many more, for the same ice
  fine = max(1, round(2.5/mean(diff(D.pass(pm.baseline_master_idx).along_track(:))))); block = opts.block*fine;
  ml = o.mlook_window; ml(2) = 2*floor(ml(2)*fine/2) + 1; fprintf('%s: %d x the standard along-track sampling, window %d x %d, block %d\n', pn, fine, ml, block);
  mp = D.pass(pm.baseline_master_idx); Time = mp.time(:); Nx = size(D.data, 2);
  if isfield(mp, 'surface') && ~isempty(mp.surface), Surface = mp.surface(:).'; else, Surface = mp.layers(1).twtt_ref(:).'; end
  Surface = Surface(1:Nx);
  if isfield(mp, 'wfs') && isfield(mp.wfs(1), 'fc') && ~isempty(mp.wfs(1).fc), fc = mp.wfs(1).fc; else, fc = 750e6; end
  ts = Time - mean(Surface, 'omitnan');
  [depth, nloc] = vdef.depthFromTwtt(P, ts);
  zi = arrayfun(@(z) find(depth >= z, 1, 'first'), opts.zsel);
  g = isfinite(depth) & ts >= 0; [du, iu] = unique(depth(g)); tg = ts(g);
  off60 = interp1(du, tg(iu), 60);
  rb = @(off) round(interp1(Time, 1:numel(Time), Surface + off, 'linear', NaN));
  r5 = rb(o.ref_twtt_offset); r60 = rb(off60);
  if ~isempty(opts.along_shift)
    sh = opts.along_shift(strcmp({opts.along_shift.name}, pn)); dx = mean(diff(mp.along_track(:)));
    f = ifftshift((0:Nx-1) - floor(Nx/2))/Nx;
    for k = 1:numel(en)
      if sh.shift(en(k)) == 0 || ~isfinite(sh.shift(en(k))), continue; end
      A = D.data(:,:,k); A(~isfinite(A)) = 0;
      D.data(:,:,k) = ifft(fft(A, [], 2).*exp(2i*pi*f*sh.shift(en(k))/dx), [], 2);
    end
  end
  km = find(en == pm.baseline_master_idx, 1); gd = isfinite(depth) & depth >= 0;
  base_col = vdef.trackBase(10*log10(abs(double(D.data(gd, :, km))).^2), depth(gd));
  starts = 1:block:Nx; mb = @(v) arrayfun(@(s) mean(v(s:min(s+block-1, Nx)), 'omitnan'), starts).';
  [tide, ok, ti] = pass_tide(pn, PD.mp_dir); Np = numel(D.pass);
  S = struct('name', pn, 'lat', mb(mp.lat), 'lon', mb(mp.lon), 'along', mb(mp.along_track), ...
    'z', depth(zi).', 'kz', (o.phase_sign*4*pi*fc*nloc(zi)/C.c).', 'base', mb(base_col), 'pairs', [], ...
    'I5', [], 'W5', [], 'I60', [], 'W60', [], 'tmid', nan(1, Np), 'tide', tide, 'tide_q', ti.tide_q, 'ref_y', nan(numel(starts), Np));
  for k = 1:Np
    S.tmid(k) = mean(D.pass(k).gps_time, 'omitnan');
    if ~isempty(D.pass(k).ref_y), v = nan(1, Nx); y = D.pass(k).ref_y(:).'; m = min(Nx, numel(y)); v(1:m) = y(1:m); S.ref_y(:, k) = mb(v); end
  end
  n = 0;
  for i = 1:Np-1
    for j = i+1:Np
      if ~ok(i) || ~ok(j) || ~any(en == i) || ~any(en == j), continue; end
      by = D.pass(j).ref_y(:) - D.pass(i).ref_y(:);
      if max(abs(by(isfinite(by)))) > o.max_baseline, continue; end
      [ig, coh] = vdef.multilook(D.data(:,:,en == i), D.data(:,:,en == j), ml);
      n = n + 1; S.pairs(n, :) = [i j];
      [a, b] = vdef.complexBlocks(ig, coh, r5, starts, block, o.coherence_threshold, zi); S.I5(:,:,n) = single(a); S.W5(:,:,n) = single(b);
      [a, b] = vdef.complexBlocks(ig, coh, r60, starts, block, o.coherence_threshold, zi); S.I60(:,:,n) = single(a); S.W60(:,:,n) = single(b);
    end
  end
  fprintf('%s: %d pairs of %d passes, %d blocks, %d depths\n', pn, n, nnz(ok), numel(starts), numel(zi));
  if isempty(X), X = S; else, X(end+1) = S; end %#ok<AGROW>
  clear D
end
save(vdef.figureDir(['fine_igrams' opts.tag '.mat']), 'X', '-v7');
end
