function OUT = tidal_envelope_check(opts)
%TIDAL_ENVELOPE_CHECK Is the tidal column response real? Two tests the phase stack cannot make of itself.
%
%   The tidal (elastic) response of the 2022 Windless Bight lines comes
%   from the interferometric phase (scripts/diagnostics/tidal_stack.m):
%   layers move relative to a near-surface reference by a few millimetres
%   per metre of tide. Everything that has tested it so far used the same
%   phase. This driver asks two questions of the same passes with the
%   machinery built for the interannual pairs.
%
%   TEST 1, PHASE-BLIND. The range-bin offset of the layer envelopes
%   (vdef.trackRangeOffset) of every pass against the main pass, in depth
%   windows and along-track blocks, regressed across the passes on the
%   tide difference and the time difference:
%       offset_k(z, x) = c + a_env(z, x) * (tide_k - tide_main) + v * (t_k - t_main)
%   The envelope does not know the carrier exists. If the layers really
%   move by a(z) per metre of tide it must show the same a(z), to within
%   its (much larger) noise; a phase effect that is not a range change -
%   the reference bin's phase, a scattering-phase change with snow
%   conditions - leaves the envelope flat. Like the stack, the result is
%   referenced: here to the shallowest tracked window of each block.
%   The standard error is the delete-one-pass jackknife.
%
%   TEST 2, TRACK SEPARATION. On the 2024 same-season pairs the phase
%   differences between columns changed with depth where the two tracks
%   were metres apart (vdef.fineOffset, COLUMN REFERENCING) - a phase that
%   depends on depth and on the cross-track separation of the passes, and
%   is not deformation. If the separations of the 2022 pairs happen to
%   correlate with their tide differences, that phase lands in the tidal
%   response. So the stack is rerun with each pair's cross-track
%   separation per block as a second regressor,
%       Phi = kz * (a * dtide + g * dB),
%   (vdef.tidalStack opts.dres, which is generic in what the regressor
%   is): a_B is the separation-controlled response, r_B = corr(dB, dtide)
%   says whether the two could be confused at all.
%
%   opts, all optional:
%     .products   default vdef.surveyLines()
%     .mp_dir     default vdef.productDirs().mp_dir
%     .block      along-track block [columns], default 200 (the stack's)
%     .win, .step envelope window and step [bins], default 100, 50
%     .max_depth  deepest window centre [m], default 260
%     .zsel       depths of the separation-controlled stack [m], default 40:20:240
%     .out_dir    default vdef.figureDir()
%
%   Writes <figs>/tidal_envelope_check.mat. Draw it with
%   scripts/figures/tidal_reality_check.py.
%
%   See also tidal_stack, vdef.trackRangeOffset, vdef.tidalStack.

if nargin < 1 || isempty(opts), opts = struct(); end
here = fileparts(mfilename('fullpath')); root = fileparts(fileparts(here));
addpath(root); addpath(here); addpath(fullfile(root, 'opr_vvel'));
PD = vdef.productDirs();
def = struct('products', {vdef.surveyLines()}, 'mp_dir', PD.mp_dir, 'block', 200, 'win', 100, 'step', 50, ...
  'max_depth', 260, 'zsel', 40:20:240, 'out_dir', vdef.figureDir());
fn = fieldnames(def);
for i = 1:numel(fn), if ~isfield(opts, fn{i}) || isempty(opts.(fn{i})), opts.(fn{i}) = def.(fn{i}); end, end
C = vdef.constants(); Pf = vdef.firnColumn(vdef.defaultParams());

OUT = struct('name', {}, 'along', {}, 'lat', {}, 'lon', {}, 'z_env', {}, 'a_env', {}, 'a_env_sd', {}, 'v_env', {}, ...
  'off', {}, 'r_env', {}, 'tide', {}, 'tday', {}, 'passes', {}, 'main_idx', {}, ...
  'zsel', {}, 'a_stack', {}, 'a_t', {}, 'a_B', {}, 'g_B', {}, 'r_B', {}, 'B_rms', {}, 'npair', {}, 'a_inj', {});
for n = 1:numel(opts.products)
  pn = opts.products{n};
  f = fullfile(opts.mp_dir, sprintf('%s_multipass03.mat', pn));
  if ~exist(f, 'file'), fprintf('%s: missing %s\n', pn, f); continue; end
  param = vvel_defaults(struct('vvel', struct('pass_name', pn))); o = param.vvel;
  fprintf('\n===== %s =====\n', pn);
  D = load(f, 'data', 'pass', 'param_multipass');
  pm = D.param_multipass.multipass;
  if isfield(pm, 'pass_en_mask') && ~isempty(pm.pass_en_mask), en = find(pm.pass_en_mask); else, en = 1:numel(D.pass); end
  main_idx = pm.baseline_master_idx; mp_ = D.pass(main_idx);
  Time = mp_.time(:); dtb = Time(2) - Time(1); Nx = size(D.data, 2); Nt = numel(Time);
  Surface = mp_.surface(:).'; Surface = Surface(1:Nx);
  if isfield(mp_, 'wfs') && isfield(mp_.wfs(1), 'fc') && ~isempty(mp_.wfs(1).fc), fc = mp_.wfs(1).fc; else, fc = 750e6; end
  [tide, pass_ok] = pass_tide(pn, opts.mp_dir);
  Np = numel(D.pass); tmid = nan(1, Np);
  for k = 1:Np, tmid(k) = mean(D.pass(k).gps_time, 'omitnan'); end
  starts = 1:opts.block:Nx; nb = numel(starts);
  along = mp_.along_track(:);
  blk = @(v) arrayfun(@(s) mean(v(s:min(s+opts.block-1, Nx)), 'omitnan'), starts).';
  xb = blk(along); latb = blk(mp_.lat(:)); lonb = blk(mp_.lon(:));

  %% TEST 1: envelope offsets of every pass against the main pass
  F = vdef.flattenAtSurface(D.data, Time, Surface, round(3.4e-6/dtb));
  Nz = size(F, 1);
  w0 = 15:opts.step:(Nz - opts.win);
  rowc = w0(:) + (opts.win-1)/2 + 1;
  [~, zc] = vdef.offsetDisplacement(zeros(numel(w0), 1), rowc, dtb, Pf);
  keepw = zc <= opts.max_depth; w0 = w0(keepw); rowc = rowc(keepw); zc = zc(keepw); nw = numel(w0);
  use = find(pass_ok(:).' & ismember(1:Np, en) & (1:Np) ~= main_idx);
  km = find(en == main_idx, 1);
  % the offsets are a fraction of a bin: a narrow search, anchored anywhere
  topt = struct('win', opts.win, 'w0', w0, 'min_r', 0.5, 'anchor_lag', 1.5, 'step_lag', 1);
  off = nan(nw, nb, numel(use)); rr = nan(nw, nb, numel(use));
  t1 = tic;
  for q = 1:numel(use)
    kq = find(en == use(q), 1);
    for b = 1:nb
      cols = starts(b):min(starts(b)+opts.block-1, Nx);
      T = vdef.trackRangeOffset(F(:,:,kq), F(:,:,km), cols, topt);
      off(:, b, q) = T.d; rr(:, b, q) = T.r;
    end
  end
  fprintf('  envelope offsets: %d passes x %d blocks x %d windows in %.0f s; %.0f%% tracked, median r %.2f\n', ...
    numel(use), nb, nw, toc(t1), 100*mean(isfinite(off(:))), median(rr(:), 'omitnan'));
  % metres relative to the surface, then relative to the shallowest window
  H = nan(size(off));
  for q = 1:numel(use), H(:,:,q) = vdef.offsetDisplacement(off(:,:,q), rowc, dtb, Pf); end
  Hr = bsxfun(@minus, H, H(1,:,:));
  dT = tide(use) - tide(main_idx); dD = (tmid(use) - tmid(main_idx))/86400;
  [a_env, v_env] = regress_tide(Hr, dT, dD);
  ajk = nan(nw, nb, numel(use));
  for q = 1:numel(use)
    kk = setdiff(1:numel(use), q);
    ajk(:,:,q) = regress_tide(Hr(:,:,kk), dT(kk), dD(kk));
  end
  nq = sum(isfinite(ajk), 3);
  a_env_sd = sqrt((nq-1)./nq .* sum((ajk - mean(ajk, 3, 'omitnan')).^2, 3, 'omitnan'));
  a_env_sd(nq < 5) = NaN;
  % sensitivity: the same regression on offsets with a KNOWN response added,
  % -3 mm/m below 60 m (the size the phase claims), must return it
  inj = -3e-3 * (zc > 60);
  Hi = Hr + bsxfun(@times, inj, reshape(dT, 1, 1, []));
  a_inj = regress_tide(Hi, dT, dD) - a_env;
  fprintf('  injected -3.00 mm/m below 60 m: recovered %.2f mm/m (must be exact - the regression is linear)\n', 1e3*median(a_inj(zc > 60, :), 'all', 'omitnan'));
  clear F

  %% TEST 2: the stack with the cross-track separation as a second regressor
  [depth, nloc] = vdef.depthFromTwtt(Pf, Time - mean(Surface, 'omitnan'));
  zi = arrayfun(@(z) find(depth >= z, 1, 'first'), opts.zsel); zsel = depth(zi).';
  kz = o.phase_sign * (4*pi*fc*nloc(zi)/C.c);
  ref_bin = round(interp1(Time, 1:Nt, Surface + o.ref_twtt_offset, 'linear', NaN));
  I = []; W = []; DT = []; DTD = []; DB = []; pairs = [];
  for i = 1:Np-1
    for j = i+1:Np
      if ~pass_ok(i) || ~pass_ok(j), continue; end
      ki = find(en == i, 1); kj = find(en == j, 1);
      if isempty(ki) || isempty(kj), continue; end
      by = D.pass(j).ref_y(:) - D.pass(i).ref_y(:); by = by(1:Nx);
      if max(abs(by(isfinite(by)))) > o.max_baseline, continue; end
      [ig, coh] = vdef.multilook(D.data(:,:,ki), D.data(:,:,kj), o.mlook_window);
      [Ipb, Wpb] = vdef.complexBlocks(ig, coh, ref_bin, starts, opts.block, o.coherence_threshold, zi);
      pairs(end+1,:) = [i j]; I(:,:,end+1) = Ipb; W(:,:,end+1) = Wpb; %#ok<AGROW>
      DT(end+1) = tide(j) - tide(i); DTD(end+1) = (tmid(j) - tmid(i))/86400; %#ok<AGROW>
      DB(:,end+1) = blk(by); %#ok<AGROW>
    end
  end
  I = I(:,:,2:end); W = W(:,:,2:end);
  % gain grid in m of apparent displacement per m of separation
  R = vdef.tidalStack(I, W, DT, kz, struct('dres', DB, 'pairs', pairs, 'dt', DTD, 'ggrid', (-10:0.1:10)*1e-3));
  fprintf('  separation-controlled stack: %d pairs; separation rms %.2f m; corr(dB, dtide) per block %+.2f..%+.2f\n', ...
    size(pairs, 1), sqrt(mean(DB(:).^2, 'omitnan')), min(R.rcol), max(R.rcol));
  fprintf('  %6s | %-27s | %s\n', 'z [m]', 'phase: a_stack  a_B   gain', 'envelope a_env +/- sd (median over blocks, mm/m)');
  for z = 1:numel(zsel)
    [~, iw] = min(abs(zc - zsel(z)));
    fprintf('  %6.0f | %+7.2f %+7.2f %+7.2f      | %+7.2f +/- %.2f\n', zsel(z), 1e3*median(R.a(z,:), 'omitnan'), ...
      1e3*median(R.a2(z,:), 'omitnan'), 1e3*median(R.g2(z,:), 'omitnan'), 1e3*median(a_env(iw,:), 'omitnan'), ...
      1e3*median(a_env_sd(iw,:), 'omitnan')/sqrt(nb));
  end
  OUT(end+1) = struct('name', pn, 'along', xb, 'lat', latb, 'lon', lonb, 'z_env', zc, 'a_env', a_env, ...
    'a_env_sd', a_env_sd, 'v_env', v_env, 'off', off, 'r_env', rr, 'tide', tide(use), 'tday', tmid(use)/86400, ...
    'passes', use, 'main_idx', main_idx, 'zsel', zsel, 'a_stack', R.a, 'a_t', R.a_t, 'a_B', R.a2, 'g_B', R.g2, 'r_B', R.rcol, ...
    'B_rms', sqrt(mean(DB.^2, 2, 'omitnan')), 'npair', size(pairs, 1), 'a_inj', a_inj); %#ok<AGROW>
  clear D I W
end
if ~exist(opts.out_dir, 'dir'), mkdir(opts.out_dir); end
fn_out = fullfile(opts.out_dir, 'tidal_envelope_check.mat');
save(fn_out, 'OUT', 'opts');
fprintf('saved %s\n', fn_out);
end

function [a, v] = regress_tide(H, dT, dD)
% per (window, block): H = c + a*dT + v*dD over the passes with a measurement
[nw, nb, ~] = size(H); a = nan(nw, nb); v = nan(nw, nb);
dT = dT(:); dD = dD(:);
for w = 1:nw
  for b = 1:nb
    y = squeeze(H(w, b, :)); k = isfinite(y) & isfinite(dT) & isfinite(dD);
    if nnz(k) < 6, continue; end
    X = [ones(nnz(k), 1), dT(k), dD(k)];
    if rcond(X.'*X) < 1e-10, continue; end
    p = X \ y(k); a(w, b) = p(2); v(w, b) = p(3);
  end
end
end
