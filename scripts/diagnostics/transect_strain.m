function OUT = transect_strain(opts)
%TRANSECT_STRAIN Viscous strain rate and firn compaction along the camp-to-McMurdo transect.
%
%   WHAT THIS DOES. For each 200 m block of each transect section
%   (opr_vvel/server/transect_lines.m) and each of the four Feb 2024 x Dec
%   2024 pairs (~320 days), the displacement of every internal layer
%   relative to the surface is measured in two stages:
%     COARSE  the range-bin offset of the layering, tracked down the column
%             from the layer envelopes (vdef.trackRangeOffset) - phase-blind,
%             good to a few hundredths of a bin, and the only stage that
%             can follow an offset of several bins;
%     FINE    the interferometric phase of the pair AFTER that offset has
%             been removed row by row (vdef.fineOffset), which measures the
%             residual the envelope cannot see, modulo one carrier cycle
%             that the coarse offset fixes.
%   Both are converted to metres of displacement (vdef.offsetDisplacement:
%   dh = offset * dt * c / (2 n)), averaged over the pairs, and turned into
%     eps_v  the vertical strain rate below the firn  [1/yr] (negative =
%            vertical compression: on a floating shelf, horizontal
%            divergence of the opposite sign - the viscous spreading)
%     C      the compaction rate of the firn between the shallowest tracked
%            window and opts.z_firn [m/yr] (positive = shortening)
%     eps_d  the densification-rate profile in the firn [1/yr]
%   by vdef.interannualStrain, which documents the physics. Every quantity
%   is reported TWICE, OUT.coarse and OUT.fine, so that what the phase
%   adds (or fails to add, where the pair is incoherent) can be read off.
%
%   CHANGE DETECTION. OUT.r is the peak correlation of the layer envelopes
%   of each interannual pair per window and block, OUT.null_r the same for
%   the same-season pairs. Where the scattering structure itself changed
%   between the seasons (a crevasse opening or deepening, brine, melt) r
%   falls while the nulls stay high; OUT.coh / OUT.null_coh say the same
%   of the phase. OUT.B / OUT.null_B are the cross-track separations of the
%   two tracks per block [m]: the phase of a pair survives only where the
%   tracks lie within a few metres of each other, so read coh against B
%   before reading it as change.
%
%   UNCERTAINTY, TWO WAYS, BOTH REPORTED. (1) Jackknife over TRIPS: the
%   four pairs are two Feb trips x two Dec trips, so dropping one trip at a
%   time leaves four replicates of two pairs each; the jackknife sigma
%   carries the speckle and geometry of each trip. (2) NULL PAIRS through
%   the identical chain: Feb out x back (a day) and Dec out x back (~2 h)
%   are tracked and converted with the SAME dt, so their eps_v and C are
%   the apparent strain the method makes from nothing - any systematic
%   (time-scale mismatch between segments, baseline geometry) shows up
%   there. A result is only worth quoting where it clears both.
%
%   NOT REMOVED: tidal flexure. Near the camp end (S1) the shelf crosses
%   the Windless Bight grounding zone, where the 2022 stack measured
%   tidal column strain of order mm/m per m of tide; a tide difference
%   between the Feb and Dec trips enters eps_v there as a snapshot of
%   flexure. Far from the hinge it is negligible.
%
%   opts, all optional:
%     .sections   default all of transect_lines()
%     .mp_dir     default the scratch 2023_Antarctica_Ground nozc tree
%     .block_cols along-track block [columns], default 200 (200 m on the
%                 transect's 1 m columns)
%     .win, .step coarse window length and step [bins], default 100, 25
%     .fine_win   phase window length [bins], default 50; centred on the
%                 coarse windows, so both stages share one depth grid
%     .min_coh    coherence a phase window needs, default 0.3 (see
%                 vdef.fineOffset before lowering it)
%     .top_bin    first window starts this many bins below the surface,
%                 default 15 (~50 ns, below the surface return)
%     .max_twtt   deepest time below the surface tracked, default 3.8 us
%                 (the shelf near the camp is ~300 m, ~3.3 us)
%     .base_db    contrast an ice-base pick needs over the 0.1-0.2 us
%                 below it, default 6 dB; blocks without one get no
%                 viscous fit
%     .z_firn     top of the viscous fit [m], default 65
%     .min_r      coarse tracker quality gate, default 0.3
%     .fc         centre frequency [Hz], default from the main pass's wfs
%     .save       write <figs>/transect_strain.mat, default true
%
%   Run on mem1:
%     matlab -batch "addpath('<code>/scripts/diagnostics'); transect_strain"
%
%   See also vdef.trackRangeOffset, vdef.fineOffset, vdef.offsetDisplacement,
%   vdef.interannualStrain, transect_pair_quality.

here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
addpath(root); addpath(here); addpath(fullfile(root, 'opr_vvel', 'server'));

if nargin < 1, opts = struct(); end
d = struct('sections', {{}}, 'mp_dir', ...
  '/kucresis/scratch/hoffmana_sta/vvel/2023_Antarctica_Ground/CSARP_multipass_nozc', ...
  'block_cols', 200, 'win', 100, 'step', 25, 'top_bin', 15, 'max_twtt', 3.8e-6, ...
  'z_firn', 65, 'min_r', 0.3, 'base_db', 6, 'fine_win', 50, 'min_coh', 0.3, 'fc', [], 'save', true);
fn = fieldnames(d);
for k = 1:numel(fn), if ~isfield(opts, fn{k}), opts.(fn{k}) = d.(fn{k}); end, end
TLall = transect_lines();
if isempty(opts.sections), opts.sections = {TLall.name}; end

OUT = struct('section', {}, 'x_km', {}, 'lat', {}, 'lon', {}, 'z', {}, 'n', {}, ...
  'coarse', {}, 'fine', {}, 'coh', {}, 'coh0', {}, 'null_coh', {}, 'r', {}, 'null_r', {}, 'cycles', {}, 'B', {}, 'null_B', {}, ...
  'null_names', {}, 'dt_yr', {}, 'pairs', {}, 'z_base', {}, 'fc', {}, 'dt_bin', {});
Pf = vdef.firnColumn(vdef.defaultParams());
x0 = 0;                                          % km from the camp at this section's start
for s = 1:numel(TLall)
  TL = TLall(s);
  f = fullfile(opts.mp_dir, [TL.name '_multipass03.mat']);
  if ~ismember(TL.name, opts.sections) || ~exist(f, 'file')
    if ~exist(f, 'file'), fprintf('[%s] no product - skipped (later x_km offsets assume it)\n', TL.name); end
    x0 = x0 + section_len_km(TL);
    continue;
  end
  fprintf('[%s] loading %s\n', TL.name, f);
  M = load(f, 'data', 'pass', 'param_multipass');
  mpm = M.param_multipass.multipass;
  en = find(mpm.pass_en_mask); main = mpm.baseline_master_idx;
  time = M.pass(main).time(:); dtb = time(2) - time(1);
  Nx = size(M.data, 2);
  srf = M.pass(main).surface(:).';
  if numel(srf) ~= Nx, srf = median(srf, 'omitnan'); end
  F = vdef.flattenAtSurface(M.data, time, srf, round(opts.max_twtt/dtb));
  Nz = size(F, 1);

  % Along-transect distance from the camp, per column
  at = M.pass(main).along_track(:).';
  lat = M.pass(main).lat(:).'; lon = M.pass(main).lon(:).';
  [~, c0] = min(hypot(lat - TL.start.lat, (lon - TL.start.lon)*cosd(TL.start.lat)));
  xcol = x0 + abs(at - at(c0)) / 1e3;
  len_km = (max(at) - min(at)) / 1e3;

  % Trips -> output passes, and the pairs
  feb = find(strncmp(TL.trip(en), '2024-02', 7));
  dec = find(strncmp(TL.trip(en), '2024-12', 7));
  gp = @(q) M.pass(en(q)).gps_time;
  pairs = zeros(0, 2);                           % [feb dec], indices into F's 3rd dim
  for i = feb, for j = dec, pairs(end+1, :) = [i j]; end, end %#ok<AGROW>
  dt_yr = mean(arrayfun(@(k) median(gp(pairs(k,2))) - median(gp(pairs(k,1))), 1:size(pairs,1))) / 86400 / 365.25;
  nulls = {feb, dec}; null_names = {'Feb out x back', 'Dec out x back'};

  if ~isempty(opts.fc), fc = opts.fc; else, fc = pass_fc(M.pass(main)); end
  w0 = opts.top_bin:opts.step:(Nz - opts.win);
  rowc = w0(:) + (opts.win-1)/2 + 1;               % window centre rows (row 1 = surface)
  topt = struct('win', opts.win, 'w0', w0, 'min_r', opts.min_r);
  % phase windows centred on the coarse ones
  fopt = struct('win', opts.fine_win, 'w0', w0 + round((opts.win - opts.fine_win)/2), 'min_coh', opts.min_coh);
  [~, zc, nc] = vdef.offsetDisplacement(zeros(numel(w0), 1), rowc, dtb, Pf);
  nb = max(1, floor(Nx / opts.block_cols));
  edges = round(linspace(0, Nx, nb + 1));
  nw = numel(w0); np = size(pairs, 1);

  stage = @() struct('dh', nan(nw, nb), 'dh_pairs', nan(nw, np, nb), ...
    'eps_v', nan(1, nb), 'eps_v_sd', nan(1, nb), 'C', nan(1, nb), 'C_sd', nan(1, nb), ...
    'eps_d', nan(nw, nb), 'z_top', nan(1, nb), 'null_eps_v', nan(2, nb), ...
    'null_C', nan(2, nb), 'null_dh', nan(nw, 2, nb));
  R = struct('x_km', nan(1, nb), 'lat', nan(1, nb), 'lon', nan(1, nb), 'z_base', nan(1, nb), ...
    'coarse', stage(), 'fine', stage(), 'coh', nan(nw, np, nb), 'coh0', nan(nw, np, nb), ...
    'null_coh', nan(nw, 2, nb), 'r', nan(nw, np, nb), 'null_r', nan(nw, 2, nb), 'cycles', nan(np, nb), ...
    'B', nan(np, nb), 'null_B', nan(2, nb));
  main_out = find(en == main);

  % ICE BASE per block, from the main pass's block-mean power, TRACKED
  % from block to block (vdef.trackBase) rather than picked independently:
  % an independent "brightest deep return" pick took an internal reflector
  % at ~1 us near the camp, where the base (280-300 m, ~3.3 us) is the
  % deepest return in the record, and wandered where there is no base. A
  % base without contrast (less than opts.base_db above the 0.1-0.2 us
  % below it) is NaN, and so is that block's viscous fit: near McMurdo the
  % brine-soaked shelf is radar-opaque and there is nothing to bound the
  % column by. The viscous fit stops 0.1 us above the base - below it is
  % seawater, and what the tracker follows there (sub-shelf returns,
  % multiples) is not the ice column.
  zz = (0:Nz-1).' * dtb;
  PW = nan(Nz, nb);
  for k = 1:nb
    PW(:, k) = movmean(10*log10(mean(abs(double(F(:, edges(k)+1:edges(k+1), main_out))).^2, 2, 'omitnan')), 9);
  end
  [~, kb] = max(max(PW(zz >= 0.4e-6, :), [], 1));
  bt = vdef.trackBase(PW, zz*1e6, struct('window', [0.4 zz(end)*1e6 - 0.25], 'step', 0.15, ...
    'zmin', 0.4, 'smooth', 3, 'start', kb)) * 1e-6;
  for k = 1:nb
    ib = round(bt(k)/dtb) + 1;
    below = ib + (round(0.1e-6/dtb):round(0.2e-6/dtb));
    if ~(ib < 1 || max(below) > Nz || PW(ib, k) - median(PW(below, k)) < opts.base_db)
      R.z_base(k) = vdef.depthFromTwtt(Pf, bt(k));
    end
  end
  trips = unique(pairs(:));
  for k = 1:nb
    cols = edges(k)+1:edges(k+1);
    R.x_km(k) = mean(xcol(cols)); R.lat(k) = mean(lat(cols)); R.lon(k) = mean(lon(cols));
    Dc = nan(nw, np); Df = nan(nw, np);
    for p = 1:np
      a = F(:,:,pairs(p,2)); b = F(:,:,pairs(p,1));
      T = vdef.trackRangeOffset(a, b, cols, topt);
      Fo = vdef.fineOffset(a, b, cols, T, fc, dtb, fopt);
      % both stages on the phase windows, at rows of the EARLIER pass
      R.B(p, k) = block_baseline(M.pass, en, pairs(p, :), cols);
      Dc(:, p) = Fo.coarse; Df(:, p) = Fo.d; R.r(:, p, k) = T.r;
      R.coh(:, p, k) = Fo.coh; R.coh0(:, p, k) = Fo.coh0; R.cycles(p, k) = Fo.cycles;
    end
    % the viscous fit stops 10 m above the base
    sopt = struct('z_firn', opts.z_firn, 'z_max', R.z_base(k) - 10, 'P', Pf);
    D = {Dc, Df}; nm = {'coarse', 'fine'};
    for q = 1:2
      H = vdef.offsetDisplacement(D{q}, rowc, dtb, Pf);      % metres, per pair
      % mean over pairs (>= 2 measured), and leave-one-trip-out replicates
      Hm = mean_min(H, 2);
      Hjk = nan(nw, numel(trips));
      for t = 1:numel(trips)
        keep = ~any(pairs == trips(t), 2);
        Hjk(:, t) = mean_min(H(:, keep), 1);
      end
      S = vdef.interannualStrain(zc, [Hm Hjk], dt_yr, sopt);
      R.(nm{q}).dh_pairs(:, :, k) = H; R.(nm{q}).dh(:, k) = Hm;
      R.(nm{q}).eps_v(k) = S.eps_v(1); R.(nm{q}).C(k) = S.C(1);
      R.(nm{q}).eps_d(:, k) = S.eps_d(:, 1); R.(nm{q}).z_top(k) = S.z_top(1);
      R.(nm{q}).eps_v_sd(k) = jk_sd(S.eps_v(2:end)); R.(nm{q}).C_sd(k) = jk_sd(S.C(2:end));
    end
    % the null pairs, through the identical chain and the same dt
    for u = 1:2
      a = F(:,:,nulls{u}(2)); b = F(:,:,nulls{u}(1));
      T = vdef.trackRangeOffset(a, b, cols, topt);
      Fo = vdef.fineOffset(a, b, cols, T, fc, dtb, fopt);
      R.null_B(u, k) = block_baseline(M.pass, en, nulls{u}([1 2]), cols);
      R.null_coh(:, u, k) = Fo.coh; R.null_r(:, u, k) = T.r;
      D = {Fo.coarse, Fo.d};
      for q = 1:2
        H = vdef.offsetDisplacement(D{q}, rowc, dtb, Pf);
        Sn = vdef.interannualStrain(zc, H, dt_yr, sopt);
        R.(nm{q}).null_eps_v(u, k) = Sn.eps_v; R.(nm{q}).null_C(u, k) = Sn.C; R.(nm{q}).null_dh(:, u, k) = H;
      end
    end
  end

  fprintf('[%s] %d blocks, x %.1f-%.1f km from camp, dt %.3f yr, fc %.0f MHz, bin %.3f ns\n', ...
    TL.name, nb, min(R.x_km), max(R.x_km), dt_yr, fc/1e6, dtb*1e9);
  fprintf('  %6s %6s | %-41s | %-41s | %s\n', 'x[km]', 'base m', 'COARSE eps_v/yr   sd    C m/yr    sd', ...
    'FINE   eps_v/yr   sd    C m/yr    sd', 'coh before -> after (firn / deep), null eps_v fine Feb/Dec');
  sh = zc < opts.z_firn;
  for k = 1:nb
    c0 = R.coh0(:, :, k); c1 = R.coh(:, :, k);
    fprintf('  %6.2f %6.1f | %+10.2e %8.1e %+7.3f %6.3f | %+10.2e %8.1e %+7.3f %6.3f | %.2f->%.2f / %.2f->%.2f  %+9.1e %+9.1e\n', ...
      R.x_km(k), R.z_base(k), R.coarse.eps_v(k), R.coarse.eps_v_sd(k), R.coarse.C(k), R.coarse.C_sd(k), ...
      R.fine.eps_v(k), R.fine.eps_v_sd(k), R.fine.C(k), R.fine.C_sd(k), ...
      med(c0(sh, :)), med(c1(sh, :)), med(c0(~sh, :)), med(c1(~sh, :)), R.fine.null_eps_v(1,k), R.fine.null_eps_v(2,k));
  end
  OUT(end+1) = struct('section', TL.name, 'x_km', R.x_km, 'lat', R.lat, 'lon', R.lon, 'z', zc, 'n', nc, ...
    'coarse', R.coarse, 'fine', R.fine, 'coh', R.coh, 'coh0', R.coh0, 'null_coh', R.null_coh, 'r', R.r, 'null_r', R.null_r, 'B', R.B, 'null_B', R.null_B, ...
    'cycles', R.cycles, 'null_names', {null_names}, 'dt_yr', dt_yr, 'pairs', pairs, ...
    'z_base', R.z_base, 'fc', fc, 'dt_bin', dtb); %#ok<AGROW>
  x0 = x0 + len_km;
  clear M F
end

if opts.save && ~isempty(OUT)
  out_fn = fullfile(vdef.figureDir(), 'transect_strain.mat');
  save(out_fn, 'OUT', 'opts');
  fprintf('saved %s\n', out_fn);
end
end

function m = mean_min(D, nmin)
% row mean over the measured entries, NaN where fewer than nmin
m = mean(D, 2, 'omitnan');
m(sum(isfinite(D), 2) < nmin) = NaN;
end

function s = jk_sd(v)
% jackknife standard error from leave-one-out replicates
v = v(isfinite(v)); n = numel(v);
if n < 2, s = NaN; return; end
s = sqrt((n-1)/n * sum((v - mean(v)).^2));
end

function B = block_baseline(pass, en, ij, cols)
% median cross-track separation of the two passes' tracks over the block [m]
B = median(abs(pass(en(ij(2))).ref_y(cols) - pass(en(ij(1))).ref_y(cols)), 'omitnan');
end

function m = med(x)
m = median(x(:), 'omitnan');
end

function fc = pass_fc(p)
% Centre frequency of a pass, from whichever of the two wfs layouts
% combine_passes wrote (as opr_vvel/vvel_task.m reads it)
fc = [];
if isfield(p, 'wfs') && ~isempty(p.wfs)
  if isfield(p, 'wf') && ~isempty(p.wf) && numel(p.wfs) >= p.wf ...
      && isfield(p.wfs(p.wf), 'fc') && ~isempty(p.wfs(p.wf).fc)
    fc = p.wfs(p.wf).fc;
  elseif isfield(p.wfs(1), 'fc') && ~isempty(p.wfs(1).fc)
    fc = p.wfs(1).fc;
  end
end
if isempty(fc), error('transect_strain:fc', 'no centre frequency on the pass; set opts.fc'); end
end

function L = section_len_km(TL)
% straight-line length, only to keep x_km offsets right when a section is skipped
L = hypot((TL.stop.lat - TL.start.lat)*111.2, (TL.stop.lon - TL.start.lon)*111.2*cosd(TL.start.lat));
end
