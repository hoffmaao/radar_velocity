function S = igram_schematic(opts)
%IGRAM_SCHEMATIC The real interferogram drawn in scripts/figures/method_schematic.py.
%
%   Picks the pair with the strongest CREDIBLE column signal in the all-pairs
%   network of the current build (vdef.productDirs), forms its interferogram
%   exactly as the chain does (vdef.multilook with the vvel_defaults window,
%   coalignment only on a build that needs it, vdef.pairAligned and the
%   baseline gate), crops it to the column, and saves what the schematic
%   reads to data/EAGER_2022_igram_schematic.mat.
%
%   THE PAIR. Every gate-passing pair of every line is ranked by the rms of
%   its block dh at opts.z_rank (150 m). A pair only qualifies if that rms
%   GROWS with depth - rms at opts.z_check (100 m) below rms at 150 m - so
%   a pair whose "signal" is already full-size near the surface (a
%   registration fault, not strain) is never chosen. opts.product with
%   opts.ref_idx / opts.sec_idx picks a pair by hand instead.
%
%   THE TIDE in t_pass / tide_pass is the CATS2008 prediction at each pass
%   mid-time, the regressor every result in this project uses - for every
%   pass, including any the tide gate drops, since the schematic draws them.
%
%   opts (all optional): .product, .ref_idx, .sec_idx, .z_rank (150),
%   .z_check (100), .twtt_window [us] ([-0.15 3.6], relative to the
%   surface), .ncol (480, columns kept after decimation), .out.
%
%   Run on the server:
%     /opt/sw/matlab/2024b/bin/matlab -batch \
%       "addpath('<code>/scripts/diagnostics'); igram_schematic"

if nargin < 1, opts = struct(); end
here = fileparts(mfilename('fullpath')); root = fileparts(fileparts(here));
addpath(root); addpath(here); addpath(fullfile(root, 'opr_vvel'));
def = struct('product', '', 'ref_idx', [], 'sec_idx', [], 'z_rank', 150, 'z_check', 100, ...
  'twtt_window', [-0.15 3.6], 'ncol', 480, 'out', fullfile(root, 'data', 'EAGER_2022_igram_schematic.mat'));
fn = fieldnames(def);
for i = 1:numel(fn), if ~isfield(opts, fn{i}) || isempty(opts.(fn{i})), opts.(fn{i}) = def.(fn{i}); end, end
PD = vdef.productDirs();
P = vdef.firnColumn(vdef.defaultParams());

%% the pair
if isempty(opts.product)
  best = struct('score', -Inf);
  for pn = vdef.surveyLines()
    param = vvel_defaults(struct('vvel', struct('pass_name', pn{1}))); o = param.vvel;
    f = dir(fullfile(PD.net_dir, [pn{1} '_vvel_*.mat']));
    f = f(~cellfun('isempty', regexp({f.name}, '_vvel_\d+_\d+\.mat$', 'once')));
    for q = 1:numel(f)
      ws = warning('off', 'MATLAB:load:variableNotFound');
      r = load(fullfile(PD.net_dir, f(q).name), 'dh_blk', 'depth_blk', 'pass_idx_ref', 'pass_idx_sec', ...
        'coalign_applied', 'aligned', 'baseline_y');
      warning(ws);
      if ~vdef.pairAligned(r) || max(abs(r.baseline_y)) > o.max_baseline, continue; end
      h = rms_at(r, [opts.z_check opts.z_rank]);
      if ~all(isfinite(h)) || h(2) <= h(1), continue; end
      if h(2) > best.score
        best = struct('score', h(2), 'h100', h(1), 'product', pn{1}, 'ref', r.pass_idx_ref, 'sec', r.pass_idx_sec);
      end
    end
  end
  assert(isfinite(best.score), 'no pair qualifies in %s', PD.net_dir);
  opts.product = best.product; opts.ref_idx = best.ref; opts.sec_idx = best.sec;
  fprintf('pair: %s %d vs %d, rms dh %.1f mm at %d m (%.1f at %d m)\n', best.product, best.ref, best.sec, ...
    1e3*best.score, opts.z_rank, 1e3*best.h100, opts.z_check);
end

%% the interferogram, as the chain forms it
param = vvel_defaults(struct('vvel', struct('pass_name', opts.product))); o = param.vvel;
D = load(fullfile(PD.mp_dir, sprintf('%s_multipass03.mat', opts.product)), 'data', 'pass', 'param_multipass');
pm = D.param_multipass.multipass;
if isfield(pm, 'pass_en_mask') && ~isempty(pm.pass_en_mask), en = find(pm.pass_en_mask); else, en = 1:numel(D.pass); end
mp_ = D.pass(pm.baseline_master_idx); Time = mp_.time(:); Nx = size(D.data, 2);
if isfield(mp_, 'surface') && ~isempty(mp_.surface), Surface = mp_.surface(:).'; else, Surface = mp_.layers(1).twtt_ref(:).'; end
Surface = Surface(1:Nx);
fc = 750e6; if isfield(mp_, 'wfs') && isfield(mp_.wfs(1), 'fc') && ~isempty(mp_.wfs(1).fc), fc = mp_.wfs(1).fc; end
s_ref = D.data(:, :, en == opts.ref_idx); s_sec = D.data(:, :, en == opts.sec_idx);
cq = NaN; dtau = NaN;
if vdef.zmotionApplied(D.param_multipass)
  [s_sec, ca] = vdef.coalignPair(s_ref, s_sec, struct('Time', Time, 'Surface', Surface, 'fc', fc), o);
  cq = ca.quality; dtau = ca.dtau_bulk*1e9;
end
[ig, coh] = vdef.multilook(s_ref, s_sec, o.mlook_window);
tsurf = Time - mean(Surface, 'omitnan');
rows = tsurf >= opts.twtt_window(1)*1e-6 & tsurf <= opts.twtt_window(2)*1e-6;
cols = unique(round(linspace(1, Nx, opts.ncol)));
[depth, nloc] = vdef.depthFromTwtt(P, tsurf);
along = mp_.along_track(:);

% every pass's CATS2008 tide, gated or not: the schematic draws them all
[~, ~, info] = pass_tide(opts.product, PD.mp_dir); tide = cats2008_tide(info.tmid);
S = struct('phase', single(angle(ig(rows, cols))), 'coherence', single(coh(rows, cols)), ...
  'amp_ref', single(10*log10(abs(s_ref(rows, cols)).^2)), 'amp_sec', single(10*log10(abs(s_sec(rows, cols)).^2)), ...
  'x_km', single((along(cols) - along(1)).'/1e3), 'twtt_us', single(tsurf(rows)*1e6), ...
  'depth_m', single(depth(rows)), 'n_local', single(nloc(rows)), ...
  'tide_pass', tide(:).', 't_pass', info.tmid(:).', 'en', uint8(en(:).'), 'fc', fc, ...
  'ref_idx', opts.ref_idx, 'sec_idx', opts.sec_idx, 'tide_ref', tide(opts.ref_idx), 'tide_sec', tide(opts.sec_idx), ...
  't_ref', info.tmid(opts.ref_idx), 't_sec', info.tmid(opts.sec_idx), 'coalign_quality', cq, 'dtau_bulk_ns', dtau, ...
  'product', opts.product, 'build', PD.build);
save(opts.out, '-struct', 'S', '-v7');
fprintf('Wrote %s: %s passes %d/%d, %d x %d, tide %+.2f m apart\n', opts.out, opts.product, opts.ref_idx, ...
  opts.sec_idx, nnz(rows), numel(cols), S.tide_sec - S.tide_ref);
end

function h = rms_at(r, zq)
%RMS_AT rms over blocks of a pair's dh at the given depths.
h = nan(size(zq)); nb = size(r.dh_blk, 2); v = nan(nb, numel(zq));
for b = 1:nb
  d = r.depth_blk(:, b); y = r.dh_blk(:, b); g = isfinite(d) & isfinite(y);
  if nnz(g) < 10 || max(d(g)) < max(zq), continue; end
  [du, iu] = unique(d(g)); yg = y(g);
  v(b, :) = interp1(du, yg(iu), zq, 'linear', NaN);
end
for j = 1:numel(zq), c = v(:, j); c = c(isfinite(c)); if numel(c) >= 3, h(j) = sqrt(mean(c.^2)); end, end
end
