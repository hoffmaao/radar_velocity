function OUT = transect_pair_quality(opts)
%TRANSECT_PAIR_QUALITY Can each camp-to-McMurdo pair be interfered, and how deep?
%
%   WHAT THIS ANSWERS. The transect sections (opr_vvel/server/
%   transect_lines.m) pair trips a day apart (Feb 2024 out/back), ~2 h
%   apart (Dec 2024 out/back) and ~320 days apart (Feb x Dec). Over 320
%   days snowfall buries the old surface and the firn compacts, so the
%   column below the surface moves by up to about a range cell - and
%   multipass coregistered each pass with ONE fast-time shift. Before any
%   strain is formed this measures, per pair:
%     - the cross-track baseline (sec minus ref of multipass's ref_y),
%     - coherence vs time below the surface (median along track), and
%     - the layer-envelope delay vs time below the surface
%       (vdef.rangeOffset in depth windows, per along-track block): the
%       phase-blind, coarse displacement profile. A delay that changes down
%       the column is the firn-compaction + strain signal itself, and its
%       size says whether a depth-varying coregistration is needed before
%       the phase can be used.
%   The same-season pairs are the null test: their delay profile should be
%   flat at ~0 and their coherence is the ceiling the interannual pairs
%   can reach.
%
%   Everything is in SURFACE-FLATTENED coordinates: each pass is cut at
%   the main pass's surface bin per column, so row z is the same time
%   below the surface in every trace. With the surface-coupled build the
%   antenna rides the surface and the surface sits at the same bin in
%   every pass.
%
%   opts, all optional:
%     .sections   default all of transect_lines()
%     .mp_dir     default the scratch 2023_Antarctica_Ground nozc tree
%     .win        multilook window [rows cols], default [9 41]
%     .block_cols along-track block for the delay profile, default 200 (500 m)
%     .zwin       delay-window length [bins], default 160 (~0.6 us)
%     .zstep      delay-window step [bins], default 40
%     .max_twtt   deepest time below the surface analysed, default 3 us
%     .save       write <figs>/transect_pair_quality.mat, default true
%
%   Run on mem1 (needs the products):
%     matlab -batch "addpath('<code>/scripts/diagnostics'); transect_pair_quality"
%
%   See also vdef.rangeOffset, vdef.multilook, transect_lines.

here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
addpath(root); addpath(here); addpath(fullfile(root, 'opr_vvel', 'server'));

if nargin < 1, opts = struct(); end
d = struct('sections', {{}}, 'mp_dir', ...
  '/kucresis/scratch/hoffmana_sta/vvel/2023_Antarctica_Ground/CSARP_multipass_nozc', ...
  'win', [9 41], 'block_cols', 200, 'zwin', 160, 'zstep', 40, 'max_twtt', 3e-6, 'save', true);
fn = fieldnames(d);
for k = 1:numel(fn), if ~isfield(opts, fn{k}), opts.(fn{k}) = d.(fn{k}); end, end
if isempty(opts.sections), TLall = transect_lines(); opts.sections = {TLall.name}; end

OUT = struct('section', {}, 'trip', {}, 'twtt', {}, 'pairs', {}, 'ok', {});
for s = 1:numel(opts.sections)
  sec = opts.sections{s};
  f = fullfile(opts.mp_dir, [sec '_multipass03.mat']);
  if ~exist(f, 'file'), fprintf('[%s] no product %s - skipped\n', sec, f); continue; end
  TL = transect_lines(sec);
  fprintf('[%s] loading %s\n', sec, f);
  M = load(f, 'data', 'pass', 'param_multipass');
  mpm = M.param_multipass.multipass;
  en = find(mpm.pass_en_mask); main = mpm.baseline_master_idx;
  mo = find(en == main);
  time = M.pass(main).time(:); dt = time(2) - time(1);
  [Nt, Nx, ~] = size(M.data);

  % Flatten every pass at the main pass's own surface twtt (see
  % vdef.flattenAtSurface for why not the brightest return)
  srf = M.pass(main).surface(:).';
  if numel(srf) ~= Nx, srf = median(srf, 'omitnan'); end
  F = vdef.flattenAtSurface(M.data, time, srf, round(opts.max_twtt/dt));
  Nz = size(F, 1);
  z = (0:Nz-1).';

  % Blocks and delay windows
  nb = max(1, floor(Nx / opts.block_cols));
  edges = round(linspace(0, Nx, nb + 1));
  w0 = 10:opts.zstep:(Nz - opts.zwin);
  zc = (w0 + opts.zwin/2 - 0.5).' * dt;

  P = struct('i', {}, 'j', {}, 'trip_i', {}, 'trip_j', {}, 'dt_days', {}, ...
    'B_med', {}, 'B_p95', {}, 'bulk_ns', {}, 'coh_prof', {}, 'coh_blk', {}, ...
    'delay_twtt', {}, 'delay_blk_ns', {}, 'delay_med_ns', {});
  for a = 1:numel(en)
    for b = a+1:numel(en)
      i = en(a); j = en(b);
      [~, coh] = vdef.multilook(F(:,:,a), F(:,:,b), opts.win);
      cb = nan(Nz, nb); dl = nan(numel(w0), nb);
      for k = 1:nb
        cols = edges(k)+1:edges(k+1);
        cb(:,k) = median(coh(:,cols), 2, 'omitnan');
        for w = 1:numel(w0)
          % delay of the LATER pass relative to the earlier, in ns
          dl(w,k) = vdef.rangeOffset(F(:,:,b), F(:,:,a), w0(w) + (0:opts.zwin-1), cols, 3) * dt * 1e9;
        end
      end
      % residual BULK delay: median of the windowed delays. Each window
      % searches only +/-3 bins and returns NaN for a peak at that bound,
      % so a coregistration that missed by tens of bins (the inter-season
      % timing offset does that to a search seeded at zero) shows up as NaN
      % here, not as a plausible number. (A single wide-lag search over the
      % whole column was tried and rejected: on layered profiles it locks
      % onto secondary correlation peaks - it read -5.9 ns on the clean
      % 2 h Dec pair whose windows all read ~+1 ns.)
      bulk = median(dl(:), 'omitnan');
      if all(isnan(dl(:))), bulk = NaN; end
      By = M.pass(j).ref_y(:) - M.pass(i).ref_y(:);
      P(end+1) = struct('i', i, 'j', j, 'trip_i', TL.trip{i}, 'trip_j', TL.trip{j}, ...
        'dt_days', (median(M.pass(j).gps_time) - median(M.pass(i).gps_time)) / 86400, ...
        'B_med', median(By, 'omitnan'), 'B_p95', prctile(abs(By), 95), 'bulk_ns', bulk, ...
        'coh_prof', median(coh, 2, 'omitnan'), 'coh_blk', cb, ...
        'delay_twtt', zc, 'delay_blk_ns', dl, 'delay_med_ns', median(dl, 2, 'omitnan')); %#ok<AGROW>
    end
  end

  % Summary: coherence in three bands below the surface, and the delay
  % change from the shallowest to the deepest window (the coarse
  % compaction + strain signal)
  band = {[0.05 0.3], [0.3 1.0], [1.0 2.5]};   % us below the surface
  fprintf('[%s] %d passes, main %d (%s); %d blocks of %d cols\n', sec, numel(en), main, TL.trip{main}, nb, opts.block_cols);
  fprintf('  %-26s %7s %7s %7s %7s | coh %4.2f-%3.1f %3.1f-%3.1f %3.1f-%3.1f us | delay ns top -> bottom\n', ...
    'pair', 'dt[d]', 'Bmed', 'B95', 'bulk', band{1}, band{2}, band{3});
  for p = 1:numel(P)
    cbv = cellfun(@(r) median(P(p).coh_prof(z*dt >= r(1)*1e-6 & z*dt < r(2)*1e-6), 'omitnan'), band);
    dm = P(p).delay_med_ns; fv = find(isfinite(dm));
    if isempty(fv), dtxt = 'n/a'; else, dtxt = sprintf('%+.2f -> %+.2f', dm(fv(1)), dm(fv(end))); end
    fprintf('  %-26s %7.2f %7.1f %7.1f %+7.2f |      %4.2f      %4.2f      %4.2f    | %s\n', ...
      sprintf('%d-%d %s x %s', P(p).i, P(p).j, P(p).trip_i, P(p).trip_j), ...
      P(p).dt_days, P(p).B_med, P(p).B_p95, P(p).bulk_ns, cbv, dtxt);
  end
  OUT(end+1) = struct('section', sec, 'trip', {TL.trip}, 'twtt', z*dt, 'pairs', P, 'ok', true); %#ok<AGROW>
  clear M F coh
end

if opts.save && ~isempty(OUT)
  out_fn = fullfile(vdef.figureDir(), 'transect_pair_quality.mat');
  save(out_fn, 'OUT', 'opts');
  fprintf('saved %s\n', out_fn);
end
end
