%EXPORT_SECTION_BLOCKS Per-block tidal response of each 2022 line, for scripts/figures/line_sections.py.
%
%   For every 125 m block (CSARP_vvel_net_fine; the 500 m build where a
%   line is absent from it) of GL1-GL4: the column change over the top
%   REF_DEPTH metres per metre of CATS2008 tide, from the all-pairs
%   network of that block, and its 1-sigma, at the block's position on the
%   main pass. Pairs that fail vdef.pairAligned or lie more than
%   MAX_BASELINE apart are left out.
%
%   Writes data/EAGER_2022_section_blocks.csv (or <figs>/ when
%   RADAR_VELOCITY_FIGS is set, as on the server).
%
%   Run on the server:
%     /opt/sw/matlab/2024b/bin/matlab -batch "run('.../export_section_blocks.m')"

here = fileparts(mfilename('fullpath')); root = fileparts(fileparts(here));
addpath(root, here);
PD = vdef.productDirs();
REF_DEPTH = 100; MAX_BASELINE = 10;
if isempty(getenv('RADAR_VELOCITY_FIGS')), out_dir = fullfile(root, 'data'); else, out_dir = vdef.figureDir(); end
fn = fullfile(out_dir, 'EAGER_2022_section_blocks.csv');
fid = fopen(fn, 'w'); assert(fid > 0, 'cannot write %s', fn);
fprintf(fid, 'line,lat,lon,block_m,response_mm_per_m,response_sd\n');
for nm = {'GL1', 'GL2', 'GL3', 'GL4'}
  pn = ['EAGER_2022_' nm{1}];
  S = one_line(pn, PD.net_fine_dir, PD.mp_dir, REF_DEPTH, MAX_BASELINE);
  if isempty(S)
    fprintf('%s absent from the 125 m build, using the 500 m one\n', pn);
    S = one_line(pn, PD.net_dir, PD.mp_dir, REF_DEPTH, MAX_BASELINE);
  end
  assert(~isempty(S), 'no usable product for %s', pn);
  la = interp1(S.track_at, S.track_lat, S.along, 'linear', 'extrap');
  lo = interp1(S.track_at, S.track_lon, S.along, 'linear', 'extrap');
  for b = find(isfinite(S.adm(:)) & isfinite(S.adm_std(:))).'
    fprintf(fid, '%s,%.7f,%.7f,%.1f,%.4f,%.4f\n', nm{1}, la(b), lo(b), S.step, S.adm(b), S.adm_std(b));
  end
  fprintf('%s: %d blocks at %.0f m, %+.2f..%+.2f mm/m\n', pn, numel(S.adm), S.step, min(S.adm), max(S.adm));
end
fclose(fid); fprintf('wrote %s\n', fn);

%% ========================================================================
function S = one_line(pn, net_dir, mp_dir, REF_DEPTH, MAX_BASELINE)
%ONE_LINE Per-block tidal admittance and the leg's full-resolution track.
S = [];
f = dir(fullfile(net_dir, [pn '_vvel_*.mat']));
if isempty(f), return; end
keep = ~cellfun('isempty', regexp({f.name}, ...
  ['^' regexptranslate('escape',pn) '_vvel_\d+_\d+\.mat$'], 'once'));
f = f(keep);
if isempty(f), return; end
L = load(fullfile(mp_dir, sprintf('%s_multipass03.mat', pn)), 'pass');
Np = numel(L.pass); elev = nan(1,Np); ptime = nan(1,Np);
for k = 1:Np
  elev(k)  = mean(L.pass(k).elev,'omitnan');
  ptime(k) = mean(L.pass(k).gps_time,'omitnan');
end

P = []; D = []; W = []; along = []; Nblk = 0; imain = 1;
for q = 1:numel(f)
  tok = regexp(f(q).name, ['^' regexptranslate('escape',pn) '_vvel_(\d+)_(\d+)\.mat$'], ...
    'tokens','once');
  o = load(fullfile(net_dir, f(q).name));
  if ~vdef.pairAligned(o), continue; end
  if max(abs(o.baseline_y)) > MAX_BASELINE, continue; end
  if Nblk == 0
    Nblk = numel(o.S1); along = o.Along_track(:);
    if isfield(o,'baseline_main_idx') && ~isempty(o.baseline_main_idx)
      imain = o.baseline_main_idx;
    end
  end
  sv = nan(Nblk,1);
  for b = 1:Nblk
    d = o.depth_blk(:,b); ok = isfinite(d) & isfinite(o.dh_blk(:,b));
    if ~any(ok) || max(d(ok)) < REF_DEPTH, continue; end
    sv(b) = interp1(d(ok), o.dh_blk(ok,b), REF_DEPTH,'linear',NaN)/REF_DEPTH;
  end
  if all(~isfinite(sv)), continue; end
  if isempty(D), D = sv; else, D(:,end+1) = sv; end %#ok<AGROW>
  P(end+1,:) = [str2double(tok{1}), str2double(tok{2})]; %#ok<AGROW>
  W(end+1) = max(mean(o.coh_blk(:),'omitnan'),1e-3); %#ok<AGROW>
end
if size(P,1) < 10, return; end

N = vdef.invertNetwork(P, D, struct('n_sigma',3,'weights',W,'n_epoch',Np));
tday = (ptime - min(ptime))/86400;
% The tide is CATS2008 at each pass mid-time, with the pass gate, from the
% same helper the flexure inversion uses (scripts/diagnostics/pass_tide.m)
% - NOT the line-mean GPS height, which carries a per-pass height error
% that attenuated this admittance by 15-25% and let a 1.1 m bad pass
% through (see vdef.surfaceAdmittance).
tide = pass_tide(pn, mp_dir);
A = vdef.fitTideAdmittance(N.x, tday, tide);

if imain < 1 || imain > Np, imain = 1; end
S = struct('name',pn, 'along',along, ...
  'adm',     1e3*REF_DEPTH*A.admittance(:), ...
  'adm_std', 1e3*REF_DEPTH*A.admittance_std(:), ...
  'step',    median(diff(along)), ...
  'track_at',  L.pass(imain).along_track(:), ...
  'track_lat', L.pass(imain).lat(:), ...
  'track_lon', L.pass(imain).lon(:));
end
