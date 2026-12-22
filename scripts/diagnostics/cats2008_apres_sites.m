function cats2008_apres_sites(opts)
%CATS2008_APRES_SITES Write the CATS2008 tide at each ApRES station, cats2008_apres_sites.csv.
%
%   The tide series the ApRES rate method regresses on
%   (scripts/figures/apres_radar_depth.py, export_apres_pairs.py,
%   apres_site_admittance.py). Each station is served by the NEAREST WET
%   CELL of the model: GA01, GA04 and GA05 sit inside the CATS2008
%   grounded mask, where tmd_predict returns NaN, so the series comes from
%   the closest point that has a prediction. The header records that
%   distance per station. Tidal phase over a few km is negligible at these
%   periods - the stations' series differ by ~0.2% - so this is
%   defensibility, not a correction.
%
%   WHY A SCRIPT. The CSV was first committed as data covering 7-13 Dec
%   2022. GA10's only ApRES session is 6 Dec, outside it, so the window
%   had to grow, and a committed series nobody can regenerate is one
%   nobody can extend. This reproduces the original values over 7-13 Dec
%   and writes the wider window.
%
%   opts (all optional): .model (CATS2008_v2023.nc), .tmd (TMD toolbox
%   dir), .t0, .t1 (datetimes, default 1-14 Dec 2022 UTC), .step
%   (minutes, 5), .out (cats2008_apres_sites.csv beside this file).
%   Needs TMD 3 (tmd_predict) and the model file, both local-only.

if nargin < 1, opts = struct(); end
here = fileparts(mfilename('fullpath'));
def = struct('model', fullfile(getenv('HOME'), 'rosetta', 'data', 'CATS2008_v2023.nc'), ...
  'tmd', fullfile(getenv('HOME'), 'rosetta', 'scripts', 'TMD'), ...
  't0', datetime(2022, 12, 1, 'TimeZone', 'UTC'), 't1', datetime(2022, 12, 14, 'TimeZone', 'UTC'), ...
  'step', 5, 'out', fullfile(here, 'cats2008_apres_sites.csv'));
fn = fieldnames(def);
for i = 1:numel(fn), if ~isfield(opts, fn{i}) || isempty(opts.(fn{i})), opts.(fn{i}) = def.(fn{i}); end, end
assert(exist(opts.model, 'file') == 2, 'CATS2008 model not found: %s', opts.model);
addpath(opts.tmd);

% station positions, the lat/lon list beside the EPSG:3031 one
fid = fopen(fullfile(fileparts(here), '..', 'data', 'gis', 'McM_GNSS_ApRES.txt'), 'r');
C = textscan(fid, '%s %f %f', 'HeaderLines', 1); fclose(fid);
sites = {'GA01', 'GA04', 'GA05', 'GA10'};

t = (opts.t0:minutes(opts.step):opts.t1)';
dn = datenum(t);   %#ok<DATNM> TMD takes datenum, and the CSV's first column is one
H = nan(numel(t), numel(sites)); off_km = nan(1, numel(sites));
ps = projcrs(3031);
for k = 1:numel(sites)
  i = find(strcmp(C{1}, sites{k}), 1);
  assert(~isempty(i), 'no position for %s', sites{k});
  [x0, y0] = projfwd(ps, C{2}(i), C{3}(i));
  % candidate cells on a 250 m grid out to 6 km, nearest first; the first
  % with a prediction is the nearest wet cell
  [dx, dy] = meshgrid(-6000:250:6000);
  r = hypot(dx(:), dy(:)); [r, o] = sort(r); dx = dx(o); dy = dy(o);
  [la, lo] = projinv(ps, x0 + dx, y0 + dy);
  z1 = tmd_predict(opts.model, la, lo, dn(1));
  j = find(isfinite(z1), 1);
  assert(~isempty(j), '%s: no wet cell within 6 km', sites{k});
  off_km(k) = r(j)/1e3;
  H(:, k) = tmd_predict(opts.model, la(j), lo(j), dn);
end

fid = fopen(opts.out, 'w');
fprintf(fid, '# CATS2008 v2023 elevation at the nearest WET cell to each ApRES\n');
fprintf(fid, '# station (MATLAB TMD). Stations inside the model grounded mask\n');
fprintf(fid, '# are served by the nearest wet cell; offsets in km:\n');
for k = 1:numel(sites), fprintf(fid, '#   %s %.1f km\n', sites{k}, off_km(k)); end
fprintf(fid, '# Written by scripts/diagnostics/cats2008_apres_sites.m\n');
fprintf(fid, 'datenum,iso,%s\n', strjoin(sites, ','));
iso = cellstr(char(t, 'yyyy-MM-dd''T''HH:mm:ss'));
for n = 1:numel(t)
  fprintf(fid, '%.10f,%s%s\n', dn(n), iso{n}, sprintf(',%.6f', H(n, :)));
end
fclose(fid);
fprintf('Wrote %s: %s to %s, %d steps; wet-cell offsets %s km\n', opts.out, char(t(1)), char(t(end)), ...
  numel(t), mat2str(off_km, 2));
end
