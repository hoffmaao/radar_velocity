function tidal_fence_movie(opts)
%TIDAL_FENCE_MOVIE The shelf through a tidal cycle: radargrams on 3-D curtains,
%   moving with the tide, coloured by the tidal vertical strain rate we measure.
%
%   Each survey line is a vertical curtain at its true position (EPSG:3031
%   rotated so the survey runs along x, origin at the mean hinge) carrying
%   its own echo image (main pass of the surface-coupled build, log power,
%   radargrams_nozc.mat). Through one diurnal cycle of the REAL tide - the
%   CATS2008 prediction at the site (cats2008_tide), the same regressor
%   every response here was fitted against - taken from inside the survey:
%   by default the opts.period_h window, starting between the first and
%   last pass, with the largest tidal range (opts.t0 [UTC s] picks one):
%
%     - the curtains rise and fall by w(x)*eta(t), w the thin-plate hinge
%       profile (0 grounded, 1 floating, lambda = opts.lambda), so the hinge
%       stays put and the floating shelf heaves; the motion is exaggerated
%       (opts.vex) because 1 m is invisible against 250 m of ice,
%     - the colour over the echo image is the vertical strain RATE
%       d eps_zz/dt (x, z, t) = eps(x, z) * d eta/dt, with eps the tidal
%       strain per metre of tide from the per-block depth fit of
%       scripts/figures/line_profiles.py (trend-controlled response a_t of
%       tidal_stack_nozc.mat, dh quadratic in depth over 45-210 m, so eps is
%       a straight line in depth there; data/EAGER_2022_line_profiles.csv),
%       interpolated along track between blocks and drawn only inside that
%       window: the curves under the fence are the same fit at 130 m, so
%       the two can never disagree. Its opacity grows with the rate so the
%       echoes show through weak strain.
%       The quadrature response is left out: the measured lag is 0.15 +/-
%       0.42 h (scripts/diagnostics/tidal_phase.m), so the strain is in phase
%       with the tide and its rate peaks at mid-tide, a quarter period
%       before high water, and vanishes at high and low water.
%       opts.colour = 'strain' draws eps_zz = d a/d z * eta instead,
%     - side panels track the tide over the whole survey, with every pass of
%       every line marked where it was acquired (lines.tmid of the
%       elasticity fit, opts.fit_file) and the movie's window shaded, and
%       the tide rate that drives the colour. eta is the tide relative to
%       its survey mean: the response is per metre of tide DIFFERENCE, so
%       only changes in the tide matter, never its datum.
%
%     - under the fence, along track, the two deformation terms of every
%       line in one unit (10^-6 per hour), from the same per-block fits as
%       scripts/figures/line_profiles.py (data/EAGER_2022_line_profiles.csv,
%       opts.profiles): the TIDAL strain rate at 130 m - its amplitude per
%       metre of tide times the tide rate now, so the curve swings with the
%       tide, over a faint band of its full swing through the window - and
%       the SECULAR (stationary) strain rate, dashed, which does not move.
%
%   The shallow-firn part of the strain cannot be told from a daily process
%   in this pass set (tide and hour of day correlate at R^2 = 0.99); the
%   caption says so.
%
%   Writes EAGER_2022_tidal_fence_movie.mp4 and a still where the colour
%   peaks (mid rising tide for the rate, high tide for the strain).

if nargin < 1, opts = struct(); end
here = fileparts(mfilename('fullpath'));
addpath(fileparts(fileparts(here))); addpath(here); addpath(fullfile(fileparts(here), 'diagnostics'));   % cats2008_tide
def = struct('out_dir', vdef.figureDir(), 'stack', 'tidal_stack_nozc.mat', 'rg', 'radargrams_nozc.mat', ...
  'nframes', 72, 'fps', 12, 'period_h', 24.84, 't0', [], 'fit_file', 'flexure_fit_cats.mat', 'lambda', 1.3, ...
  'zex', 8, 'yex', 4, 'vex', 0.35, 'eclim', 10, 'rclim', 10, 'zmax', 320, 'view', [-38 22], ...
  'colour', 'rate', ...
  'profiles', fullfile(fileparts(fileparts(here)), 'data', 'EAGER_2022_line_profiles.csv'));
fn = fieldnames(def);
for i = 1:numel(fn), if ~isfield(opts, fn{i}) || isempty(opts.(fn{i})), opts.(fn{i}) = def.(fn{i}); end, end
A = load(fullfile(opts.out_dir, opts.stack)); OUT = A.OUT;
RG = load(fullfile(opts.out_dir, opts.rg));
ps = projcrs(3031);

% ---- rotated frame (as the maps and the fence)
X = []; Y = []; X0 = []; Y0 = [];
for k = 1:numel(OUT)
  [x, y] = projfwd(ps, OUT(k).lat(:), OUT(k).lon(:)); X = [X; x]; Y = [Y; y]; %#ok<AGROW>
  [~, i0] = min(abs(OUT(k).x_sea)); X0(end+1) = x(i0); Y0(end+1) = y(i0); %#ok<AGROW>
end
[V, D] = eig(cov([X Y])); [~, m] = max(diag(D)); u = V(:, m);
[~, i0] = min(OUT(1).x_sea); [~, i1] = max(OUT(1).x_sea);
[xa, ya] = projfwd(ps, OUT(1).lat([i0 i1]), OUT(1).lon([i0 i1]));
if u.' * [diff(xa); diff(ya)] < 0, u = -u; end
org = [mean(X0); mean(Y0)];
rot = @(x, y) deal(((x - org(1))*u(1) + (y - org(2))*u(2))/1e3, ((x - org(1))*(-u(2)) + (y - org(2))*u(1))/1e3);

% ---- the per-block fits, shared by the fence colour and the curves
PR = readtable(opts.profiles, 'TextType', 'string');
FIT_Z = [45 210];          % m: the fit window of line_profiles.py (apres_radar_depth FIT_LO, FIT_HI)

% ---- per line: radargram geometry, grey image, strain per metre of tide
PAL.neg = [0.698 0.094 0.169]; PAL.mid = [0.941 0.937 0.925]; PAL.pos = [0.165 0.471 0.839];
LCOL = [0.165 0.471 0.839; 0.85 0.45 0.10; 0.20 0.60 0.30; 0.45 0.30 0.65];   % pass markers, GL1-GL4
ndiv = 256; half = ndiv/2;
dmap = [interp1([0 1], [PAL.neg; PAL.mid], linspace(0, 1, half)); interp1([0 1], [PAL.mid; PAL.pos], linspace(0, 1, ndiv - half))];
Lc = struct('s', {}, 'n', {}, 'z', {}, 'grey', {}, 'eps', {}, 'w', {}, 'base', {});
for k = 1:numel(OUT)
  O = OUT(k); nm = strrep(O.name, 'EAGER_2022_', ''); R = RG.(nm);
  zk = R.z(:); keepz = zk <= opts.zmax; zk = zk(keepz);
  [xr, yr] = projfwd(ps, R.lat(:), R.lon(:)); [s, n] = rot(xr, yr);
  img = double(R.img(keepz, :));
  lo = prctile(img(:), 5); hi = prctile(img(:), 99.5);
  grey = 0.97 - 0.82*min(max((img - lo)/(hi - lo), 0), 1);              % strong echo = dark
  % strain per metre of tide: the SAME smooth fit the curves below and
  % line_profiles.py use - per block, dh(z) quadratic over FIT_Z, so the
  % strain is a straight line in depth, s130 + grad*(z - 130) - and nothing
  % outside the fit window. The local 50 m derivative this used to draw
  % disagreed in sign with the curves at a quarter of the blocks at 130 m:
  % at that scale it is mostly noise.
  q = PR(PR.line == string(nm), :);
  [xq, yq] = projfwd(ps, q.lat, q.lon); [sq_, ~] = rot(xq, yq); [sq_, o] = sort(sq_);
  e = 1e-5 * (q.tidal_strain(o).' + q.tidal_strain_grad(o).' .* (zk - 130));   % per m of tide
  sq = [min(s) - 1; sq_(:); max(s) + 1];                                % cover the whole curtain
  E = interp1(sq, e(:, [1 1:end end]).', s(:)).';                        % depth x along track
  E(zk < FIT_Z(1) | zk > FIT_Z(2), :) = NaN;                             % only where it was fitted
  E(zk > R.base(:).') = NaN;                                             % nothing below the ice base
  xs = s; w = zeros(size(xs)); fl = xs > 0; bx = xs(fl)/opts.lambda;
  w(fl) = 1 - exp(-bx).*(cos(bx) + sin(bx));                            % thin-plate hinge profile
  Lc(k) = struct('s', s(:).', 'n', n(:).', 'z', zk, 'grey', grey, 'eps', E, 'w', w(:).', 'base', R.base(:).');
end

% ---- along-track deformation curves, per line, in the fence's frame
CV = struct('s', {}, 'amp', {}, 'sec', {});
for k = 1:numel(OUT)
  nm = string(strrep(OUT(k).name, 'EAGER_2022_', '')); q = PR(PR.line == nm, :);
  [xq, yq] = projfwd(ps, q.lat, q.lon); [sq_, ~] = rot(xq, yq); [sq_, o] = sort(sq_);
  CV(k) = struct('s', sq_(:).', 'amp', q.tidal_strain(o).', 'sec', q.secular_rate(o).');
end
TID = 10;                 % 1e-5 per m of tide x m/h -> 1e-6 per h
SEC = 1e3/(365.25*24);    % 1e-3 per yr -> 1e-6 per h

% ---- tide: CATS2008 over the survey, the passes on it, and the movie's window
F = load(fullfile(opts.out_dir, opts.fit_file)); F = F.(char(fieldnames(F)));
tp = []; lp = [];
for k = 1:numel(F.lines)
  g = isfinite(F.lines(k).tmid); tp = [tp F.lines(k).tmid(g)]; lp = [lp k*ones(1, nnz(g))]; %#ok<AGROW>
end
assert(~isempty(tp), '%s carries no pass times', opts.fit_file);
ts = (floor(min(tp)/3600) - 12)*3600 : 300 : (ceil(max(tp)/3600) + 12)*3600;   % survey +/- 12 h, 5 min
eta_s = cats2008_tide(ts); eref = mean(eta_s, 'omitnan'); eta_s = eta_s - eref;
T = opts.period_h*3600;
if isempty(opts.t0)
  % the window of largest range that starts between the first and last pass
  c0 = min(tp) : 1800 : max(tp) - T; rng_ = nan(size(c0));
  for q = 1:numel(c0), w_ = ts >= c0(q) & ts <= c0(q) + T; rng_(q) = max(eta_s(w_)) - min(eta_s(w_)); end
  [~, q] = max(rng_); opts.t0 = c0(q);
end
tf = opts.t0 + linspace(0, T, opts.nframes + 1); tf = tf(1:end-1);
t = (tf - opts.t0)/3600;                                             % elapsed hours
eta = cats2008_tide(tf) - eref;
deta = (cats2008_tide(tf + 900) - cats2008_tide(tf - 900)) / 0.5;      % m per hour, central difference
assert(all(isfinite(eta)) && all(isfinite(deta)), 'the movie window leaves the CATS2008 prediction');
tw = opts.t0 : 300 : opts.t0 + T;                                    % the window, densely, for the rate panel
deta_w = (cats2008_tide(tw + 900) - cats2008_tide(tw - 900)) / 0.5;
dec1 = posixtime(datetime(2022, 12, 1, 'TimeZone', 'UTC'));
day_ = @(s) 1 + (s - dec1)/86400;                                    % day of December 2022 (UTC)
fprintf('tide window %s to %s UTC, range %.2f m\n', ...
  char(datetime(opts.t0, 'ConvertFrom', 'posixtime', 'Format', 'dd-MMM HH:mm')), ...
  char(datetime(opts.t0 + T, 'ConvertFrom', 'posixtime', 'Format', 'dd-MMM HH:mm')), max(eta) - min(eta));
% one y range for the curve panel over every frame, so the curves move and
% the axes do not
ymax = max([abs([CV.amp])*max(abs(deta_w))*TID, abs([CV.sec])*SEC]);
ylc = [-1 1]*ceil(1.1*ymax);
rate = strcmp(opts.colour, 'rate');
if rate   % strain rate in 1e-6 per hour
  drive = deta * 1e6; clim_ = opts.rclim; cblab = 'Strain rate (10^{-6}/h)'; still_k = find(deta == max(deta), 1);
else      % strain in 1e-5
  drive = eta * 1e5;  clim_ = opts.eclim; cblab = 'Vertical strain (10^{-5})'; still_k = find(eta == max(eta), 1);
end

% ---- frames
vw = VideoWriter(fullfile(opts.out_dir, 'EAGER_2022_tidal_fence_movie.mp4'), 'MPEG-4');
vw.FrameRate = opts.fps; vw.Quality = 95; open(vw);
for f = 1:opts.nframes
  h = figure('Visible', 'off', 'Color', 'w', 'Units', 'pixels', 'Position', [0 0 1600 900]);
  if exist('theme', 'file'), theme(h, 'light'); end
  ax = axes('parent', h, 'Position', [0.02 0.31 0.70 0.67]); hold(ax, 'on');
  for k = 1:numel(Lc)
    C = Lc(k); ep = C.eps * drive(f);                                   % colour units
    ep(~isfinite(ep)) = 0;     % no estimate: plain radargram (min/max ignore NaN and would saturate it)
    ci = max(1, min(ndiv, round((ep + clim_)/(2*clim_)*(ndiv - 1)) + 1)); ci(~isfinite(ci)) = half;
    al = 0.85*min(1, abs(ep)/clim_); al(~isfinite(al)) = 0;
    rgb = zeros([size(C.grey) 3]);
    for c = 1:3, col = dmap(:, c); rgb(:,:,c) = (1 - al).*C.grey + al.*col(ci); end
    rgb(repmat(~isfinite(C.grey), 1, 1, 3)) = 1;
    Zs = -C.z/1e3*opts.zex + C.w*eta(f)*opts.vex;
    surf(ax, repmat(C.s, numel(C.z), 1), repmat(C.n*opts.yex, numel(C.z), 1), Zs, rgb, ...
      'FaceColor', 'texturemap', 'EdgeColor', 'none');
    plot3(ax, C.s, C.n*opts.yex, C.w*eta(f)*opts.vex, '-', 'Color', [0.15 0.15 0.15], 'LineWidth', 1);
    hbase = plot3(ax, C.s, C.n*opts.yex, -C.base/1e3*opts.zex + C.w*eta(f)*opts.vex, '-', ...
      'Color', [0.05 0.25 0.55], 'LineWidth', 2.2);                       % ice base, heaving with the shelf
  end
  set(ax, 'DataAspectRatio', [1 1 1], 'XLim', [-0.8 4.8], 'YLim', [-0.35 0.35]*opts.yex, ...
    'ZLim', [-opts.zmax/1e3*opts.zex - 0.1, max(abs(eta_s))*opts.vex + 0.3], 'FontSize', 10, 'TickDir', 'out');
  view(ax, opts.view); grid(ax, 'on'); set(ax, 'GridAlpha', 0.12);
  zt = 0:50:300; set(ax, 'ZTick', -fliplr(zt)/1e3*opts.zex, 'ZTickLabel', arrayfun(@num2str, fliplr(zt), 'uni', 0));
  set(ax, 'YTick', (-0.2:0.2:0.2)*opts.yex, 'YTickLabel', {'-0.2', '0', '0.2'});
  xlabel(ax, 'Along track (km)'); ylabel(ax, sprintf('Across track (km, \\times%d)', opts.yex)); zlabel(ax, sprintf('Ice depth (m, \\times%d)', opts.zex));
  colormap(ax, dmap); clim(ax, [-clim_ clim_]);
  legend(ax, hbase, 'Ice base', 'Location', 'southwest', 'FontSize', 10, 'Box', 'off');
  cb = colorbar(ax, 'Position', [0.715 0.60 0.012 0.30]); cb.Label.String = cblab; cb.FontSize = 10;
  % along-track deformation: tidal now (solid, swinging) and secular (dashed, fixed)
  a4 = axes('parent', h, 'Position', [0.08 0.08 0.60 0.19]); hold(a4, 'on');
  plot(a4, [-0.8 4.8], [0 0], '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.8);
  for k = 1:numel(CV)
    c = CV(k); sw = abs(c.amp)*max(abs(deta_w))*TID;            % the full swing through the window
    fill(a4, [c.s fliplr(c.s)], [sw -fliplr(sw)], LCOL(k, :), 'FaceAlpha', 0.08, 'EdgeColor', 'none');
    plot(a4, c.s, c.amp*deta(f)*TID, '-', 'Color', LCOL(k, :), 'LineWidth', 1.8);
    plot(a4, c.s, c.sec*SEC, '--', 'Color', LCOL(k, :), 'LineWidth', 1.4);
  end
  ht = plot(a4, NaN, NaN, '-k', 'LineWidth', 1.8); hs = plot(a4, NaN, NaN, '--k', 'LineWidth', 1.4);
  set(a4, 'XLim', [-0.8 4.8], 'YLim', ylc, 'FontSize', 9, 'Box', 'off', 'TickDir', 'out');
  grid(a4, 'on'); xlabel(a4, 'Along track (km)'); ylabel(a4, 'Strain rate (10^{-6}/h)');
  % above the panel's top right, clear of every curve
  legend(a4, [ht hs], {'Tidal', 'Secular'}, 'Position', [0.56 0.272 0.12 0.025], 'FontSize', 9, ...
    'Box', 'off', 'Orientation', 'horizontal');
  % tide panel
  a2 = axes('parent', h, 'Position', [0.815 0.58 0.165 0.30]); hold(a2, 'on');
  yl2 = [-1 1]*1.15*max(abs(eta_s));
  fill(a2, day_(opts.t0 + [0 T T 0]), yl2([1 1 2 2]), [0.90 0.90 0.90], 'EdgeColor', 'none');   % the movie's window
  plot(a2, day_(ts), eta_s, '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.2);
  hp = gobjects(1, numel(F.lines));
  for k = 1:numel(F.lines)                                          % every pass, where it was acquired
    hp(k) = plot(a2, day_(tp(lp == k)), cats2008_tide(tp(lp == k)) - eref, 'o', 'MarkerSize', 3.5, ...
      'MarkerFaceColor', LCOL(k, :), 'MarkerEdgeColor', 'none');
  end
  plot(a2, day_(tf(f)), eta(f), 'o', 'MarkerFaceColor', PAL.neg, 'MarkerEdgeColor', 'k', 'MarkerSize', 8);
  set(a2, 'XLim', day_(ts([1 end])), 'YLim', yl2, 'FontSize', 9, 'Box', 'off', 'TickDir', 'out', ...
    'XTick', ceil(day_(ts(1))):floor(day_(ts(end))));
  grid(a2, 'on'); xlabel(a2, 'Date (Dec 2022)'); ylabel(a2, 'Tide height (m)');
  legend(hp, strrep({F.lines.name}, 'EAGER_2022_', ''), 'Position', [0.815 0.488 0.165 0.03], ...
    'Orientation', 'horizontal', 'FontSize', 9, 'Box', 'off');
  a3 = axes('parent', h, 'Position', [0.815 0.16 0.165 0.30]); hold(a3, 'on');
  plot(a3, (tw - opts.t0)/3600, deta_w*100, '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.4);
  plot(a3, t(f), deta(f)*100, 'o', 'MarkerFaceColor', PAL.pos, 'MarkerEdgeColor', 'k', 'MarkerSize', 8);
  set(a3, 'XLim', [0 opts.period_h], 'FontSize', 9, 'Box', 'off', 'TickDir', 'out', 'XTick', 0:6:24);
  grid(a3, 'on'); xlabel(a3, 'Elapsed time (h)'); ylabel(a3, 'Tide rate (cm/h)');
  img = print(h, '-RGBImage', '-r96');            % off-screen: getframe needs a live display and can block when it sleeps
  img = img(1:2*floor(end/2), 1:2*floor(end/2), :);
  writeVideo(vw, img);
  if f == still_k, imwrite(img, fullfile(opts.out_dir, 'EAGER_2022_tidal_fence_still.png')); end
  close(h);
end
close(vw);
fprintf('Wrote %s (%d frames)\n', fullfile(opts.out_dir, 'EAGER_2022_tidal_fence_movie.mp4'), opts.nframes);
end
