function elasticity_map_view(opts)
%ELASTICITY_MAP_VIEW Local E* and the tidal response of the column, side by side in map view.
%
%   Two panels on the same EPSG:3031 frame over the REMA hillshade, with
%   the MEaSUREs grounding line and the ApRES sites:
%
%     (a) local E* from the patch fits (scripts/figures/elasticity_map.m,
%         saved as elasticity_patches.mat), as the log-ratio to the pooled
%         line modulus: red softer, blue stiffer. Each patch is washed
%         toward neutral by how far it sits from the mean in units of its
%         own half-interval (full colour at 2), so a patch the data cannot
%         tell from uniform reads as neutral; a patch whose interval does
%         not close is drawn grey.
%     (b) the tidal deformation response of the column: the in-phase
%         response of the coherent stack (a_q, tidal_stack_nozc.mat) at
%         opts.depth below the ~5 m phase reference, mm of column change
%         per metre of tide, full colour at 2 pass-jackknife sigma.
%
%   WHY RIBBONS. Each line is drawn as a ribbon of its own blocks, each
%   segment spanning its block, narrower than the 120-140 m between lines,
%   so the four lines never overlap; the previous version drew one
%   marker per 125 m patch at 11 pt, and neighbouring lines piled onto
%   each other.
%
%   opts: .out_dir, .patches (elasticity_patches.mat), .stack
%   (tidal_stack_nozc.mat), .depth (100), .field ('a_q'), .gis_dir, .tag
%   (suffix for the output name).
%   Writes EAGER_2022_elasticity_map_view.png.

if nargin < 1, opts = struct(); end
here = fileparts(mfilename('fullpath'));
addpath(fileparts(fileparts(here))); addpath(here);
def = struct('out_dir', vdef.figureDir(), 'patches', 'elasticity_patches.mat', 'stack', 'tidal_stack_nozc.mat', ...
  'depth', 100, 'field', 'a_q', 'gis_dir', '/kucresis/scratch/hoffmana_sta/vvel/gis', 'tag', '');
fn = fieldnames(def);
for i = 1:numel(fn), if ~isfield(opts, fn{i}) || (isempty(opts.(fn{i})) && ~ischar(def.(fn{i}))), opts.(fn{i}) = def.(fn{i}); end, end
S = load(fullfile(opts.out_dir, opts.patches)); P = S.P;
T = load(fullfile(opts.out_dir, opts.stack)); OUT = T.OUT;
ps = projcrs(3031);

PAL.ink = [0 0 0]; PAL.soft = [0.45 0.45 0.45]; PAL.case = [0.30 0.30 0.30];
PAL.neg = [0.698 0.094 0.169]; PAL.mid = [0.941 0.937 0.925]; PAL.pos = [0.165 0.471 0.839];
ndiv = 256; half = ndiv/2;
dmap = [interp1([0 1], [PAL.neg; PAL.mid], linspace(0, 1, half)); interp1([0 1], [PAL.mid; PAL.pos], linspace(0, 1, ndiv - half))];
Eref = mean([P.glob]); CLIME = 0.5; CLIMR = 4; NSIG = 2; LW = 4.0;

% the common extent: every track plus a margin, in km
X = []; Yv = [];
for k = 1:numel(OUT), [x, y] = ps_km(ps, OUT(k).lon, OUT(k).lat); X = [X; x(:)]; Yv = [Yv; y(:)]; end %#ok<AGROW>
AP = read_apres_xy(fullfile(fileparts(fileparts(here)), 'data', 'gis', 'eastwind_2022_2023_apres_xy.txt'));
xl = [min(X) max(X)] + [-0.45 0.45]; yl = [min(Yv) max(Yv)] + [-0.35 0.35];
if ~isempty(AP)
  % sites on or beside the survey only: one further off would stretch the
  % frame and leave the panels mostly empty
  inr = [AP.x]/1e3 > xl(1) & [AP.x]/1e3 < xl(2) & [AP.y]/1e3 > yl(1) - 0.2 & [AP.y]/1e3 < yl(2) + 0.2;
  AP = AP(inr);
  if ~isempty(AP), yl = [min([yl(1), [AP.y]/1e3 - 0.15]), max([yl(2), [AP.y]/1e3 + 0.15])]; end
end

% panel geometry from the true aspect, in mm
W = 170; ML = 24; GAP = 6; MR = 6; MB = 36; MT = 9;
aw = (W - ML - MR - GAP)/2; ah = aw*diff(yl)/diff(xl); H = MT + ah + MB;
[h, GRL] = grl_figure(W, H); set(0, 'CurrentFigure', h);
nx = @(mm) mm/W; ny = @(mm) mm/H;
titles = {'(a)', '(b)'};
AX = gobjects(1, 2);
for p = 1:2
  ax = axes('parent', h, 'Position', [nx(ML + (p-1)*(aw + GAP)) ny(MB) nx(aw) ny(ah)]); hold(ax, 'on'); AX(p) = ax;
  xlim(ax, xl); ylim(ax, yl); daspect(ax, [1 1 1]);
  rema_underlay(ax, fullfile(opts.gis_dir, 'rema', '17_33_10m_v2.0_browse.tif'));
  overlay_gl(ax, opts.gis_dir);
  if p == 1
    for k = 1:numel(P)
      [x, y] = ps_km(ps, P(k).lon, P(k).lat); [x, y, o] = ordered(x, y, P(k).xc);
      E = P(k).E(o); lo = P(k).lo(o); hi = P(k).hi(o);
      v = log10(E/Eref); s = log10(hi./lo)/2;                          % decades
      [sx, sy] = block_segments(x, y);
      plot(ax, sx, sy, '-', 'Color', PAL.case, 'LineWidth', LW + 1.0);
      bad = ~(isfinite(lo) & isfinite(hi));
      v(bad) = 0; s(bad) = Inf;                                        % unresolved: drawn, not valued
      [vv, ss] = block_values(v, s);
      ribbon_line(ax, sx, sy, vv, ss, dmap, CLIME, NSIG, PAL.mid, LW);
      [gx, gy] = block_segments(x, y); m = repmat(bad(:).', 3, 1); m = m(:);
      plot(ax, gx(m), gy(m), '-', 'Color', [0.62 0.62 0.62], 'LineWidth', LW);
    end
  else
    for k = 1:numel(OUT)
      O = OUT(k); [~, iz] = min(abs(O.zsel - opts.depth));
      [x, y] = ps_km(ps, O.lon, O.lat); [x, y, o] = ordered(x, y, O.x_sea);
      v = 1e3*O.(opts.field)(iz, o).'; s = 1e3*O.([opts.field '_sd'])(iz, o).';
      [sx, sy] = block_segments(x, y);
      plot(ax, sx, sy, '-', 'Color', PAL.case, 'LineWidth', LW + 1.0);
      [vv, ss] = block_values(v, s);
      ribbon_line(ax, sx, sy, vv, ss, dmap, CLIMR, NSIG, PAL.mid, LW);
    end
  end
  for q = 1:numel(AP)
    plot(ax, AP(q).x/1e3, AP(q).y/1e3, '^', 'MarkerSize', 8, 'MarkerFaceColor', 'w', ...
      'MarkerEdgeColor', PAL.ink, 'LineWidth', 1.0);
  end
  west_site_labels(ax, AP, min(X) - 0.12, PAL.ink, 10);   % clear of the ribbons
  % ticks on the left and bottom only: a boxed axis puts tick marks across
  % the top, into the panel title
  set(ax, 'FontSize', 10, 'TickDir', 'out', 'Box', 'off', 'Layer', 'top', 'XColor', PAL.ink, 'YColor', PAL.ink);
  xlabel(ax, 'Easting (km)', 'FontSize', 11);
  if p == 1, ylabel(ax, 'Northing (km)', 'FontSize', 11); else, set(ax, 'YTickLabel', []); end
  title(ax, titles{p}, 'FontWeight', 'normal', 'FontSize', 11, 'HorizontalAlignment', 'left', 'Units', 'normalized', ...
    'Position', [0 1.005 0]);
  colormap(ax, dmap);
  cbp = [nx(ML + (p-1)*(aw + GAP) + 0.1*aw) ny(15) nx(0.8*aw) ny(2.6)];
  if p == 1
    clim(ax, [-CLIME CLIME]);
    cb = colorbar(ax, 'southoutside'); set(cb, 'Position', cbp);
    cand = [1 2 3 5 10]; tv = cand(abs(log10(cand/(Eref/1e9))) <= CLIME*0.999);
    set(cb, 'Ticks', log10(tv/(Eref/1e9)), 'TickLabels', arrayfun(@(v) sprintf('%.3g', v), tv, 'uni', 0));
    cb.Label.String = 'Local E* (GPa)';
  else
    clim(ax, [-CLIMR CLIMR]);
    cb = colorbar(ax, 'southoutside'); set(cb, 'Position', cbp);
    cb.Label.String = 'Tidal response (mm/m)';
  end
  set(cb, 'FontSize', 10, 'TickDirection', 'out'); cb.Label.FontSize = 11;
  set(ax, 'Position', [nx(ML + (p-1)*(aw + GAP)) ny(MB) nx(aw) ny(ah)]);
  if p == 2, set(ax, 'YTickLabel', []); end                           % the shared frame is labelled once
end
out_fn = fullfile(opts.out_dir, sprintf('EAGER_2022_elasticity_map_view%s.png', opts.tag));
print(h, out_fn, '-dpng', sprintf('-r%d', GRL.dpi)); close(h);
fprintf('Wrote %s\n', out_fn);
end

function [x, y, o] = ordered(x, y, key)
[~, o] = sort(key(:)); x = x(o); y = y(o);
end
