function west_site_labels(ax, AP, xw, ink, fs)
%WEST_SITE_LABELS Site names in a column west of the survey, joined to their markers.
%   The ApRES sites sit among the survey lines, so a label beside its
%   marker lands on a track or a ribbon. Here every name is right-aligned
%   at x = xw (km, west of the westernmost line), at the site's own
%   northing but pushed apart to a fixed minimum spacing (GA04 and GA05
%   are ~0.1 km apart), and joined to its marker by a hairline.
%   AP: struct array with .x, .y [m] and .name (read_apres_xy).
if isempty(AP), return; end
if nargin < 5 || isempty(fs), fs = 10; end
yl = ylim(ax); sep = 0.04*diff(yl);
[~, ord] = sort([AP.y], 'descend'); ylab = nan(1, numel(AP)); prev = inf;
for q = ord(:).'
  ylab(q) = min(AP(q).y/1e3, prev - sep); prev = ylab(q);
end
for q = 1:numel(AP)
  plot(ax, [AP(q).x/1e3 - 0.04 xw + 0.03], [AP(q).y/1e3 ylab(q)], '-', 'Color', ink, 'LineWidth', 0.6);
  text(ax, xw, ylab(q), AP(q).name, 'FontSize', fs, 'Color', ink, 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'middle');
end
end
