function export_block_profiles(opts)
%EXPORT_BLOCK_PROFILES Radar tidal response and secular rate per block and depth, with positions.
%
%   The radar half of scripts/figures/line_profiles.py, as a committed CSV,
%   because the ApRES side of that figure is local-only Python while the
%   stack is a MATLAB product:
%
%     data/EAGER_2022_radar_block_profiles.csv
%       line, lat, lon, depth_m, a_t, a_t_sd, v_t, v_edge - every block of
%       every line of the coherent tidal stack, at every depth: the tidal
%       response a_t (mm per metre of tide) and the secular rate v_t fitted
%       with it (mm/day), both relative to the stack's phase reference, and
%       v_edge, the edge of the stack's rate grid (mm/day): a v_t at the
%       edge is a bound, not a measurement. Stacks saved before the grid
%       was recorded used -6..6. The stack saves no error for v_t.
%       Positions are the block centres; the figure places them on each
%       radargram's own along-track axis.
%
%   opts (all optional): .stack (tidal_stack_nozc.mat), .out_dir (data/).

if nargin < 1, opts = struct(); end
here = fileparts(mfilename('fullpath')); root = fileparts(fileparts(here));
addpath(root);
def = struct('stack', 'tidal_stack_nozc.mat', 'out_dir', fullfile(root, 'data'));
fn = fieldnames(def);
for i = 1:numel(fn), if ~isfield(opts, fn{i}) || isempty(opts.(fn{i})), opts.(fn{i}) = def.(fn{i}); end, end

S = load(vdef.figureDir(opts.stack)); OUT = S.OUT;
B = {};
for k = 1:numel(OUT)
  O = OUT(k); ln = strrep(O.name, 'EAGER_2022_', '');
  z = O.zsel(:);
  if isfield(O, 'vgrid') && ~isempty(O.vgrid), ve = 1e3*max(abs(O.vgrid)); else, ve = 6; end
  for b = 1:numel(O.lat)
    for iz = 1:numel(z)
      B(end+1, :) = {ln, O.lat(b), O.lon(b), z(iz), 1e3*O.a_t(iz, b), 1e3*O.a_t_sd(iz, b), ...
        1e3*O.v_t(iz, b), ve}; %#ok<AGROW>
    end
  end
end
T = cell2table(B, 'VariableNames', {'line', 'lat', 'lon', 'depth_m', 'a_t', 'a_t_sd', 'v_t', 'v_edge'});
f1 = fullfile(opts.out_dir, 'EAGER_2022_radar_block_profiles.csv');
writetable(T, f1);
fprintf('Wrote %s (%d rows)\n', f1, height(T));
end
