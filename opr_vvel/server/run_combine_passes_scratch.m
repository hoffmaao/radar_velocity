%RUN_COMBINE_PASSES_SCRATCH Build one transect section's combine_passes input.
%   Runs the CReSIS multipass.combine_passes over one section of the
%   camp-to-McMurdo transect (transect_lines.m), writing <section>.mat to
%   the scratch season tree that run_multipass_scratch.m then builds the
%   product in. combine_passes is a SCRIPT that consumes param /
%   param_override from the calling workspace, so run ONE section per
%   MATLAB session:
%
%     /opt/sw/matlab/2024b/bin/matlab -batch \
%       "section='EW_MCM_S1'; run('<code>/opr_vvel/server/run_combine_passes_scratch.m')"
%
%   run_transect_nozc.sh does every section, then its three multipass
%   stages.
%
%   CHECKED HERE, NOT LEFT TO THE PRODUCT: every input must yield exactly
%   one pass, in input order, so that pass k IS trip k and the registry's
%   main-pass index means what it says. A frame set that passes the
%   endpoints twice, or a segment that misses one, would silently shift
%   every later index - the 2025 flowline builds lost four of seven trips
%   that way without an error. Each pass's day_seg and direction are
%   printed for the log.
%
%   Rerun-safe: exits early if the output exists; define force_rerun=true
%   to overwrite.
%
%   See also transect_lines, run_multipass_scratch.

global gRadar;

if ~exist('section','var')
  error('Define section before running, e.g. matlab -batch "section=''EW_MCM_S1''; run(''...'')"');
end
section = char(section);
if ~exist('force_rerun','var'), force_rerun = false; end

scratch_dir = '/kucresis/scratch/hoffmana_sta/vvel/2023_Antarctica_Ground/CSARP_multipass_nozc';
if ~exist(scratch_dir,'dir'), mkdir(scratch_dir); end
out_fn = fullfile(scratch_dir, [section '.mat']);
if exist(out_fn,'file') && ~force_rerun
  fprintf('[SKIP] %s exists; define force_rerun=true to overwrite\n', out_fn);
  return;
end

addpath(fileparts(mfilename('fullpath')));
TL = transect_lines(section);

param_override = [];
param = [];
param.combine_passes.input_type = 'sar';
param.combine_passes.pass_name = TL.name;
param.combine_passes.passes = TL.passes;
param.combine_passes.master_pass_idx = TL.master_pass_idx;
param.combine_passes.start = TL.start;
param.combine_passes.stop = TL.stop;
param.combine_passes.dist_min = TL.dist_min;
param.combine_passes.out_path = scratch_dir;   % absolute: opr_filename_out uses it as is
param.day_seg = TL.passes(TL.master_pass_idx).day_seg;
param_override = gRadar;

multipass.combine_passes;

%% One pass per input, in input order
S = load(out_fn, 'pass');
got = arrayfun(@(p) p.param_sar.day_seg, S.pass, 'UniformOutput', false);
want = {TL.passes.day_seg};
for k = 1:numel(S.pass)
  fprintf('  pass %d  %s  frm %s  dir %+d  %s  %d lines\n', k, got{k}, ...
    mat2str(unique(S.pass(k).frm)), S.pass(k).direction, ...
    datestr(epoch_to_datenum(S.pass(k).gps_time(1)), 'yyyy-mm-dd HH:MM'), numel(S.pass(k).gps_time));
end
frm_ok = numel(S.pass) == numel(want) && ...
  all(arrayfun(@(k) all(ismember(unique(S.pass(k).frm), TL.passes(k).frms)), 1:numel(want)));
if numel(S.pass) ~= numel(want) || ~isequal(got, want) || ~frm_ok
  error('combine:passes', ['%s: expected one pass per input (%s), got %d (%s). ' ...
    'Fix the frame sets or endpoints in transect_lines.m.'], ...
    section, strjoin(want, ' '), numel(S.pass), strjoin(got, ' '));
end
fprintf('%s: %d passes, one per trip (%s)\n', section, numel(S.pass), strjoin(TL.trip, ', '));
