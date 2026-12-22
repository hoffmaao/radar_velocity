% Export every gate-passing pair of the surface-coupled network as dh(z) per
% block on a common depth grid, with the pass indices, for the HMC.
code = '/kucresis/scratch/hoffmana_sta/vvel/code_ls_review';
addpath(code); addpath(fullfile(code, 'scripts', 'diagnostics')); addpath(fullfile(code, 'opr_vvel'));
PD = vdef.productDirs(); zg = (10:5:300).';
P = struct('name', {}, 'zg', {}, 'Y', {}, 'pairs', {}, 'along', {}, 'tmid', {}, 'tide', {}, 'pass_ok', {});
for pn = vdef.surveyLines()
  param = vvel_defaults(struct('vvel', struct('pass_name', pn{1}))); o = param.vvel;
  [tide, pass_ok, info] = pass_tide(pn{1}, PD.mp_dir);
  f = dir(fullfile(PD.net_dir, [pn{1} '_vvel_*.mat']));
  f = f(~cellfun('isempty', regexp({f.name}, '_vvel_\d+_\d+\.mat$', 'once')));
  Y = []; pr = []; along = [];
  for q = 1:numel(f)
    ws = warning('off', 'MATLAB:load:variableNotFound');
    r = load(fullfile(PD.net_dir, f(q).name), 'dh_blk', 'depth_blk', 'pass_idx_ref', 'pass_idx_sec', ...
      'coalign_applied', 'aligned', 'baseline_y', 'Along_track');
    warning(ws);
    if ~vdef.pairAligned(r) || max(abs(r.baseline_y)) > o.max_baseline, continue; end
    if ~pass_ok(r.pass_idx_ref) || ~pass_ok(r.pass_idx_sec), continue; end
    nb = size(r.dh_blk, 2); yy = nan(numel(zg), nb);
    for b = 1:nb
      d = r.depth_blk(:, b); v = r.dh_blk(:, b); g = isfinite(d) & isfinite(v);
      if nnz(g) < 10 || range(d(g)) < 50, continue; end
      [du, iu] = unique(d(g)); vg = v(g);
      yy(:, b) = interp1(du, vg(iu), zg, 'linear', NaN);
    end
    if isempty(along), along = r.Along_track(:); end
    Y = cat(3, Y, yy); pr(end+1, :) = [r.pass_idx_ref r.pass_idx_sec]; %#ok<AGROW>
  end
  P(end+1) = struct('name', pn{1}, 'zg', zg, 'Y', Y, 'pairs', pr, 'along', along, 'tmid', info.tmid, ...
    'tide', tide, 'pass_ok', pass_ok); %#ok<AGROW>
  fprintf('%s: %d pairs, %d blocks\n', pn{1}, size(pr, 1), size(Y, 2));
end
save('/kucresis/scratch/hoffmana_sta/vvel/ls_review/pairs_nozc.mat', 'P', '-v7.3');
fprintf('saved\n');
