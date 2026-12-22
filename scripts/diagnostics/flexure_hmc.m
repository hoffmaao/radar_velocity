function R = flexure_hmc(line_name, data_mode, opts)
%FLEXURE_HMC Effective modulus and Poisson coupling of the shelf, sampled
%   with HMC from the GPS heights and the radar column jointly.
%
%   R = flexure_hmc(line_name, data_mode, opts) samples one line's
%   posterior for an elastic beam (vdef.beamFlexure on the tracked-bed
%   thickness) driven by the CATS2008 tide, from:
%
%     GPS    every pass's block-mean platform height
%              Z(b,k) = c_b + A * w_b(E', x0) * T_k + u_k + e
%            u_k is a per-pass height offset shared by every block of the
%            pass: the error the 2 Sep audit found dominates E* (a uniform
%            8-10 cm per pass), here a parameter instead of a bias.
%     radar  every gate-passing pair's column change at every depth from
%            70 m to 15 m above the base (CSARP_vvel_net_nozc, surface-
%            coupled build, phase reference ~5 m below the surface)
%              y(z,b,p) = A*kappa*L(z,b)*w''_b(E', x0)*dT_p      bending
%                         + C*dT_p                              shallow-firn term
%                         + (v_b + v'_b*zeta)*dt_p             secular trend
%                         + q_{s(p),b}(z) - q_{r(p),b}(z)      per-pass terms
%                         + e
%            L(z,b) = z_n(z - 5) - (z^2 - 25)/2 with z_n = h_b/2, the
%            bending lever integrated from the phase reference; kappa =
%            nu/(1 - nu), the plane-strain coupling of vertical to bending
%            strain; C the line-uniform response the 5 m reference carries
%            (depth-constant below ~40 m, scripts/figures/tidal_stack_depth);
%            q per pass, per block, linear in depth: a pass's own error enters
%            every pair it is in, which is the correlation the delete-one-pass
%            jackknife exists for, here modelled directly.
%     ApRES  (opts.apres, or data_mode 'apres') every pair of every ApRES
%            site within opts.apres_maxdist of the line's track
%            (figs/apres_pairs.mat, scripts/diagnostics/export_apres_pairs.py),
%            the column change relative to the surface on the radar's true
%            depth axis:
%              y(z,p) = A*kappa*(z_n*z - z^2/2)*w''(x_s)*dT_p
%                       + (a_s + b_s*zeta)*dt_p + e,   sd = s_s * fine_dhe
%            w'' at the SITE's own along-track position (a point, not a
%            block), the site's own CATS2008 tide difference, a trend per
%            site, and the archive's per-depth errors scaled by a fitted s_s.
%
%   E' = E/(1 - nu^2) is what flexure measures (the rigidity is E' h^3/12);
%   R reports E' and E = E'(1 - nu^2) at the sampled nu.
%
%   data_mode  'joint' - both datasets, nu free (uniform on 0..0.5)
%              'gps'   - heights only; nu does not enter
%              'apres' - ApRES only; A and nu fixed as for 'radar'
%              'radar' - radar only; A fixed at opts.A_fixed (1: the
%                        floating shelf follows the tide) and nu fixed at
%                        opts.nu_fixed (the radar alone cannot separate the
%                        amplitude, the coupling and the curvature scale)
%
%   opts: .pairs_file (figs/pairs_nozc.mat, scripts/diagnostics/
%   export_pairs.m), .fit_file (figs/flexure_fit_cats.mat: heights, tide,
%   thickness, frame), .nu_fixed (0.3), .A_fixed (1), .n_draw (1500),
%   .n_burn (800), .n_steps (60), .n_chain (4), .seed, .synth (struct with
%   E, nu, x0, A, C - replaces the data with a simulation on the REAL pass,
%   pair and block structure and noise level, to test recovery).
%
%   THE GATE. Four chains from dispersed starts, R-hat and ESS per
%   parameter, and a step-size halving check (MATLAB's sampler reports no
%   divergences). R.gate_pass is false unless worst R-hat <= 1.01, min ESS
%   >= 100 and the halving shift < 0.5 sd. Do not interpret a run that
%   fails it (see the 9-10 Sep record: multimodal chains reporting
%   confident, contradictory answers).
%
%   Needs the Statistics and Machine Learning Toolbox (hmcSampler).

if nargin < 3, opts = struct(); end
here = fileparts(mfilename('fullpath')); addpath(fileparts(fileparts(here)));
def = struct('pairs_file', vdef.figureDir('pairs_nozc.mat'), 'fit_file', vdef.figureDir('flexure_fit_cats.mat'), ...
  'nu_fixed', 0.3, 'A_fixed', 1, 'n_draw', 1500, 'n_burn', 800, 'n_steps', 60, 'n_chain', 4, 'seed', 11, ...
  'synth', [], 'zmin', 70, 'dz', 10, 'base_margin', 15, 'block', 200, ...
  'apres', false, 'apres_file', vdef.figureDir('apres_pairs.mat'), 'apres_maxdist', 300);
fn = fieldnames(def);
for i = 1:numel(fn), if ~isfield(opts, fn{i}) || (isempty(opts.(fn{i})) && ~isstruct(def.(fn{i}))), opts.(fn{i}) = def.(fn{i}); end, end
rng(opts.seed);
use_g = any(strcmp(data_mode, {'joint', 'gps'})); use_r = any(strcmp(data_mode, {'joint', 'radar'}));
use_a = opts.apres || strcmp(data_mode, 'apres');
nu_free = strcmp(data_mode, 'joint'); A_free = use_g;

%% ---- data
S = load(opts.pairs_file); P = S.P(strcmp({S.P.name}, line_name));
F = load(opts.fit_file); F = F.(char(fieldnames(F)));
li = find(strcmp({F.lines.name}, line_name)); Ln = F.lines(li); Rf = F.fits{1, li};
nb = size(P.Y, 2); bcol = arrayfun(@(b) (b-1)*opts.block + (1:opts.block), 1:nb, 'uni', 0);
xb = cellfun(@(c) mean(Ln.along_full(c(c <= numel(Ln.along_full))), 'omitnan'), bcol).';
x_sea = Ln.x_flip_sign*(xb - Ln.x_flip_ref);                        % m, seaward
hb = interp1(Rf.h_spec(:,1), Rf.h_spec(:,2), x_sea, 'linear', 'extrap');
hb = min(max(hb, min(Rf.h_spec(:,2))), max(Rf.h_spec(:,2)));       % held, not extrapolated
zn = hb/2;
% passes used: gated by the tide regressor (pass_tide) on both datasets
kp = find(Ln.pass_ok & isfinite(Ln.tide)); np = numel(kp); kmap = zeros(1, numel(Ln.tide)); kmap(kp) = 1:np;
T = Ln.tide(kp); T = T(:); tm = Ln.tmid(kp); tm = tm(:);

% GPS: block-mean heights, centred per block (c_b absorbs the mean)
Zb = nan(nb, np);
for b = 1:nb
  c = bcol{b}; c = c(c <= size(Ln.Z, 1)); Zb(b, :) = mean(Ln.Z(c, kp), 1, 'omitnan');
end
Zb = Zb - mean(Zb, 2, 'omitnan');
[gb, gk] = ndgrid(1:nb, 1:np); okg = isfinite(Zb);
G = struct('y', Zb(okg), 'b', gb(okg), 'k', gk(okg));

% radar: depths from zmin to base - margin, every dz
zi = find(P.zg >= opts.zmin & mod(P.zg - opts.zmin, opts.dz) == 0);
pr = P.pairs; okp = kmap(pr(:,1)) > 0 & kmap(pr(:,2)) > 0; pr = pr(okp, :); Y = P.Y(:, :, okp);
r_k = kmap(pr(:,1)); s_k = kmap(pr(:,2)); r_k = r_k(:); s_k = s_k(:);
dT = T(s_k) - T(r_k); dt = (tm(s_k) - tm(r_k))/86400;
[zz, bb, pp] = ndgrid(zi, 1:nb, 1:size(pr,1));
y = Y(sub2ind(size(Y), zz(:), bb(:), pp(:)))*1e3;                    % mm
z = P.zg(zz(:)); bi = bb(:); pi_ = pp(:);
okr = isfinite(y) & z <= hb(bi) - opts.base_margin;
Rr = struct('y', y(okr), 'z', z(okr), 'b', bi(okr), 'p', pi_(okr));
Rr.L = zn(Rr.b).*(Rr.z - 5) - (Rr.z.^2 - 25)/2;                      % m^2
Rr.zeta = (Rr.z - 150)/100; Rr.dT = dT(Rr.p); Rr.dt = dt(Rr.p); Rr.rk = r_k(Rr.p); Rr.sk = s_k(Rr.p);
fprintf('%s [%s]: %d GPS obs (%d passes x %d blocks), %d radar obs (%d pairs, %d depths)\n', line_name, data_mode, ...
  numel(G.y), np, nb, numel(Rr.y), size(pr,1), numel(zi));

% ApRES: sites near this line's track, on the line's seaward axis
Ap = struct('y', zeros(0,1), 'e', zeros(0,1), 'L', zeros(0,1), 'zeta', zeros(0,1), 'dT', zeros(0,1), ...
  'dt', zeros(0,1), 's', zeros(0,1)); xs_ap = zeros(0,1);
if use_a
  SA = load(opts.apres_file); SA = SA.A; ps_ = projcrs(3031);
  [tx, ty] = projfwd(ps_, Ln.lat_full(:), Ln.lon_full(:));
  for nm = fieldnames(SA).'
    s_ = SA.(nm{1}); [dmin, im] = min(hypot(tx - s_.x, ty - s_.y));
    if dmin > opts.apres_maxdist, continue; end
    xs = Ln.x_flip_sign*(Ln.along_full(im) - Ln.x_flip_ref);
    hs = interp1(Rf.h_spec(:,1), Rf.h_spec(:,2), xs, 'linear', 'extrap');
    hs = min(max(hs, min(Rf.h_spec(:,2))), max(Rf.h_spec(:,2)));
    z_ = s_.z(:).'; ok = isfinite(s_.DH) & isfinite(s_.DHE) & s_.DHE > 0 & z_ <= hs - opts.base_margin;
    [pp_, zz_] = find(ok); k = numel(xs_ap) + 1;
    Ap.y = [Ap.y; 1e3*s_.DH(ok)]; Ap.e = [Ap.e; 1e3*s_.DHE(ok)];
    zv = z_(zz_).'; Ap.L = [Ap.L; (hs/2)*zv - zv.^2/2]; Ap.zeta = [Ap.zeta; (zv - 150)/100];
    dTs = s_.dT(:); dts = s_.dt(:);
    Ap.dT = [Ap.dT; dTs(pp_)]; Ap.dt = [Ap.dt; dts(pp_)]; Ap.s = [Ap.s; k*ones(numel(pp_), 1)];
    xs_ap(k, 1) = xs;
    fprintf('  ApRES %s: %.0f m from the track, x_sea %.2f km, %d pairs, %d obs\n', nm{1}, dmin, xs/1e3, ...
      size(s_.DH, 1), numel(pp_));
  end
  use_a = ~isempty(xs_ap);
end
na = numel(xs_ap);

%% ---- the beam, as a smooth surrogate in (log10 E', x0)
lEg = linspace(-0.7, 1.5, 45); x0g = (-3000:100:800);
x0g = x0g(x0g < min(x_sea) + 600);                                  % clamp landward of the first blocks
% the blocks (500 m means) and the ApRES sites (points) in one table
[Wg, W2g] = beam_table(lEg, x0g, [x_sea; xs_ap], Rf.h_spec, [opts.block*2.5*ones(nb,1); zeros(na,1)]);
Wi = cell(nb + na, 1); W2i = cell(nb + na, 1);
for b = 1:nb + na
  Wi{b} = griddedInterpolant({lEg, x0g}, squeeze(Wg(b,:,:)), 'spline');
  W2i{b} = griddedInterpolant({lEg, x0g}, squeeze(W2g(b,:,:)), 'spline');
end

%% ---- synthetic data on the real structure
if isstruct(opts.synth) && ~isempty(fieldnames(opts.synth))
  sy = opts.synth; th_t = [log10(sy.E/1e9); sy.x0];
  [w_t, w2_t] = beam_eval(Wi, W2i, th_t(1), th_t(2));
  kap = sy.nu/(1 - sy.nu);
  u_t = 0.08*randn(np, 1); sg = 0.03;
  G.y = sy.A*w_t(G.b).*T(G.k) + u_t(G.k) + sg*randn(size(G.y));
  q0 = 1.0*randn(np, nb); q1 = 0.5*randn(np, nb); vb = 0.8*randn(nb, 2); sr = 2.0;
  Rr.y = 1e3*sy.A*kap*Rr.L.*w2_t(Rr.b).*Rr.dT + sy.C*Rr.dT + (vb(Rr.b,1) + vb(Rr.b,2).*Rr.zeta).*Rr.dt + ...
    q0(sub2ind([np nb], Rr.sk, Rr.b)) - q0(sub2ind([np nb], Rr.rk, Rr.b)) + ...
    (q1(sub2ind([np nb], Rr.sk, Rr.b)) - q1(sub2ind([np nb], Rr.rk, Rr.b))).*Rr.zeta + sr*randn(size(Rr.y));
  if use_a
    va = 0.5*randn(na, 2);
    Ap.y = 1e3*sy.A*kap*Ap.L.*w2_t(nb + Ap.s).*Ap.dT + (va(Ap.s,1) + va(Ap.s,2).*Ap.zeta).*Ap.dt + 100*Ap.e.*randn(size(Ap.y));
  end
  fprintf('  synth: E''=%.2f GPa, nu=%.2f, x0=%.0f m, A=%.2f, C=%.1f mm/m\n', sy.E/1e9, sy.nu, sy.x0, sy.A, sy.C);
end

%% ---- parameter layout
% [lE x0n A s C | ug(np) lsg lsu | v0(nb) v1(nb) q0(np*nb) q1(np*nb) lsq0 lsq1 lsr(nb)]
names = {'lE', 1; 'x0', 1; 'A', 1; 's', 1; 'C', 1; 'ug', np; 'lsg', 1; 'lsu', 1; 'v0', nb; 'v1', nb; ...
  'q0', np*nb; 'q1', np*nb; 'lsq0', 1; 'lsq1', 1; 'lsr', nb; 'aa', max(na, 1); 'ab', max(na, 1); 'lsa', max(na, 1)};
I = struct(); n = 0;
for j = 1:size(names, 1), I.(names{j,1}) = n + (1:names{j,2}); n = n + names{j,2}; end
% E' and the clamp are sampled through a logistic map onto the surrogate's
% own grid: a chain must never leave the table, where the spline only
% extrapolates (the first runs had single chains stranded at 10^3-10^4 GPa
% and at 0.02 GPa, every one outside the 0.2-31 GPa grid)
M = struct('lEb', [lEg(1) + 0.02, lEg(end) - 0.02], 'x0b', [x0g(1) + 50, x0g(end) - 50]/1e3, ...
  'use_g', use_g, 'use_r', use_r, 'nu_free', nu_free, 'A_free', A_free, 'nu_fixed', opts.nu_fixed, ...
  'A_fixed', opts.A_fixed, 'np', np, 'nb', nb, 'T', T(:), 'use_a', use_a, 'na', na);
lp = @(th) logpost(th, I, M, G, Rr, Wi, W2i, Ap);
th0 = zeros(n, 1); th0(I.lE) = to_free(log10(3.5), M.lEb); th0(I.x0) = to_free(-0.5, M.x0b); th0(I.A) = 1; th0(I.lsg) = log(0.05);
th0(I.lsu) = log(0.08); th0(I.lsq0) = log(1); th0(I.lsq1) = log(0.5); th0(I.lsr) = log(2); th0(I.lsa) = log(100);
% gradient check against central differences at a perturbed point
thc = th0 + 0.05*randn(n, 1); [l0, g0] = lp(thc); chk = [I.lE I.x0 I.A I.s I.C I.ug(1) I.lsg I.v1(1) I.q0(3) I.lsq0 I.lsr(1) I.aa(1) I.ab(1) I.lsa(1)];
gnum = arrayfun(@(j) (lp(thc + 1e-6*((1:n).' == j)) - lp(thc - 1e-6*((1:n).' == j)))/2e-6, chk);
rel = abs(g0(chk).' - gnum)./max(abs(gnum), 1);
fprintf('  logp %.1f; gradient check worst rel err %.1e\n', l0, max(rel));
assert(max(rel) < 1e-3, 'flexure_hmc: analytic and numerical gradients disagree (%.1e)', max(rel));

%% ---- sample
smp = hmcSampler(lp, th0, 'NumSteps', opts.n_steps, 'CheckGradient', false);
smp = tuneSampler(smp, 'NumStepSizeTuningIterations', 150, 'VerbosityLevel', 0);
chains = cell(1, opts.n_chain);
for c = 1:opts.n_chain
  st = th0; st(I.lE) = to_free(log10(3.5) + 0.3*randn, M.lEb); st(I.x0) = to_free(-0.5 + 0.4*randn, M.x0b); st(I.A) = 1 + 0.1*randn;
  st(I.s) = randn; st(I.C) = 2*randn; st([I.ug I.v0 I.v1 I.q0 I.q1]) = 0.3*randn(numel([I.ug I.v0 I.v1 I.q0 I.q1]), 1);
  chains{c} = drawSamples(smp, 'Burnin', opts.n_burn, 'NumSamples', opts.n_draw, 'StartPoint', st, 'VerbosityLevel', 0);
end
D2 = diagnostics(smp, chains);
act = true(n, 1);
if ~use_g, act([I.ug I.lsg I.lsu]) = false; end
if ~use_r, act([I.C I.v0 I.v1 I.q0 I.q1 I.lsq0 I.lsq1 I.lsr]) = false; end
if ~use_a, act([I.aa I.ab I.lsa]) = false; end
if ~nu_free, act(I.s) = false; end
if ~A_free, act(I.A) = false; end
rh = max(D2.RHat(act)); es = min(D2.ESS(act));
allc = vertcat(chains{:});
smp2 = hmcSampler(lp, th0, 'NumSteps', 2*opts.n_steps, 'StepSize', smp.StepSize/2, 'CheckGradient', false);
ch2 = drawSamples(smp2, 'Burnin', opts.n_burn, 'NumSamples', opts.n_draw, 'StartPoint', median(allc).', 'VerbosityLevel', 0);
shift = abs(median(ch2(:, I.lE)) - median(allc(:, I.lE)))/max(std(allc(:, I.lE)), eps);

%% ---- summaries
lEd = from_free(allc(:, I.lE), M.lEb); x0d = from_free(allc(:, I.x0), M.x0b);
Ep = 10.^lEd;                                                         % GPa, E' = E/(1-nu^2)
if nu_free, nu = 0.5./(1 + exp(-allc(:, I.s))); else, nu = repmat(opts.nu_fixed, size(Ep)); end
E = Ep.*(1 - nu.^2);
q = @(v) quantile(v, [0.025 0.16 0.5 0.84 0.975]);
R = struct('name', line_name, 'mode', data_mode, 'Ep_q', q(Ep), 'E_q', q(E), 'nu_q', q(nu), ...
  'x0_q', q(x0d), 'A_q', q(allc(:, I.A)), 'C_q', q(allc(:, I.C)), 'rhat', rh, 'ess', es, ...
  'halving', shift, 'gate_pass', rh <= 1.01 && es >= 100 && shift < 0.5, 'draws', allc, 'index', I, ...
  'x_sea', x_sea, 'h', hb, 'n_gps', numel(G.y), 'n_radar', numel(Rr.y), 'synth', opts.synth);
R.chain_med_lE = cellfun(@(c) median(from_free(c(:, I.lE), M.lEb)), chains);
fprintf('  E'' %.2f [%.2f, %.2f] GPa | E %.2f [%.2f, %.2f] | nu %.2f [%.2f, %.2f] | x0 %.2f km | A %.2f | C %+.1f mm/m\n', ...
  R.Ep_q([3 1 5]), R.E_q([3 1 5]), R.nu_q([3 1 5]), R.x0_q(3), R.A_q(3), R.C_q(3));
fprintf('  chain medians E'': %s GPa\n', sprintf('%.2f ', 10.^R.chain_med_lE));
fprintf('  DIAGNOSTICS: worst RHat %.3f, min ESS %.0f, halving shift %.2f sd -> %s\n', rh, es, shift, ...
  ternary(R.gate_pass, 'PASS', '*** FAIL - do not interpret ***'));
end

%% ========================================================================
function [lg, gr] = logpost(th, I, M, G, Rr, Wi, W2i, Ap)
[lE, jE, sE] = from_free(th(I.lE), M.lEb); [x0k, jX, sX] = from_free(th(I.x0), M.x0b);
x0 = x0k*1e3;                                                         % m; x0k in km
gr = zeros(size(th)); lg = 0;
[w, w2, dw, dw2] = beam_eval(Wi, W2i, lE, x0);                        % per block, and d/d(lE, x0 in m)
A = th(I.A); if ~M.A_free, A = M.A_fixed; end
if M.nu_free
  sg = 1/(1 + exp(-th(I.s))); nu = 0.5*sg; dnu = 0.5*sg*(1 - sg);
else
  nu = M.nu_fixed; dnu = 0;
end
kap = nu/(1 - nu); dkap = dnu/(1 - nu)^2;
if M.use_g
  su = exp(th(I.lsu)); sg_ = exp(th(I.lsg)); u = su*th(I.ug);
  mu = A*w(G.b).*M.T(G.k) + u(G.k);
  % c_b, the per-block mean height, is integrated out analytically under a
  % flat prior: the residual is centred per block and the normaliser loses
  % one degree of freedom per block. The centred residual has zero block
  % mean, so its inner product with any derivative equals the inner product
  % with that derivative's centred form - the gradients need no centring.
  r0 = G.y - mu; cb = accumarray(G.b, r0, [M.nb 1])./accumarray(G.b, 1, [M.nb 1]);
  r = (r0 - cb(G.b))/sg_; wr = r/sg_; ndf = numel(r) - M.nb;
  lg = lg - 0.5*sum(r.^2) - ndf*log(sg_);
  if M.A_free, gr(I.A) = gr(I.A) + sum(wr.*w(G.b).*M.T(G.k)); end
  gr(I.lE) = gr(I.lE) + sum(wr.*A.*dw(G.b,1).*M.T(G.k));
  gr(I.x0) = gr(I.x0) + 1e3*sum(wr.*A.*dw(G.b,2).*M.T(G.k));
  gu = accumarray(G.k, wr, [M.np 1]);
  gr(I.ug) = su*gu - th(I.ug);
  gr(I.lsu) = su*sum(th(I.ug).*gu);
  gr(I.lsg) = sum(r.^2) - ndf;
  lg = lg - 0.5*sum(th(I.ug).^2);
end
if M.use_r
  sq0 = exp(th(I.lsq0)); sq1 = exp(th(I.lsq1)); sr = exp(th(I.lsr)); sr = sr(Rr.b);
  Q0 = reshape(sq0*th(I.q0), M.np, M.nb); Q1 = reshape(sq1*th(I.q1), M.np, M.nb);
  is = sub2ind([M.np M.nb], Rr.sk, Rr.b); ir = sub2ind([M.np M.nb], Rr.rk, Rr.b);
  v0 = th(I.v0); v1 = th(I.v1);
  bend = 1e3*Rr.L.*Rr.dT;
  mu = A*kap*bend.*w2(Rr.b) + th(I.C)*Rr.dT + (v0(Rr.b) + v1(Rr.b).*Rr.zeta).*Rr.dt + ...
       Q0(is) - Q0(ir) + (Q1(is) - Q1(ir)).*Rr.zeta;
  r = (Rr.y - mu)./sr; wr = r./sr;
  lg = lg - 0.5*sum(r.^2) - sum(log(sr));
  if M.A_free, gr(I.A) = gr(I.A) + sum(wr.*kap.*bend.*w2(Rr.b)); end
  if M.nu_free, gr(I.s) = gr(I.s) + sum(wr.*A.*bend.*w2(Rr.b))*dkap; end
  gr(I.lE) = gr(I.lE) + sum(wr.*A*kap.*bend.*dw2(Rr.b,1));
  gr(I.x0) = gr(I.x0) + 1e3*sum(wr.*A*kap.*bend.*dw2(Rr.b,2));
  gr(I.C) = gr(I.C) + sum(wr.*Rr.dT);
  gr(I.v0) = accumarray(Rr.b, wr.*Rr.dt, [M.nb 1]);
  gr(I.v1) = accumarray(Rr.b, wr.*Rr.zeta.*Rr.dt, [M.nb 1]);
  g0 = accumarray(is, wr, [M.np*M.nb 1]) - accumarray(ir, wr, [M.np*M.nb 1]);
  g1 = accumarray(is, wr.*Rr.zeta, [M.np*M.nb 1]) - accumarray(ir, wr.*Rr.zeta, [M.np*M.nb 1]);
  gr(I.q0) = sq0*g0; gr(I.q1) = sq1*g1;
  gr(I.lsq0) = sq0*sum(th(I.q0).*g0); gr(I.lsq1) = sq1*sum(th(I.q1).*g1);
  gr(I.lsr) = accumarray(Rr.b, r.^2 - 1, [M.nb 1]);
end
if M.use_a
  sa = exp(th(I.lsa)); sd = sa(Ap.s).*Ap.e;
  bend = 1e3*Ap.L.*Ap.dT; w2s = w2(M.nb + Ap.s);
  mu = A*kap*bend.*w2s + (th(I.aa(Ap.s)) + th(I.ab(Ap.s)).*Ap.zeta).*Ap.dt;
  r = (Ap.y - mu)./sd; wr = r./sd;
  lg = lg - 0.5*sum(r.^2) - sum(log(sd));
  if M.A_free, gr(I.A) = gr(I.A) + sum(wr.*kap.*bend.*w2s); end
  if M.nu_free, gr(I.s) = gr(I.s) + sum(wr.*A.*bend.*w2s)*dkap; end
  gr(I.lE) = gr(I.lE) + sum(wr.*A*kap.*bend.*dw2(M.nb + Ap.s, 1));
  gr(I.x0) = gr(I.x0) + 1e3*sum(wr.*A*kap.*bend.*dw2(M.nb + Ap.s, 2));
  gr(I.aa) = accumarray(Ap.s, wr.*Ap.dt, [M.na 1]);
  gr(I.ab) = accumarray(Ap.s, wr.*Ap.zeta.*Ap.dt, [M.na 1]);
  gr(I.lsa) = accumarray(Ap.s, r.^2 - 1, [M.na 1]);
end
lg = lg - 0.5*sum(th([I.aa I.ab]).^2/100); gr([I.aa I.ab]) = gr([I.aa I.ab]) - th([I.aa I.ab])/100;
% the archive's per-depth errors (fine_dhe, ~1 um per 30-min pair) are
% formal; the pair-to-pair scatter is ~100x larger (0.17 mm median dh),
% so the scale is centred there, wide, rather than at 1
lg = lg - 0.5*sum(((th(I.lsa) - log(100))/1.5).^2); gr(I.lsa) = gr(I.lsa) - (th(I.lsa) - log(100))/2.25;
% priors (and standard normals for parameters a mode does not use, so the
% state vector and the diagnostics keep one shape)
lg = lg - 0.5*((lE - log10(3.5))/0.5)^2;  gr(I.lE) = gr(I.lE) - (lE - log10(3.5))/0.25;
lg = lg - 0.5*((x0k + 0.5)/1)^2;          gr(I.x0) = gr(I.x0) - (x0k + 0.5);
% the logistic maps: chain rule onto the free variables, and their Jacobians
gr(I.lE) = gr(I.lE)*jE + (1 - 2*sE); lg = lg + log(jE);
gr(I.x0) = gr(I.x0)*jX + (1 - 2*sX); lg = lg + log(jX);
lg = lg - 0.5*((th(I.A) - 1)/0.3)^2;            gr(I.A) = gr(I.A) - (th(I.A) - 1)/0.09;
if M.nu_free                                                          % uniform nu on (0, 0.5)
  sg = 1/(1 + exp(-th(I.s))); lg = lg + log(sg) + log(1 - sg); gr(I.s) = gr(I.s) + 1 - 2*sg;
else
  lg = lg - 0.5*th(I.s)^2; gr(I.s) = gr(I.s) - th(I.s);
end
lg = lg - 0.5*(th(I.C)/10)^2; gr(I.C) = gr(I.C) - th(I.C)/100;
lg = lg - 0.5*sum(th([I.v0 I.v1]).^2/25); gr([I.v0 I.v1]) = gr([I.v0 I.v1]) - th([I.v0 I.v1])/25;
lg = lg - 0.5*sum(th([I.q0 I.q1]).^2); gr([I.q0 I.q1]) = gr([I.q0 I.q1]) - th([I.q0 I.q1]);
hp = [I.lsg I.lsu I.lsq0 I.lsq1 I.lsr]; mu0 = [log(0.05) log(0.08) log(1) log(0.5) log(2)*ones(1, numel(I.lsr))].';
lg = lg - 0.5*sum((th(hp) - mu0).^2); gr(hp) = gr(hp) - (th(hp) - mu0);
if ~M.use_g, lg = lg - 0.5*sum(th(I.ug).^2); gr(I.ug) = gr(I.ug) - th(I.ug); end
end

function [v, j, s] = from_free(u, b)
% logistic map of a free variable onto the interval b, its derivative and the sigmoid
s = 1./(1 + exp(-u)); v = b(1) + (b(2) - b(1))*s; j = (b(2) - b(1))*s.*(1 - s);
end

function u = to_free(v, b)
p = min(max((v - b(1))/(b(2) - b(1)), 1e-6), 1 - 1e-6); u = log(p/(1 - p));
end

function [w, w2, dw, dw2] = beam_eval(Wi, W2i, lE, x0)
nb = numel(Wi); w = zeros(nb,1); w2 = w; dw = zeros(nb,2); dw2 = dw; he = 1e-4; hx = 0.5;
for b = 1:nb
  w(b) = Wi{b}(lE, x0); w2(b) = W2i{b}(lE, x0);
  dw(b,:) = [Wi{b}(lE+he, x0) - Wi{b}(lE-he, x0), Wi{b}(lE, x0+hx) - Wi{b}(lE, x0-hx)]./[2*he 2*hx];
  dw2(b,:) = [W2i{b}(lE+he, x0) - W2i{b}(lE-he, x0), W2i{b}(lE, x0+hx) - W2i{b}(lE, x0-hx)]./[2*he 2*hx];
end
end

function [Wg, W2g] = beam_table(lEg, x0g, xb, hspec, bw)
%BEAM_TABLE Block-mean unit-amplitude deflection and curvature on a (log10 E', x0) grid.
%   bw is the averaging width per row: a block's width, or 0 for a point (an ApRES site).
nb = numel(xb); Wg = zeros(nb, numel(lEg), numel(x0g)); W2g = Wg;
C = vdef.constants(); K = C.rho_sea*C.g; hm = mean(hspec(:,2));
for i = 1:numel(lEg)
  Ep = 10^lEg(i)*1e9;
  lam = (4*Ep*hm^3/12/K)^(1/4);
  for j = 1:numel(x0g)
    x0 = x0g(j); L = max(xb) + max(bw) + 5*lam; dx = min(10, lam/40);
    x = (x0:dx:L).'; h = interp1(hspec(:,1), hspec(:,2), x, 'linear', 'extrap');
    h = min(max(h, min(hspec(:,2))), max(hspec(:,2)));
    Fb = vdef.beamFlexure(x, h, Ep*(1 - 0.3^2), struct('A0', 1, 'nu', 0.3));   % rigidity = Ep h^3/12
    for b = 1:nb
      xs = xb(b) + bw(b)*linspace(-0.5, 0.5, 21); in = xs >= x0;
      ws = zeros(size(xs)); w2s = ws;
      ws(in) = interp1(Fb.x, Fb.w, xs(in), 'linear', 0); w2s(in) = interp1(Fb.x, Fb.d2wdx2, xs(in), 'linear', 0);
      sw = ones(1, 21); sw(2:2:20) = 4; sw(3:2:19) = 2;                % Simpson, as invertElasticModulus
      Wg(b,i,j) = ws*sw.'/sum(sw); W2g(b,i,j) = w2s*sw.'/sum(sw);
    end
  end
end
end

function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end
