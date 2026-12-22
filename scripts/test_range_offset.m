%TEST_RANGE_OFFSET Synthetic checks of the coarse (range-bin) and fine (phase) offset chain.
%   The camp-to-McMurdo transect pairs passes ~320 days apart, across which
%   the column's layers move by up to several range bins, with the most
%   motion near the surface (snowfall, firn compaction). This builds two
%   speckled, layered images whose layer envelopes differ by a known
%   depth-varying delay of that size and checks:
%     1 rangeOffset with a search centre (lag0) recovers a 10-bin shift that
%       a zero-centred +/-3-bin search cannot reach - which then returns a
%       confident WRONG delay from a secondary peak, caught only by its low
%       peak correlation r
%     2 the r output is a usable gate: near 1 for the same envelopes, low
%       for unrelated ones
%     3 trackRangeOffset recovers the depth-varying delay at every window
%       (rms error well under a bin, at interannual-like coherence 0.3)
%     4 the zero-centred +/-3-bin windowed search, which the first real
%       profiles used, does NOT: it loses the shallow windows
%     5 vdef.offsetDisplacement + vdef.interannualStrain turn such an offset
%       profile back into the viscous strain rate below the firn, the firn
%       compaction rate and the densification profile it was built from
%     6 vdef.fineOffset, the interferometric phase after the coarse offset
%       has been removed, improves on the coarse offset several-fold and
%       restores the coherence lost to phase winding
%     7 its column referencing recovers a pair whose columns each carry a
%       phase of their own
%   Octave-compatible (legacy seeding, see the repo's CI).

addpath(fileparts(fileparts(mfilename('fullpath'))));   % +vdef
rand('seed', 3); randn('seed', 3);   %#ok<RAND>

Nz = 900; Nx = 200; up = 20;
zf = (1:1/up:Nz+20).';                           % fine grid for the layering
% Layer strength: a few hundred discrete layers of random strength on a
% weak continuum, smoothed to ~1.5 bins (the range resolution)
g = 0.05 + zeros(size(zf));
L = sort(1 + (Nz+18)*rand(400, 1));
for k = 1:numel(L)
  g = g + exp(2*randn) * exp(-0.5*((zf - L(k))/0.6).^2);
end
decay = @(z) 10.^(-z/600);                        % depth decay, 1.5 dB per 100 bins
z = (1:Nz).';
D = 0.6 + 6.0*exp(-z/150);                        % delay of image a [bins]: 6.6 at top, ~0.6 deep
gb = interp1(zf, g, z) .* decay(z);
ga = interp1(zf, g, z - D) .* decay(z);           % feature at z in b appears at z + D in a
rho = 0.3;                                        % interannual-like coherence
n1 = (randn(Nz, Nx) + 1i*randn(Nz, Nx))/sqrt(2);
n2 = (randn(Nz, Nx) + 1i*randn(Nz, Nx))/sqrt(2);
b = sqrt(gb) .* n1;
a = sqrt(ga) .* (rho*n1 + sqrt(1 - rho^2)*n2);

%% 1. search centre reaches a large shift
s = 10.3;
a10 = sqrt(interp1(zf, g, z - s) .* decay(z)) .* n2;
b10 = sqrt(gb) .* n1;
rows = 300:500;
[d0, r0] = vdef.rangeOffset(a10, b10, rows, 1:Nx, 3);
[d1, r1] = vdef.rangeOffset(a10, b10, rows, 1:Nx, 3, 9.6);
fprintf('1  10.3-bin shift: zero-centred +/-3 -> %g (r %.2f); centred at 9.6 -> %.3f (r %.2f)\n', d0, r0, d1, r1);
% A search that cannot reach the true lag does NOT reliably hit its bound:
% it can return a confident wrong value from a secondary correlation peak.
% What separates the two is the peak correlation - the gate the tracker uses.
assert(isnan(d0) || abs(d0 - s) > 3, 'check 1: zero-centred search unexpectedly reached the shift (%g)', d0);
assert(isnan(r0) || r0 < 0.3, 'check 1: the wrong peak has r %.2f, above the 0.3 gate', r0);
assert(abs(d1 - s) < 0.1, 'check 1: lag0 search recovered %.3f, expected %.1f', d1, s);

%% 2. r is a usable gate
[~, rs] = vdef.rangeOffset(b, b, rows, 1:Nx, 3);
u = sqrt(interp1(zf, g, z + 137) .* decay(z)) .* n2;   % unrelated layering
[~, ru] = vdef.rangeOffset(u, b, rows, 1:Nx, 3);
fprintf('2  r: same envelopes %.3f, unrelated %.3f\n', rs, ru);
assert(rs > 0.99, 'check 2: r for identical envelopes is %.3f', rs);
assert(isnan(ru) || ru < 0.3, 'check 2: r for unrelated envelopes is %.3f', ru);

%% 3. tracking recovers the depth-varying delay
opts = struct('win', 100, 'w0', 10:25:(Nz-100));
T = vdef.trackRangeOffset(a, b, 1:Nx, opts);
Dt = interp1(z, D, T.row);
err = T.d - Dt;
fprintf('3  tracked: %d/%d windows, rms error %.3f bin, max %.3f (delay %.1f -> %.1f bins)\n', ...
  nnz(isfinite(T.d)), numel(T.d), sqrt(mean(err(isfinite(err)).^2)), max(abs(err)), Dt(1), Dt(end));
assert(nnz(isfinite(T.d)) >= 0.9*numel(T.d), 'check 3: only %d of %d windows tracked', nnz(isfinite(T.d)), numel(T.d));
assert(sqrt(mean(err(isfinite(err)).^2)) < 0.15, 'check 3: rms error %.3f bin', sqrt(mean(err(isfinite(err)).^2)));
assert(max(abs(err)) < 0.5, 'check 3: a window is off by %.3f bin (lobe jump)', max(abs(err)));

%% 4. the zero-centred windowed search loses the top of the column
dz = nan(numel(opts.w0), 1);
for w = 1:numel(opts.w0)
  dz(w) = vdef.rangeOffset(a, b, opts.w0(w) + (0:opts.win-1), 1:Nx, 3);
end
bad = ~isfinite(dz) | abs(dz - Dt) > 0.5;
fprintf('4  zero-centred +/-3: %d/%d windows lost or off by > 0.5 bin (all where delay > 2.5: %d)\n', ...
  nnz(bad), numel(dz), nnz(Dt > 2.5));
assert(any(bad(Dt > 2.5)), 'check 4: expected the zero-centred search to fail where the delay is large');

%% 5. interannualStrain recovers viscous strain and firn compaction
% Forward model with the same physics the estimator inverts: below the firn
% only viscous strain; in the firn, densification on top, entering the
% optical-displacement gradient divided by n. Offsets at the tracker's
% window spacing, converted to displacement exactly as the driver does
% (vdef.offsetDisplacement), plus noise at the tracked precision of check 3
% (0.025 bin).
C0 = vdef.constants();
dt_yr = 320/365.25;
dtb = 3.333e-9;
row5 = (10:25:875).' + 49.5;                       % window centres, as the driver uses
Pf = vdef.firnColumn(vdef.defaultParams());
[~, dep, n5] = vdef.offsetDisplacement(zeros(numel(row5), 1), row5, dtb, Pf);
tau = (row5 - 1) * dtb;
z_firn = 65;
ev_true = -1.5e-3;                                 % viscous strain over dt
ed = -0.03 * exp(-dep/15);                         % densification strain over dt
ed(dep >= z_firn) = 0;
q = ev_true + ed ./ n5;
off = (cumtrapz(tau, q) + 40e-9) / dtb;            % bins, + an arbitrary constant (snow, timing)
noise = 0.025 * randn(numel(tau), 200);
dh5 = vdef.offsetDisplacement(off + noise, row5, dtb, Pf);
St = vdef.interannualStrain(dep, dh5, dt_yr, struct('z_firn', z_firn));
% truth over the range C covers: shallowest window to z_firn
zf5 = linspace(dep(1), z_firn, 2000).';
C_true = -trapz(zf5, interp1(dep, ed, zf5, 'linear', 'extrap')) / dt_yr;
fprintf('5  eps_v %.3g +/- %.2g /yr (true %.3g); C %.3f +/- %.3f m/yr (true %.3f)\n', ...
  mean(St.eps_v), std(St.eps_v), ev_true/dt_yr, mean(St.C), std(St.C), C_true);
assert(abs(mean(St.eps_v) - ev_true/dt_yr) < 3*std(St.eps_v)/sqrt(200) + 2e-5, 'check 5: eps_v biased');
assert(abs(mean(St.C) - C_true) < 0.02*abs(C_true) + 3*std(St.C)/sqrt(200), 'check 5: C biased');
St0 = vdef.interannualStrain(dep, vdef.offsetDisplacement(off, row5, dtb, Pf), dt_yr, struct('z_firn', z_firn));
ff = find(dep(2:end-1) < z_firn) + 1; ff = ff(dep(ff+1) < z_firn);
% eps_d is a centred difference across +/-1 window (~7 m in the firn); on
% a 15 m e-folding profile its truncation error is ~h^2/(6 L^2) = 4%, so
% the bound is the method's resolution (10%), not a loosened tolerance
assert(max(abs(St0.eps_d(ff) - ed(ff)/dt_yr)) < 0.10*max(abs(ed))/dt_yr, ...
  'check 5: eps_d profile off by %.3g /yr', max(abs(St0.eps_d(ff) - ed(ff)/dt_yr)));

%% 6. fineOffset: phase after the coarse coregistration
% Two complex baseband images of the SAME point scatterers, the later one
% with every scatterer displaced by a depth-varying offset of several bins
% and carrying the carrier phase of that displacement, at interannual-like
% coherence. The coarse tracker gets the offset to a few hundredths of a
% bin; the phase, after that offset is removed row by row, must get it
% several times better, and must restore the coherence the uncorrected
% pair has lost to phase winding inside each window.
sincm = @(x) sin(pi*(x + (x == 0)*1e-12)) ./ (pi*(x + (x == 0)*1e-12));
Nz6 = 500; Nx6 = 120; fc6 = 750e6; cyc = 1/(fc6*dtb);   % 0.4 bin per cycle
z6 = (1:Nz6).';
D6 = @(zz) 0.5 + 4.0*exp(-zz/120);
ns = 3*Nz6;                                       % scatterers per column
g6 = @(zz) interp1(zf, g, zz) .* decay(zz);
a6 = zeros(Nz6, Nx6); b6 = zeros(Nz6, Nx6);
rho6 = 0.4;
for x = 1:Nx6
  zs = 2 + (Nz6 - 3)*rand(ns, 1);
  amp = sqrt(g6(zs)) .* (randn(ns, 1) + 1i*randn(ns, 1));
  amp2 = sqrt(g6(zs)) .* (randn(ns, 1) + 1i*randn(ns, 1));   % what changed between the epochs
  d = D6(zs);
  b6(:, x) = sincm(bsxfun(@minus, z6, zs.')) * amp;
  a6(:, x) = sincm(bsxfun(@minus, z6, (zs + d).')) * ((rho6*amp + sqrt(1-rho6^2)*amp2) .* exp(-1i*2*pi*d/cyc));
end
T6 = vdef.trackRangeOffset(a6, b6, 1:Nx6, struct('win', 100, 'w0', 10:25:(Nz6-100)));
F6 = vdef.fineOffset(a6, b6, 1:Nx6, T6, fc6, dtb, struct('win', 25));
% the tracker reports at rows of a: a scatterer now at row r of a came from
% r - D, and the offset there is D at the scatterer's ORIGINAL depth
Dat = @(rr) arrayfun(@(q) fzero(@(u) u + D6(u) - q, q), rr);
ec = T6.d - D6(Dat(T6.row));
in = isfinite(F6.coarse);                          % windows inside the tracked column
% fineOffset reports at rows of b (original depth), the mean over the window
fine_err = @(Fx) arrayfun(@(k) Fx.d(k) - mean(D6(Fx.row(k) + (-12:12).')), find(in));
ef = fine_err(F6);
rc = sqrt(mean(ec(isfinite(ec)).^2)); rf = sqrt(mean(ef(isfinite(ef)).^2));
fprintf('6  coarse rms %.4f bin; fine rms %.4f bin (%d/%d windows); coherence %.2f -> %.2f; cycles removed %d\n', ...
  rc, rf, nnz(isfinite(ef)), numel(ef), median(F6.coh0(in)), median(F6.coh(in)), F6.cycles);
assert(nnz(isfinite(ef)) >= 0.9*numel(ef), 'check 6: only %d of %d fine windows', nnz(isfinite(ef)), numel(ef));
assert(rf < 0.012, 'check 6: fine rms error %.4f bin', rf);
assert(rf < 0.5*rc, 'check 6: the phase did not improve on the coarse offset (%.4f vs %.4f)', rf, rc);
assert(median(F6.coh(in)) > 0.3 && median(F6.coh(in)) > 1.5*median(F6.coh0(in)), ...
  'check 6: coarse coregistration did not restore coherence (%.2f -> %.2f)', median(F6.coh0(in)), median(F6.coh(in)));
% a coarse profile wrong by a whole cycle must come back as the same fine
% offset plus that cycle - the phase cannot see it; this is the documented
% limit, asserted so that it stays documented
Tb = T6; Tb.d = Tb.d + cyc;
Fb = vdef.fineOffset(a6, b6, 1:Nx6, Tb, fc6, dtb, struct('win', 25));
assert(max(abs(Fb.d(in) - F6.d(in) - cyc)) < 0.02, 'check 6: a one-cycle coarse error should pass through unchanged');

%% 7. column referencing: a phase of each column's own, constant with depth
% The case opts.column_reference exists for. Without it the block sum of
% such a pair is incoherent and nothing passes the gate; with it the SHAPE
% of the profile is recovered (the block constant is lost with the column
% phases, so the level is the coarse offset's).
a7 = bsxfun(@times, a6, exp(1i*2*pi*rand(1, Nx6)));
F7n = vdef.fineOffset(a7, b6, 1:Nx6, T6, fc6, dtb, struct('win', 25));
F7 = vdef.fineOffset(a7, b6, 1:Nx6, T6, fc6, dtb, struct('win', 25, 'column_reference', true));
e7 = fine_err(F7); e7 = e7(isfinite(e7));
sc = ec(isfinite(ec)) - median(ec(isfinite(ec)));
fprintf('7  column phases: coherence %.2f unreferenced (%d windows pass), %.2f referenced; shape error %.4f bin (coarse %.4f)\n', ...
  median(F7n.coh(in)), nnz(isfinite(F7n.d)), median(F7.coh(in)), sqrt(mean((e7 - median(e7)).^2)), sqrt(mean(sc.^2)));
assert(median(F7n.coh(in)) < 0.5*median(F7.coh(in)), 'check 7: the column phases should have destroyed the unreferenced sum');
assert(numel(e7) >= 0.9*nnz(in), 'check 7: only %d of %d referenced windows', numel(e7), nnz(in));
assert(sqrt(mean((e7 - median(e7)).^2)) < 0.012, 'check 7: referenced shape error %.4f bin', sqrt(mean((e7 - median(e7)).^2)));
% (no ratio bound against the coarse shape error here: both are realised
% noise over 14 windows and their ratio moves by 2x between seeds)
assert(sqrt(mean((e7 - median(e7)).^2)) < sqrt(mean(sc.^2)), 'check 7: referencing did not improve the shape');

fprintf('test_range_offset: all checks passed\n');
