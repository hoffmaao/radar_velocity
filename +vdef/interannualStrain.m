function S = interannualStrain(z, dh, dt_yr, opts)
%INTERANNUALSTRAIN Viscous strain rate and firn compaction from a layer-displacement profile.
%   S = INTERANNUALSTRAIN(z, dh, dt_yr, opts) turns the displacement of
%   every internal layer relative to the surface, between two epochs dt_yr
%   years apart, into the column's vertical strain rate below the firn and
%   the compaction of the firn.
%
%   z     Nw x 1 depth of each layer window below the surface [m]
%   dh    Nw x Ne displacement of the later epoch relative to the earlier
%         [m] (positive = deeper below the surface), as
%         vdef.offsetDisplacement returns it from the range-bin offsets:
%         one column per estimate - e.g. per pair, or per jackknife
%         replicate; NaN where a window was not measured
%   dt_yr time between the epochs [yr]
%   opts (all optional):
%     .z_firn    top of the deep (no-densification) fit [m], default 65
%                (below bubble close-off)
%     .z_max     bottom of the deep fit [m], default Inf (all windows)
%     .min_deep  fewest deep windows to fit a slope, default 4
%     .P         firn column table, default vdef.firnColumn(vdef.defaultParams());
%                supplies the refractive index n(z)
%
%   WHAT IS MEASURED. The radar measures range, and dh = c dtau / (2 n) is
%   the displacement a change dtau of a layer's two-way time would mean if
%   the material gained or lost had the layer's own index n. Layers are
%   Lagrangian, and with an index linear in density (Kovacs,
%   n = 1 + 0.845 rho) the two-way time across an interval between two
%   layers is (2/c)(h + 0.845 m), h its thickness and m its mass per area.
%   The two deformation mechanisms change that differently:
%     densification (constant mass):         d(twtt) = (2/c) dh_true
%     viscous lateral strain (constant rho): d(twtt) = (2n/c) dh_true
%   so the gradient of the OPTICAL displacement n*dh with optical depth
%   (int n dz) reads
%     q(z) = (1/n) d(n dh)/dz = eps_v + eps_d(z) / n(z).
%   Below the firn n is constant, eps_d = 0 and q = d(dh)/dz IS the viscous
%   vertical strain eps_v (on a floating shelf, minus the horizontal
%   divergence, uniform with depth); in the firn, eps_d = n (q - eps_v).
%   The firn's total compaction needs no density model beyond n(z) for
%   the conversion:
%     C = -integral over the firn of n (q - eps_v) dz
%   in metres of shortening (positive = compaction). A displacement common
%   to the whole column - snowfall burying the old surface, any system
%   timing offset - is a constant in n*dh and drops out of every quantity
%   here.
%
%   Returns (1 x Ne unless noted; rates per year):
%     S.eps_v      viscous vertical strain rate below the firn [1/yr]
%     S.C          firn compaction rate between the shallowest measured
%                  window and z_firn [m/yr]
%     S.z_top      the shallowest measured window used by C [m]
%     S.q          Nw x Ne gradient of the optical displacement (centred
%                  differences) [-]
%     S.eps_d      Nw x Ne densification rate n (q - eps_v) [1/yr], NaN
%                  below z_firn
%     S.n          Nw x 1 refractive index used
%     S.n_deep     number of windows in each deep fit
%
%   See also vdef.offsetDisplacement, vdef.trackRangeOffset, vdef.fineOffset.

z = z(:);
Nw = numel(z);
if size(dh, 1) ~= Nw, error('vdef:interannualStrain:size', 'dh must have one row per z'); end
if nargin < 4, opts = struct(); end
if ~isfield(opts, 'z_firn'), opts.z_firn = 65; end
if ~isfield(opts, 'z_max'), opts.z_max = Inf; end
if ~isfield(opts, 'min_deep'), opts.min_deep = 4; end
if ~isfield(opts, 'P') || isempty(opts.P), opts.P = vdef.firnColumn(vdef.defaultParams()); end
C0 = vdef.constants();
P = opts.P;
n = interp1(P.d, P.n, z, 'linear', NaN);
% optical depth int_0^z n dz [m], from the same table (c/2 times its twtt)
zo = (C0.c/2) * interp1(P.d, P.twtt, z, 'linear', NaN);
zo_firn = (C0.c/2) * interp1(P.d, P.twtt, opts.z_firn, 'linear', NaN);
L = bsxfun(@times, n, dh);                       % optical displacement [m]
Ne = size(dh, 2);

S.eps_v = nan(1, Ne); S.C = nan(1, Ne); S.z_top = nan(1, Ne); S.n_deep = zeros(1, Ne);
S.q = nan(Nw, Ne); S.eps_d = nan(Nw, Ne); S.n = n;
deep = z >= opts.z_firn & z <= opts.z_max;
firn = z < opts.z_firn;
for e = 1:Ne
  y = L(:, e);
  % viscous strain: OLS slope over the deep windows
  k = deep & isfinite(y);
  S.n_deep(e) = nnz(k);
  if nnz(k) < opts.min_deep, continue; end
  X = [ones(nnz(k), 1), zo(k) - zo_firn];
  beta = X \ y(k);
  ev = beta(2);                                % strain over dt_yr
  S.eps_v(e) = ev / dt_yr;
  % gradient, centred where both neighbours exist
  g = nan(Nw, 1);
  for w = 2:Nw-1
    if isfinite(y(w-1)) && isfinite(y(w+1))
      g(w) = (y(w+1) - y(w-1)) / (zo(w+1) - zo(w-1));
    end
  end
  S.q(:, e) = g;
  S.eps_d(firn, e) = n(firn) .* (g(firn) - ev) / dt_yr;
  % firn compaction: from the shallowest measured window to z_firn, the
  % deep line evaluated at z_firn (beta(1)) standing in for the noisy
  % single window there
  it = find(firn & isfinite(y), 1, 'first');
  if isempty(it), continue; end
  S.z_top(e) = z(it);
  excess = (beta(1) - y(it)) - ev * (zo_firn - zo(it));
  S.C(e) = -excess / dt_yr;
end
end
