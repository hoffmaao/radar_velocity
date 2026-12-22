function [F, sb] = flattenAtSurface(data, time, surface_twtt, Nz)
%FLATTENATSURFACE Cut every trace at the surface, so row k is k bins below it.
%   [F, sb] = FLATTENATSURFACE(data, time, surface_twtt, Nz) returns
%   F(k+1, x, :) = data(sb(x) + k, x, :) for k = 0..Nz-1, where sb(x) is the
%   bin of surface_twtt(x) on the fast-time axis time. data may hold several
%   coregistered passes along its third dimension; they are all cut at the
%   SAME surface bin per column (pass the main pass's surface), so a layer
%   that moved between passes stays moved. NaN surface entries are filled
%   from the nearest valid column; a scalar surface_twtt applies to every
%   column. Nz is clipped so no column reads past the end of the record.
%
%   With the surface-coupled multipass build the antenna rides the surface,
%   so the surface sits at the same bin in every pass and a single cut is
%   exact. NOT the brightest return near zero twtt: the 2024 transect data
%   carry a strong pre-surface doublet ~0.13 us ahead of the surface, which
%   a power pick latches onto.
%
%   See also vdef.trackRangeOffset.

[Nt, Nx, Np] = size(data);
srf = surface_twtt(:).';
if isscalar(srf), srf = repmat(srf, 1, Nx); end
if numel(srf) ~= Nx
  error('vdef:flattenAtSurface:size', 'surface_twtt has %d entries for %d columns', numel(srf), Nx);
end
ok = isfinite(srf);
if ~any(ok), error('vdef:flattenAtSurface:nan', 'surface_twtt is all NaN'); end
if ~all(ok)
  idx = 1:Nx;
  srf(~ok) = interp1(idx(ok), srf(ok), idx(~ok), 'nearest', 'extrap');
end
sb = round(interp1(time(:), (1:Nt).', srf, 'linear', 'extrap'));
sb = min(max(sb, 1), Nt);
Nz = min(Nz, Nt - max(sb) + 1);
F = complex(nan(Nz, Nx, Np, 'single'));
k = (0:Nz-1).';
for x = 1:Nx
  F(:, x, :) = data(sb(x) + k, x, :);
end
end
