function ac = applyRangeOffset(a, dr, fc, dt, upsample)
%APPLYRANGEOFFSET Remove a depth-varying range offset from an image (envelope and carrier).
%   ac = APPLYRANGEOFFSET(a, dr, fc, dt) returns the image a coregistered
%   onto the grid of its partner: row r of ac is a evaluated at r + dr(r)
%   (band-limited interpolation of the baseband signal down each column)
%   and counter-rotated by the carrier phase of that shift,
%   exp(1i*2*pi*fc*dr*dt).
%
%   This is the depth-varying counterpart of the two coregistrations the
%   chain already had, which both apply ONE shift to a whole trace:
%   multipass's coregistration_time_shift (one per pass) and
%   vdef.coalignPair (one per column). Those are exact when the two passes
%   differ by a rigid range change - the tidal pairs, days apart. Between
%   seasons the offset changes by several bins down the firn, and no single
%   shift registers the column.
%
%   a        Nz x Nx complex baseband image
%   dr       Nz x 1 offset to remove at each row of the OUTPUT grid [bins]
%            (positive = a's layering is deeper), or Nz x Nx per column
%   fc, dt   centre frequency [Hz] and range-bin spacing [s]
%   upsample FFT upsampling before the linear row interpolation, default 8
%
%   Rows that would read outside a are zero.
%
%   See also vdef.fineOffset, vdef.coalignPair.

if nargin < 5 || isempty(upsample), upsample = 8; end
[Nz, Nx] = size(a);
if size(dr, 1) ~= Nz || ~(size(dr, 2) == 1 || size(dr, 2) == Nx)
  error('vdef:applyRangeOffset:size', 'dr must be Nz x 1 or Nz x Nx');
end
a = double(a); a(~isfinite(a)) = 0;
au = interpft(a, upsample*Nz, 1);                 % sample k is at row 1 + (k-1)/upsample
r = (1:Nz).';
ac = zeros(Nz, Nx);
for x = 1:Nx
  d = dr(:, min(x, size(dr, 2)));
  q = 1 + (r + d - 1) * upsample;
  q0 = floor(q); w = q - q0;
  inb = q0 >= 1 & q0 < upsample*Nz & isfinite(q);
  q0c = min(max(q0, 1), upsample*Nz - 1); q0c(~isfinite(q0c)) = 1;
  v = (1 - w) .* au(q0c, x) + w .* au(q0c + 1, x);
  v(~inb) = 0;
  ac(:, x) = v .* exp(1i*2*pi*fc*d*dt);
end
end
