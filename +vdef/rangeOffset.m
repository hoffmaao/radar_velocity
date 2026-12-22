function [d, r] = rangeOffset(a, b, rows, cols, max_lag, lag0)
%RANGEOFFSET Coarse range-bin offset of image a relative to b from the internal layers.
%   d = RANGEOFFSET(a, b, rows, cols) returns how many range bins the
%   layering of a sits below that of b (positive = a deeper / later),
%   estimated from the layer envelope over the given rows and columns: log
%   trace-averaged power, minus a 41-bin running mean so that the layers
%   and not the depth decay drive the correlation (without it a raw
%   profile reads only ~60% of a known shift), Hann-tapered, 64x
%   FFT-upsampled, parabolic peak.
%
%   This is the COARSE coregistration of a pair: an offset in range bins,
%   known to a few hundredths of a bin, which vdef.offsetDisplacement
%   turns into metres of deformation and which vdef.fineOffset refines
%   with the interferometric phase once the offset has been removed.
%
%   d = RANGEOFFSET(..., max_lag) bounds the search to +/-max_lag bins
%   (default 3). A peak AT the bound is not a measurement and returns NaN.
%   d = RANGEOFFSET(..., max_lag, lag0) centres the search on lag0 instead
%   of zero: b's window is taken round(lag0) bins EARLIER (b(rows-k0) is
%   compared with a(rows)), the fine search runs +/-max_lag around that,
%   and k0 is added back. This is how vdef.trackRangeOffset follows an
%   offset of many bins down a column without widening the search - a wide
%   search on layered profiles locks onto secondary correlation peaks.
%   [d, r] = RANGEOFFSET(...) also returns r, the normalized correlation at
%   the peak (1 = identical layer envelopes), the quality gate the tracker
%   uses. NaN with d.
%
%   Validated on the 2022 GL1 product (scripts/diagnostics/pass_quality.m):
%   recovers 95-100% of injected shifts, precision ~0.02 bin. It is
%   phase-blind - it sees only where the layers sit - which is what makes it
%   usable where the interferometric phase has decorrelated or wrapped, and
%   why it can be run in depth windows to track an offset that varies down
%   the column (firn compaction, accumulation burying the old surface).
%   Keep each window well over the 41-bin detrend, or the detrend removes
%   the layering being correlated.
%
%   a, b : Nt x Nx complex (or real amplitude) images on a common grid
%   rows, cols : index vectors into them
%
%   See also vdef.trackRangeOffset, vdef.fineOffset, vdef.offsetDisplacement.

if nargin < 5 || isempty(max_lag), max_lag = 3; end
if nargin < 6 || isempty(lag0), lag0 = 0; end
d = NaN; r = NaN;
k0 = round(lag0);
rows = rows(:);
rb = rows - k0;
if any(rb < 1) || any(rb > size(b, 1)) || any(rows < 1) || any(rows > size(a, 1))
  return;
end
up = 64;
pa = log10(mean(abs(a(rows,cols)).^2, 2, 'omitnan'));
pb = log10(mean(abs(b(rb,cols)).^2, 2, 'omitnan'));
if any(~isfinite(pa)) || any(~isfinite(pb)) || numel(pa) < 3
  return;
end
pa = pa - movmean(pa, 41); pb = pb - movmean(pb, 41);
n = numel(pa); w = 0.5 - 0.5*cos(2*pi*(0:n-1).'/(n-1));
pa = (pa - mean(pa)).*w; pb = (pb - mean(pb)).*w;
% real(): Octave's interpft returns a complex result with a rounding-level
% imaginary part for real input, which would make the offset complex
ua = real(interpft(pa, up*n)); ub = real(interpft(pb, up*n));
L = round(max_lag*up); c = zeros(2*L+1, 1);
for q = -L:L
  if q >= 0, c(q+L+1) = sum(ua(1+q:end) .* ub(1:end-q));
  else,      c(q+L+1) = sum(ua(1:end+q) .* ub(1-q:end)); end
end
[cm, i] = max(c);
if i == 1 || i == numel(c), return; end
dd = 0.5*(c(i-1) - c(i+1)) / (c(i-1) - 2*c(i) + c(i+1));
d = k0 + ((i - L - 1) + dd) / up;
r = cm / sqrt(sum(ua.^2) * sum(ub.^2));
end
