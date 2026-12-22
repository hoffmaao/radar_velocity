function Fo = fineOffset(a, b, cols, T, fc, dt, opts)
%FINEOFFSET Fine range offset from the interferometric phase, after the coarse coregistration.
%   Fo = FINEOFFSET(a, b, cols, T, fc, dt, opts) refines the coarse
%   range-bin offset profile T (vdef.trackRangeOffset of the same a, b,
%   cols) with the phase of the pair:
%
%     1 the coarse profile T.d is interpolated to every row and REMOVED
%       from a - each row r of the coregistered image is a evaluated at
%       r + d(r) (band-limited interpolation of the baseband signal) and
%       counter-rotated by the carrier phase of that shift, 2*pi*fc*d*dt;
%     2 the interferogram a_coregistered .* conj(b) is summed over each
%       depth window and the columns cols (cross product per pixel, then
%       averaged - vdef.multilook's ordering rule), giving a phase and a
%       coherence per window;
%     3 the phase is the RESIDUAL offset the envelope could not see,
%       res = phase_sign * phase / (2*pi*fc*dt) bins, a small fraction of
%       a bin, and the fine offset is coarse + residual.
%
%   WHY THE COARSE STEP MUST COME FIRST. One carrier cycle is 1/(fc*dt)
%   of a bin (0.4 bin at 750 MHz and 3.3 ns bins), and between passes a
%   season apart the offset changes by several bins down the firn - tens
%   of cycles, several of them INSIDE a single averaging window. Without
%   the row-by-row removal the phase winds through the window and the
%   pair looks incoherent; that, not a loss of the scatterers, is most of
%   why the uncoregistered Feb x Dec 2024 pairs read coherence ~0.1-0.3.
%
%   THE CYCLE AMBIGUITY. Phase knows the offset only modulo one cycle.
%   Down the column it is unwrapped window to window from the anchor
%   (T.anchor), stepping only between windows whose coherence clears
%   opts.min_coh; windows below it are NaN and are stepped over, the next
%   coherent window being unwrapped against the last one. What is left is
%   ONE integer number of cycles for the column, and the coarse offset
%   fixes it: the residual is, by construction, the error of the coarse
%   offset, so its median over the column is taken to lie within half a
%   cycle of zero (Fo.cycles whole cycles are removed). The coarse
%   precision this needs is half a cycle, 0.2 bin; the tracker's is a few
%   hundredths.
%
%   COLUMN REFERENCING (opts.column_reference, default OFF). If every
%   column carried a phase of its own, constant down the column - new snow
%   varying by centimetres from trace to trace would do it - the block sum
%   would cancel, and rotating each column by the phase of its own
%   interferogram summed over the tracked windows would restore it; the
%   synthetic test builds exactly that case and the option recovers it. On
%   the real same-season pairs it does the opposite (firn coherence 0.35 ->
%   0.10 and 0.59 -> 0.54 on the February and December 2024 null pairs of
%   section S2): each column is coherent on its own (0.8), but the phase
%   differences between columns CHANGE WITH DEPTH, so one phase per column,
%   set by its strongest shallow window, scrambles the windows below it.
%   With the option on, the block constant is lost and the phase refines
%   only the shape of the profile; Fo.column_resultant (1 = the columns
%   were already in phase) records how much the columns differed.
%
%   a, b   Nz x Nx complex baseband images on a common grid, a the LATER
%   cols   column indices (one along-track block)
%   T      vdef.trackRangeOffset(a, b, cols, ...) output (.row .d .anchor)
%   fc     centre frequency [Hz];  dt  range-bin spacing [s]
%   opts (all optional):
%     .win         phase window length [bins], default 25
%     .w0          first row of each window, default 10:.win:Nz-.win
%     .min_coh     coherence a window needs to be used, default 0.3. NOT
%                  lower without counting looks: layered firn is correlated
%                  along track, a 50 x 200 window holds only ~100
%                  independent looks, and incoherent pairs read 0.1-0.2
%     .column_reference  reference each column to its own phase (default
%                  false), see COLUMN REFERENCING
%     .phase_sign  default -1 (interferogram later .* conj(earlier), matched
%                  filter convention s ~ exp(-1i*2*pi*fc*tau); see
%                  vdef.differentialRange)
%     .upsample    FFT upsampling before the row interpolation, default 8
%     .max_gap     the unwrap steps over at most this many incoherent
%                  windows; beyond a longer gap the cycle count is lost and
%                  everything on the far side of it is NaN. Default 4.
%
%   COORDINATES. Everything returned is indexed by rows of b, the EARLIER
%   image: Fo.d at row r is how much deeper the layer that sat at r in b
%   sits in a. (vdef.trackRangeOffset indexes T.d by rows of a; the two
%   differ by the offset itself.)
%
%   Fo.row      window centre rows of b (column vector)
%   Fo.coarse   the coarse offset, mean over each window [bins]; NaN for
%               windows reaching beyond the tracked part of the column
%   Fo.res      residual offset from the phase [bins], NaN where the
%               coherence gate failed or the unwrap could not reach
%   Fo.d        fine offset coarse + res [bins]
%   Fo.coh      coherence of each window after coarse coregistration
%   Fo.coh0     the same with NO coarse coregistration (what the coarse
%               step bought)
%   Fo.phase    wrapped interferogram phase of each window [rad]
%   Fo.cycles   whole cycles removed from the residual
%   Fo.cycle_bins  one carrier cycle in bins, 1/(fc*dt)
%   Fo.column_resultant  |mean over columns of exp(1i*column phase)|
%
%   See also vdef.trackRangeOffset, vdef.applyRangeOffset, vdef.offsetDisplacement,
%   vdef.multilook.

Nz = size(a, 1);
if nargin < 7, opts = struct(); end
if ~isfield(opts, 'win'), opts.win = 25; end
if ~isfield(opts, 'w0'), opts.w0 = 10:opts.win:(Nz - opts.win); end
if ~isfield(opts, 'min_coh'), opts.min_coh = 0.3; end
if ~isfield(opts, 'column_reference'), opts.column_reference = false; end
if ~isfield(opts, 'phase_sign'), opts.phase_sign = -1; end
if ~isfield(opts, 'upsample'), opts.upsample = 8; end
if ~isfield(opts, 'max_gap'), opts.max_gap = 4; end
w0 = opts.w0(:); nw = numel(w0);
cyc = 1 / (fc * dt);

Fo.row = w0 + (opts.win - 1)/2;
Fo.coarse = nan(nw, 1); Fo.res = nan(nw, 1); Fo.d = nan(nw, 1);
Fo.coh = nan(nw, 1); Fo.coh0 = nan(nw, 1); Fo.phase = nan(nw, 1);
Fo.cycles = NaN; Fo.cycle_bins = cyc; Fo.column_resultant = NaN;

ok = isfinite(T.d);
if nnz(ok) < 2 || nw == 0, return; end

% Coarse profile on every row OF b. The tracker reports its offset at rows
% of a (the later image); a layer at row r of b sits at r + d in a, so the
% tracked point (T.row, T.d) belongs to row T.row - T.d of b. The
% difference is d * dd/dr - 0.15 bin where a 5-bin offset changes by 3%
% per bin, a third of a carrier cycle, so it cannot be skipped here.
% Linear between the tracked windows, held flat beyond the outermost for
% the resampling (a slope extrapolated past the data would invent an
% offset at the surface and the bed) but not REPORTED there.
r = (1:Nz).';
rb = T.row(ok) - T.d(ok); db = T.d(ok);
[rb, iu] = unique(rb); db = db(iu);
if numel(rb) < 2, return; end
dr = interp1(rb, db, r, 'linear');
dr(r < rb(1)) = db(1);
dr(r > rb(end)) = db(end);
tracked = r >= rb(1) & r <= rb(end);

% Remove it from a (envelope and carrier, row by row)
A = double(a(:, cols)); B = double(b(:, cols));
A(~isfinite(A)) = 0; B(~isfinite(B)) = 0;
Ac = vdef.applyRangeOffset(A, dr, fc, dt, opts.upsample);

% Interferogram of each window in each column
nc = size(B, 2);
I = zeros(nw, nc); I0 = I; Pa = I; Pb = I; Pa0 = I;
for k = 1:nw
  rows = w0(k) + (0:opts.win-1);
  I(k, :) = sum(Ac(rows, :) .* conj(B(rows, :)), 1);
  I0(k, :) = sum(A(rows, :) .* conj(B(rows, :)), 1);
  Pa(k, :) = sum(abs(Ac(rows, :)).^2, 1); Pb(k, :) = sum(abs(B(rows, :)).^2, 1);
  Pa0(k, :) = sum(abs(A(rows, :)).^2, 1);
  if all(tracked(rows)), Fo.coarse(k) = mean(dr(rows)); end
end
% Optionally reference every column to its own phase over the tracked windows
inw = isfinite(Fo.coarse);
if any(inw), Fo.column_resultant = abs(mean(exp(1i*angle(sum(I(inw, :), 1))))); end
if opts.column_reference && any(inw)
  psi = angle(sum(I(inw, :), 1));
  I = bsxfun(@times, I, exp(-1i*psi));
  I0 = bsxfun(@times, I0, exp(-1i*angle(sum(I0(inw, :), 1))));
end
den = sqrt(sum(Pa, 2) .* sum(Pb, 2));
Fo.coh = abs(sum(I, 2)) ./ den; Fo.phase = angle(sum(I, 2));
Fo.coh0 = abs(sum(I0, 2)) ./ sqrt(sum(Pa0, 2) .* sum(Pb, 2));
Fo.coh(~(den > 0)) = NaN;

% Unwrap away from the anchor through the coherent windows
good = Fo.coh >= opts.min_coh & isfinite(Fo.phase) & isfinite(Fo.coarse);
if ~any(good), return; end
ra = T.row(T.anchor) - T.d(T.anchor);
cand = find(good);
[~, i0] = min(abs(Fo.row(cand) - ra)); i0 = cand(i0);
U = nan(nw, 1); U(i0) = Fo.phase(i0);
for dirn = [-1 1]
  last = i0; k = i0 + dirn;
  while k >= 1 && k <= nw
    if good(k)
      if abs(k - last) - 1 > opts.max_gap, break; end
      U(k) = U(last) + angle(exp(1i*(Fo.phase(k) - U(last))));
      last = k;
    end
    k = k + dirn;
  end
end
res = opts.phase_sign * U / (2*pi) * cyc;          % bins
Fo.cycles = round(median(res(isfinite(res))) / cyc);
Fo.res = res - Fo.cycles * cyc;
Fo.d = Fo.coarse + Fo.res;
end
