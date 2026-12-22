function T = trackRangeOffset(a, b, cols, opts)
%TRACKRANGEOFFSET Coarse range-bin offset profile down a column, tracked window to window.
%   T = TRACKRANGEOFFSET(a, b, cols, opts) measures the range offset of image a
%   relative to image b (positive = a deeper, in range bins) in a sequence of
%   depth windows, with vdef.rangeOffset on the columns cols, and returns
%   the profile.
%
%   WHY TRACK. Between two passes a season or more apart the offset varies
%   down the column by several range bins (snowfall buries the old surface,
%   the firn compacts), so a search centred on zero in every window either
%   runs into its bound or, if widened, locks onto secondary peaks of the
%   layered correlation - the first camp-to-McMurdo profiles zigzagged by
%   10 ns between adjacent windows for exactly that reason. Here the search
%   is wide ONLY at an anchor window - the one whose layer envelopes
%   correlate best - and every other window searches +/-opts.step_lag bins
%   around the offset of its already-measured neighbour, walking up to the
%   surface and down to the bottom from the anchor. A window that fails
%   the quality gate (peak correlation below opts.min_r, or a peak at the
%   search bound) is NaN and does not move the track: the next window
%   searches around the last good offset.
%
%   a, b   Nz x Nx images on a common grid (complex or amplitude), e.g. two
%          passes of a multipass product flattened at the surface
%   cols   column indices to average over (one along-track block)
%   opts (all optional):
%     .w0          first row of each window, ascending (default 10:25:Nz-L)
%     .win         window length [bins] (default 100); keep well over the
%                  41-bin detrend inside vdef.rangeOffset
%     .anchor_lag  search half-width at the anchor [bins] (default 6)
%     .step_lag    search half-width elsewhere [bins] (default 2)
%     .min_r       quality gate on the normalized peak correlation (0.3)
%     .anchor_rows rows the anchor may be chosen from (default all windows)
%
%   T.row      window centre rows (column vector)
%   T.d        range offset [bins], NaN where the gate failed
%   T.r        normalized peak correlation
%   T.anchor   index of the anchor window
%
%   See also vdef.rangeOffset, vdef.fineOffset, vdef.offsetDisplacement.

Nz = size(a, 1);
if nargin < 4, opts = struct(); end
if ~isfield(opts, 'win'), opts.win = 100; end
if ~isfield(opts, 'w0'), opts.w0 = 10:25:(Nz - opts.win); end
if ~isfield(opts, 'anchor_lag'), opts.anchor_lag = 6; end
if ~isfield(opts, 'step_lag'), opts.step_lag = 2; end
if ~isfield(opts, 'min_r'), opts.min_r = 0.3; end
w0 = opts.w0(:);
nw = numel(w0);
T.row = w0 + (opts.win - 1)/2;
T.d = nan(nw, 1); T.r = nan(nw, 1); T.anchor = NaN;
if nw == 0, return; end

% Anchor: the window whose envelopes correlate best under a WIDE search
cand = 1:nw;
if isfield(opts, 'anchor_rows') && ~isempty(opts.anchor_rows)
  cand = find(T.row >= min(opts.anchor_rows) & T.row <= max(opts.anchor_rows)).';
end
ra = nan(nw, 1); da = nan(nw, 1);
for w = cand
  [da(w), ra(w)] = vdef.rangeOffset(a, b, w0(w) + (0:opts.win-1), cols, opts.anchor_lag);
end
[rbest, k] = max(ra);
if isempty(rbest) || ~isfinite(rbest) || rbest < opts.min_r
  return;
end
T.anchor = k; T.d(k) = da(k); T.r(k) = ra(k);

% Walk away from the anchor in both directions
for dirn = [-1 1]
  last = T.d(k);
  w = k + dirn;
  while w >= 1 && w <= nw
    [dw, rw] = vdef.rangeOffset(a, b, w0(w) + (0:opts.win-1), cols, opts.step_lag, last);
    if isfinite(dw) && rw >= opts.min_r
      T.d(w) = dw; T.r(w) = rw; last = dw;
    else
      T.r(w) = rw;
    end
    w = w + dirn;
  end
end
end
