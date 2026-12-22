function [dh, z, n] = offsetDisplacement(offset_bins, row, dt, P)
%OFFSETDISPLACEMENT Range-bin offset of a layer -> its displacement in metres.
%   [dh, z, n] = OFFSETDISPLACEMENT(offset_bins, row, dt, P) converts the
%   range offset of the layering between two passes (vdef.trackRangeOffset
%   coarse, or vdef.fineOffset coarse + phase), measured in surface-
%   flattened coordinates, into the displacement of each layer relative
%   to the surface:
%
%     dh = offset_bins * dt * c / (2 * n(z))
%
%   with n the LOCAL refractive index at the layer's depth z - the same
%   conversion vdef.verticalDisplacement applies to the phase-derived
%   traveltime change, for the same reason: what the column gained or lost
%   between the surface and the layer is material at the layer's depth.
%   dh > 0: the layer is DEEPER below the surface in the later pass (the
%   column above it lengthened, or snow was added on top); dh < 0: it is
%   shallower (the column shortened: compaction, vertical compression).
%
%   offset_bins  Nw x Ne offsets [bins], one row per window
%   row          Nw x 1 window centre rows of the surface-flattened image
%                (row 1 = the surface bin, vdef.flattenAtSurface)
%   dt           range-bin spacing [s]
%   P            firn column table (default vdef.firnColumn(vdef.defaultParams()))
%
%   dh  Nw x Ne displacement relative to the surface [m]
%   z   Nw x 1 depth of each window centre below the surface [m]
%   n   Nw x 1 refractive index there
%
%   In the firn this dh is the APPARENT displacement: densification
%   shortens the column without changing the ice-equivalent path as much
%   as the same shortening of solid ice would (vdef.interannualStrain
%   separates the two).
%
%   See also vdef.trackRangeOffset, vdef.fineOffset, vdef.interannualStrain.

if nargin < 4 || isempty(P), P = vdef.firnColumn(vdef.defaultParams()); end
C = vdef.constants();
row = row(:);
if size(offset_bins, 1) ~= numel(row)
  error('vdef:offsetDisplacement:size', 'offset_bins must have one row per window');
end
[z, n] = vdef.depthFromTwtt(P, (row - 1) * dt);
dh = bsxfun(@rdivide, offset_bins * dt * C.c / 2, n);
end
