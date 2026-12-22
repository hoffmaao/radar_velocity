function [sx, sy] = block_segments(x, y)
%BLOCK_SEGMENTS One segment per block, from the midpoint with its landward
%   neighbour to the midpoint with its seaward one (half a spacing beyond
%   the end blocks), NaN-separated so ribbon_line colours each by its own
%   block and never bridges two.
n = numel(x); x = x(:); y = y(:);
mx = (x(1:end-1) + x(2:end))/2; my = (y(1:end-1) + y(2:end))/2;
ex0 = [2*x(1) - mx(1); mx]; ey0 = [2*y(1) - my(1); my];
ex1 = [mx; 2*x(end) - mx(end)]; ey1 = [my; 2*y(end) - my(end)];
sx = reshape([ex0 ex1 nan(n,1)].', [], 1); sy = reshape([ey0 ey1 nan(n,1)].', [], 1);
end
