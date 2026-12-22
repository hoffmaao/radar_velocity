function [vv, ss] = block_values(v, s)
%BLOCK_VALUES Each block's value repeated at both ends of its segment.
n = numel(v);
vv = reshape([v(:) v(:) nan(n,1)].', [], 1);
if isempty(s), ss = []; else, ss = reshape([s(:) s(:) nan(n,1)].', [], 1); end
end
