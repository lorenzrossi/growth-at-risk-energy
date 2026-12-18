function idx = blockBootIdx(n, blockLength, valid)
%BLOCKBOOTIDX Moving-block bootstrap row indices (Kunsch, 1989).
%
%   idx = blockBootIdx(n, L) returns n row indices in 1:n built from
%   overlapping blocks of L consecutive rows drawn with replacement. Use it
%   instead of iid resampling (randi(n, n, 1)) whenever the regression
%   errors are serially dependent, as with direct h-step projections and
%   h-month average targets. The project convention is L = max(12, h).
%
%   idx = blockBootIdx(n, L, valid) draws blocks only from the rows where
%   the logical vector valid is true (rows with NaN regressors, e.g. the
%   first 12 months of NGPI/NOPI, are excluded). Those rows must be
%   contiguous; the result has sum(valid) elements and indexes into 1:n.

if nargin < 3 || isempty(valid)
    valid = true(n, 1);
end
rows = find(valid(:));
m = numel(rows);
if m == 0
    error('blockBootIdx:noValidRows', 'No valid rows to resample.');
end
if any(diff(rows) ~= 1)
    error('blockBootIdx:gaps', 'Valid rows must be contiguous for a moving-block bootstrap.');
end

L = min(max(1, round(blockLength)), m);
nBlocks = ceil(m / L);
starts = randi(m - L + 1, nBlocks, 1);
pos = bsxfun(@plus, starts, 0:(L - 1))';   % L x nBlocks
pos = pos(:);
idx = rows(pos(1:m));
end
