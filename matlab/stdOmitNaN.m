function s = stdOmitNaN(A, dim)
%% stdOmitNaN: standard deviation along dim ignoring NaN (default dim = 1)
if nargin < 2, dim = 1; end
if dim == 2, A = A.'; end
s = NaN(1, size(A, 2));
for j = 1:size(A, 2)
    a = A(isfinite(A(:, j)), j);
    if numel(a) > 1, s(j) = std(a); end
end
if dim == 2, s = s.'; end
end
