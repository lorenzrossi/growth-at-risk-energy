function [a, b, idx] = finiteSpan(a, b)
% FINITESPAN  Longest run of consecutive rows where both series are finite
% and real, for functions such as crosscorr that do not skip missing values.
%
%   [a, b, idx] = finiteSpan(a, b)
%
% With NGPI/NOPI the first 12 months are NaN (Hamilton burn-in), so the
% fitted skew-t measures are NaN at the start of the sample. crosscorr
% computes through an FFT and returns complex NaN for every lag if any input
% is NaN. This keeps the longest block of usable rows (the whole sample
% after the burn-in in the usual case) and warns if it had to drop rows in
% the middle of the sample. idx are the rows kept.
a = a(:); b = b(:);
ok = isfinite(a) & isfinite(b) & imag(a) == 0 & imag(b) == 0;
if ~any(ok)
    error('finiteSpan: no row where both series are finite.');
end
% longest run of consecutive true values in ok
d = diff([0; ok; 0]);
runStart = find(d == 1);
runEnd   = find(d == -1) - 1;
[~, k] = max(runEnd - runStart + 1);
idx = (runStart(k):runEnd(k))';
nDropInterior = sum(~ok(find(ok, 1, 'first'):find(ok, 1, 'last')));
if nDropInterior > 0
    warning('finiteSpan: %d non-finite row(s) inside the sample; using the longest finite block (%d of %d rows).', ...
        nDropInterior, numel(idx), numel(a));
end
a = real(a(idx));
b = real(b(idx));
end
