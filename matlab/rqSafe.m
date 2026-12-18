function b = rqSafe(X, y, tau)
%% rqSafe: quantile regression that tolerates all-zero dummy columns
%
% In a block-bootstrap resample a dummy column (e.g. the COVID months) can
% be all zeros, which makes X rank deficient. Such columns (other than the
% first, the intercept) are dropped for that draw and their coefficient is
% returned as NaN; summarise bootstrap draws with stdOmitNaN.m.
ok = all(isfinite([y(:), X]), 2);
keep = any(X(ok, :) ~= 0, 1);
keep(1) = true;
b = NaN(size(X, 2), 1);
b(keep) = rq(X(:, keep), y, tau);
end
