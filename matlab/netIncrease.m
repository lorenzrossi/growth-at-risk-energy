function NI = netIncrease(P, nMonths)
%NETINCREASE Hamilton net price increase on the 100*log scale.
%
%   NI = netIncrease(P)          12-month window (Hamilton, 1996, JME)
%   NI = netIncrease(P, nMonths) e.g. nMonths = 36 (Hamilton, 2003, JoE)
%
%   P must be a vector of price LEVELS (e.g. TTF gas or Brent), not logs and
%   not changes. With p_t = 100*log(P_t):
%
%       NI_t = max(0, p_t - max(p_{t-1}, ..., p_{t-nMonths}))
%
%   i.e. the percentage by which the current price exceeds its maximum over
%   the previous nMonths months, and zero otherwise.
%
%   The first nMonths observations have no complete look-back window and are
%   returned as NaN (not 0), so they drop out of estimation instead of
%   entering as artificial "no shock" observations. rq.m, QRboot.m and
%   run_static_qr.m skip rows with NaN; to recover those months, extend the
%   price series backwards by nMonths before calling this function.
%
%   This is the single NGPI/NOPI construction used throughout the project.

if nargin < 2 || isempty(nMonths)
    nMonths = 12;
end
P = P(:);
if any(P <= 0)
    error('netIncrease:nonPositive', 'P must contain strictly positive price levels.');
end

p  = 100 * log(P);
T  = numel(p);
NI = NaN(T, 1);
for t = (nMonths + 1):T
    prevMax = max(p((t - nMonths):(t - 1)));
    NI(t) = max(0, p(t) - prevMax);
end
end
