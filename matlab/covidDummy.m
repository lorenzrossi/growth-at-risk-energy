function D = covidDummy(Time, firstMonth, lastMonth)
%% covidDummy: logical indicator of the COVID months (default Mar-Jun 2020)
%
% D(t) = true if Time(t) falls between firstMonth and lastMonth (inclusive).
% Time is a vector of datenums or datetimes. firstMonth / lastMonth are
% [year month] pairs; defaults [2020 3] and [2020 6].
%
% The indicator marks calendar months. In direct projections it enters the
% regressions through targetDummy.m, i.e. on the dates of the TARGET (the
% months whose outcomes are absorbed), not on the conditioning date.
if nargin < 2 || isempty(firstMonth), firstMonth = [2020 3]; end
if nargin < 3 || isempty(lastMonth),  lastMonth  = [2020 6]; end
ym = 12 * year(Time(:)) + month(Time(:));
D = ym >= 12 * firstMonth(1) + firstMonth(2) & ym <= 12 * lastMonth(1) + lastMonth(2);
end
