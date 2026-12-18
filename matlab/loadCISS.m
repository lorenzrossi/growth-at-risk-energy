function C = loadCISS(Time, area)
%% loadCISS: ECB Composite Indicator of Systemic Stress aligned to Time
%
% Reads DataCISS.csv (monthly averages of the daily ECB series
% CISS.D.<area>.Z0Z.4F.EC.SS_CIN.IDX) and returns the values for the months
% in Time. area is 'EA' (euro area, default), 'DE', 'FR' or 'IT'. Errors if
% a month in Time has no CISS value, so the samples always line up.
if nargin < 2 || isempty(area), area = 'EA'; end
M = csvread('DataCISS.csv', 1, 0);    % columns: year, month, EA, DE, FR, IT (header skipped)
cols = {'EA', 'DE', 'FR', 'IT'};
jc = find(strcmp(cols, area));
if isempty(jc), error('loadCISS: unknown area %s', area); end
ymC = 12 * M(:, 1) + M(:, 2);
ymT = 12 * year(Time(:)) + month(Time(:));
[found, loc] = ismember(ymT, ymC);
if ~all(found)
    error('loadCISS: no CISS value for %d month(s) of the sample', sum(~found));
end
C = M(loc, 2 + jc);
end
