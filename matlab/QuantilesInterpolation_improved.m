function [lc,sc,sh,df] = QuantilesInterpolation_improved(qqTarg,QQ,lc0,sc0,sh0,Qmatch,df_range)
%% QuantilesInterpolation_improved: Enhanced version with better fitting parameters
% 
% This is an improved version of QuantilesInterpolation with expanded bounds
% and better optimization settings for improved fitting.
%
% Optional Qmatch: quantile levels to match. Default: ALL levels in QQ
% (5,10,...,95 in this project). Matching the full set by least squares
% identifies the degrees of freedom much better than 4-7 quantiles, where df
% trades off against the scale.
% Optional df_range: integer grid for the degrees of freedom (default 2:20).
% A floor such as 5:20 distorts the quantile fit; use it only as a
% robustness check.
% Pass [] for lc0, sc0, sh0 (and Qmatch) to use the defaults.
%
% Quantile crossing: if the target quantiles are not monotone they are
% rearranged (sorted) before matching, as in Chernozhukov, Fernandez-Val and
% Galichon (2010, Econometrica). Sorting leaves non-crossed vectors unchanged.
qqTarg = qqTarg(:)';
if any(diff(qqTarg) < 0)
    qqTarg = sort(qqTarg);
end

%% Set bounds and options for optimization (IMPROVED)
%     location  scale  shape
LB = [    -100,     0,  -100];  % Very wide lower bounds
UB = [     100,   200,   100];  % Very wide upper bounds

options =  optimset('MaxFunEvals', 50000,...  % More function evaluations
                    'MaxIter', 50000,...     % More iterations
                    'TolX', 1e-10,...         % Higher precision
                    'TolCon', 1e-10,...       % Higher precision
                    'Display', 'off',...     % Set to 'iter' to see progress
                    'Algorithm', 'trust-region-reflective',...  % Best algorithm for lsqnonlin
                    'LargeScale', 'on');

%% Locate target quantiles
[~, jq50] = min(abs(QQ - 0.50));
[~, jq25] = min(abs(QQ - 0.25));
[~, jq75] = min(abs(QQ - 0.75));
[~, jq05] = min(abs(QQ - 0.05));
[~, jq95] = min(abs(QQ - 0.95));

%% Set initial conditions for optimization (if not provided)
if nargin < 3 || isempty(lc0) || isempty(sc0) || isempty(sh0)
    iqn = norminv(0.75) - norminv(0.25);    
    % Starting values from the fitted median and interquartile range of the
    % conditional quantiles (as in Adrian, Boyarchenko and Giannone, 2019).
    % The previous version took percentiles of the vector of quantiles,
    % which is not the IQR of the predictive distribution.
    lc0 = qqTarg(jq50);
    sc0 = (qqTarg(jq75) - qqTarg(jq25)) / iqn;
    sh0 = 0;

    % Add bounds checking
    lc0 = max(min(lc0, 10), -10);  % Constrain initial location
    sc0 = max(min(sc0, 20), 0.1);  % Constrain initial scale
end

% Initial conditions
X0 = [lc0, sc0, sh0];

% Indices of target quantiles
% Enhanced quantile set for better distribution fitting
% Default: match every estimated quantile (5,10,...,95), not only 7
Select = 1:numel(QQ);
if nargin >= 6 && ~isempty(Qmatch)
    Select = arrayfun(@(q) find(abs(QQ - q) == min(abs(QQ - q)), 1), Qmatch);
end

% Alternative quantile sets (uncomment one of these for different data types):
% For extreme tail data (financial crises, etc.):
% Select = [jq01, jq05, jq10, jq25, jq75, jq90, jq95, jq99];  % Requires adding jq01, jq99 above

% For central data focus (stable periods):
% Select = [jq10, jq25, jq50, jq75, jq90];

% For asymmetric data (skewed distributions):
% Select = [jq05, jq10, jq25, jq30, jq70, jq75, jq90, jq95];  % Requires adding jq30, jq70 above

% Estimate approximation error for each possible value of the degrees of
% freedom parameter, optimizing over the other three continuous-valued
% parameters.
% For economic/financial data, focus on moderate tail heaviness (skip df=1)
if nargin < 7 || isempty(df_range)
    df_range = 2:20;  % no floor by default
end
par = NaN(length(df_range), 3);
ssq = NaN(length(df_range), 1);
for i = 1:length(df_range)
    df = df_range(i);
    [par(i, :), ssq(i)] = lsqnonlin(@(x) qqTarg(Select) - qskt(QQ(Select), x(1), x(2), x(3), df),...
                                      X0(1:3), LB, UB, options);
end
% Find degree of freedom value that provides the best fit, along with the
% three other parameters.
X = NaN(1, 4);
[~, best_idx] = min(ssq);
X(4) = df_range(best_idx);  % Convert back to actual df value
X(1:3) = par(best_idx, :);

lc = X(1);
sc = X(2);
sh = X(3);
df = X(4);
