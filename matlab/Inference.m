%% Estimate quantile regression coefficients and bootstrap bands
% This script produces charts of estimated quantile regression coefficients
% with bootstrapped confidence bands for the following figure:
% - Figure 4. Estimated Quantile Regression Coefficients.
% 
% From the replication files for:
% Tobias Adrian, Nina Boyarchenko, and Domenico Giannone (2018):
% "Vulnerable Growth," American Economic Review.
%% Clear workspace, set file paths and graphics settings
clear
close all
clc

set(0, 'defaultAxesFontName', 'Times');
set(0, 'DefaultAxesFontSize',15)
set(0, 'defaultAxesLineStyleOrder', '-|--|:', 'defaultLineLineWidth', 1.5)
setappdata(0, 'defaultAxesXTickFontSize', 1)
setappdata(0, 'defaultAxesYTickFontSize', 1)

% Folder to store figures
FigSubFolder = 'FigInference';
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

%% Load data and fix forecast settings
load('DataIP_GaR.mat', 'X', 'Time', 'Mnem')
% Use 2004-2023 subsample
jtFirst = find(year(Time) == 2004 & month(Time) ==  1);
jtLast  = find(year(Time) == 2023 & month(Time) == 12);
Time = Time(jtFirst:jtLast);
X = X(jtFirst:jtLast, :);
clear('jtFirst', 'jtLast')

% Forecast settings
H = [1:1:12];          % Horizons to forecast (# of months ahead)
QQ = 0.05:0.05:0.95; % Quantiles to estimate in quantile regressions

% Construct average growth rates
y = X(:, strcmp(Mnem, 'Diff_IP'));
for h = H
    %Yh(:, h) = y;
    Yh(:, h) = filter(ones(1, h) / h, 1, y);
    Yh(1:(h - 1), h) = NaN;
end

% Bootstrap settings
nDrawsBoot = 1000; % number of bootstrap replications
nLagsBootVAR = 12;  % number of lags to use in approximating VAR

%% Estimate quantile regressions, generate bootstrapped confidence bands
% Quantile regressions include both IPI and Gas Prices
Res = QRboot(X(:, strcmp(Mnem, 'Diff_GP')), y, H, 1, QQ,...
             nDrawsBoot, nLagsBootVAR);

% Calls the QRboot function, which estimates quantile regressions and computes bootstrapped confidence bands.
% Inputs:
% Regressor: X(:, strcmp(Mnem, 'Diff_Gas_Price')) → First differences of Gas Prices.
% Response variable: y → Industrial Production growth.
% H: Forecast horizons (1-month and 3-months ahead predictions).
% 1: Indicates whether to include an intercept.
% QQ: Quantiles to estimate (5th, 50th, and 95th percentiles).
% nDrawsBoot: Number of bootstrap replications (e.g. 1000).
% nLagsBootVAR: Number of lags in the VAR bootstrap model (e.g. 4).

% Plot results for coefficients on Gas Prices and IPI
for j = 2

    % Iterates over two regressors:
    % j = 2 → Gas Prices.
    % j = 3 → Industrial Production (IPI).
    % The script extracts the estimated quantile regression coefficients for each.

    % j denotes the column index within the matrix of regressors for the
    % regressor of interest (either Gas Price or IPI)
    switch j
        case 2
    regressorName = 'Diff_GP';
    ylims = [-0.05, 0.05];
        case 3
            regressorName = 'Diff_IP';
            ylims = [-0.7, 0.7];
    end

    % Uses a switch-case to assign:
    % Regressor name (Diff_Gas_Price or Diff_IP) → Used for labeling and saving plots.
    % y-axis limits ([-1.0, 1.0]) → Ensures consistency across plots.

    for h = H % Loops over forecast horizons (H = [1, 3] → 1-month and 3-months forecasts).
        BQ  = Res.BQ(j, :, h);
        B2  = Res.B2(j, h);
        bBQ = squeeze(Res.bBQ(j, :, h, :));
        bB2 = squeeze(Res.bB2(j, h, :));
        QQ = Res.QQ;

        % BQ: Estimated quantile regression coefficients for j at horizon h.
        % B2: Estimated OLS regression coefficient.
        % bBQ: Bootstrapped quantile regression estimates.
        % bB2: Bootstrapped OLS estimates.
        % QQ: Quantiles used for estimation.

        filename = fullfile(FigSubFolder, ['IPv', regressorName, '_coefs_M', num2str(h), '.pdf']);
        PlotQRbands(BQ, bBQ, B2, bB2, QQ,...
                    'ylims', ylims, 'filename', filename);
    end
end