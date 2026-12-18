%% Plot raw data, create scatterplots for univariate quantile regressions
% This script produces charts for the descriptive analysis presented in the
% following figures:
% - Figure 2. Raw Data.
% - Figure 3. Quantile Regressions.
% The charts are saved in the folder 'FigExploratory'.

%% Clear workspace, set file paths and graphics settings
clear
close all
clc

set(0, 'defaultAxesFontName', 'Times');
set(0, 'DefaultAxesFontSize', 15)
set(0, 'defaultAxesLineStyleOrder', '-|--|:', 'defaultLineLineWidth', 1.5)
setappdata(0, 'defaultAxesXTickFontSize', 1)
setappdata(0, 'defaultAxesYTickFontSize', 1)

rng(123, 'twister')

%These lines customize the appearance of plots:
%
%Font settings: Set the default font for axis labels to Times New Roman and the font size to 15.
%Line styles: Defines a repeating sequence of solid (-), dashed (--), and dotted (:) line styles for plots.
%Line width: Sets default line width to 1.5 for better visibility.
%Tick font sizes: Stores default font size values for X and Y axis ticks.

% Folder to store figures
FigSubFolder = 'RollFig';
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = 'RollTab';
if ~exist(TabFolder, 'dir')
    mkdir(TabFolder);
end

%Defines the folder where generated figures will be saved (FigSubFolder).
%Checks if the folder exists using exist(FigSubFolder, 'dir').
%If the folder doesnit exist, it creates one using mkdir(FigSubFolder).

% Load data and fix forecast settings
load('DataIP_GaR.mat', 'X', 'Time', 'Mnem')

%Loads the MATLAB .mat file DataIP_GaR.mat.
%Extracts three variables from the file:
%X → A matrix of data (likely containing macroeconomic variables).
%Time → A vector containing time stamps for the observations.
%Mnem → A list of mnemonic (short-form) variable names, which likely correspond to columns in X.

% Use 2004-2023 subsample
jtFirst = find(year(Time) == 2004 & month(Time) ==  1);
jtLast  = find(year(Time) == 2023 & month(Time) == 12);
Time = Time(jtFirst:jtLast);
X = X(jtFirst:jtLast, :);
clear('jtFirst', 'jtLast')

% Extract relevant data
Diff_IP = X(:, strcmp(Mnem, 'Diff_IP')); % Industrial Production Index (First Differences)
Diff_GP = X(:, strcmp(Mnem, 'Diff_GP')); % Gas Prices (First Differences)


q5 = quantile(Diff_IP,0.05);
q95 = quantile(Diff_IP,0.95);


%% Rolling Window Forecast

% Settings
H = [1, 3, 6, 12];          % Horizons to forecast (# of months ahead)

var_label = {'Intercept', 'Diff_GP', 'Diff_IP'};

nBoot = 1000;

window_size = 120;  % 12 months rolling

QQ = 0.05:0.05:0.95; % Quantiles to estimate in quantile regressions

plot_qs = [0.05, 0.50, 0.95]; % Quantiles with which perform quantile regression "quantreg"

% Indices for selected quantiles% Match indices robustly (avoid floating point issues)
[~, jq05] = min(abs(QQ - 0.05));
[~, jq50] = min(abs(QQ - 0.50));
[~, jq95] = min(abs(QQ - 0.95));

%Finds the indices in QQ that correspond to 0.05, 0.50, and 0.95 quantiles.
%These will be used later for quantile regression.

% Construct average growth rates
%y = X(:, strcmp(Mnem, 'Diff_IP')); %Extracts the column from X that corresponds to the mnemonic 'Diff_IP', which represents the difference (growth rate) of industrial production (IP)
%for h = H
%    %Yh(:, h) = y;
%    Yh(:, h) = filter(ones(1, h) / h, 1, y);
%    Yh(1:(h - 1), h) = NaN;
%end

raw_y = X(:, strcmp(Mnem, 'Diff_IP'));  % original series
Yh = NaN(length(raw_y), max(H));        % preallocate targets

% Compute h-step ahead target: y(t+h)
for h_iter = H
    Yh(1:end - h_iter, h_iter) = raw_y((1 + h_iter):end);
end

selectedH = [1, 3, 6, 12];
coef_by_quantile = struct();
coef_matrix = [];

% Computes moving averages of y over different forecast horizons (h).
% Uses a moving average filter:
% ones(1, h) / h creates a filter that takes the mean over h periods.
% filter(ones(1, h) / h, 1, y) applies this filter to smooth y. 

% Should I removed it since I want just raw data?

% The first (h-1) values are set to NaN because they don't have enough data to compute the moving average.

%% Figure 3: Quantile Regressions (multivariate)
% y-axis limits for scatter plots (these are horizon-dependent)
ylimsScatter = [NaN, NaN];

%% Prepare regressors
%y = Diff_IP;
%Z = [ones(length(y), 1), Diff_GP, Diff_IP];
%n_obs = length(y);



for h = H
    disp(['Rolling-window regressions for Horizon ', num2str(h)]);

    y = Yh(:, h);  % Now y is h-step ahead target
    Z = [ones(length(y), 1), Diff_GP, Diff_IP];
    n_obs = length(y);

    % Storage
    predictions_ols = NaN(n_obs, 1);
    predictions_q = NaN(n_obs, length(QQ));
    resultsTable = table([], [], [], [], [], [], [], 'VariableNames', ...
        {'Horizon','Quantile','Variable','Coefficient','SE','Pval','CI'});

    % Time-varying coefficients
    BQ_store = NaN(size(Z,2), length(QQ), n_obs);
    SE_store = NaN(size(Z,2), length(QQ), n_obs);

    for t = window_size:(n_obs - h)
        idx_est = (t - window_size + 1):t; % rolling window indices
        idx_forecast = t + h;              % out-of-sample forecast time

        Zh_window = Z(idx_est, :);
        yh_window = y(idx_est);

        % --------- OLS (rolling) ----------
        okOLS = all(isfinite([yh_window(:), Zh_window]), 2);   % skip rows with NaN (NGPI/NOPI burn-in)
        B2 = Zh_window(okOLS, :) \ yh_window(okOLS);
        predictions_ols(idx_forecast) = Z(idx_forecast,:) * B2;

        % Compute residuals/std errors
        res = yh_window(okOLS) - Zh_window(okOLS, :) * B2;
        n = sum(okOLS);
        k = size(Zh_window, 2);
        s2 = sum(res.^2)/(n - k);
        covB = s2 * inv(Zh_window(okOLS, :)' * Zh_window(okOLS, :));
        se_ols = sqrt(diag(covB));

        % Save final window’s OLS to table
        if t == (n_obs - h)
            for i = 1:length(var_label)
                ci_low = B2(i) - 1.96 * se_ols(i);
                ci_high = B2(i) + 1.96 * se_ols(i);
                ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
                t_stat = abs(B2(i)/se_ols(i));
                pval = 2*(1-tcdf(t_stat,n-k));
                row = {h,'OLS',var_label{i},B2(i),se_ols(i),pval,ci_str};
                resultsTable = [resultsTable; row];
            end
        end

        % --------- Quantile regressions (rolling) ----------
        for jq = 1:length(QQ)
            q = QQ(jq);
            bq = rq(Zh_window, yh_window, q);
            predictions_q(idx_forecast, jq) = Z(idx_forecast,:) * bq;

            % Bootstrap SE
            boot_samples = zeros(nBoot, size(Zh_window, 2));
            for b = 1:nBoot
                % Moving-block bootstrap (Kunsch 1989), block = max(12, h): h-step targets
                % are serially dependent, so iid resampling understates uncertainty.
                % Rows with NaN (e.g. the NGPI/NOPI burn-in) are excluded.
                idx = blockBootIdx(n, max(12, h), all(isfinite([yh_window(:), Zh_window]), 2));
                boot_Z = Zh_window(idx,:);
                boot_y = yh_window(idx);
                boot_samples(b,:) = rq(boot_Z, boot_y, q)';
            end
            se_boot = std(boot_samples);
            pvals = 2*(1-normcdf(abs(bq'./se_boot)));

            % Store for plotting
            BQ_store(:, jq, idx_forecast) = bq;
            SE_store(:, jq, idx_forecast) = se_boot';
        end
    end

    % ---- Store full rolling history into coef_by_quantile ----
    coef_by_quantile(h).QQ = QQ;
    coef_by_quantile(h).time = Time; % full timeline
    coef_by_quantile(h).coef_all = squeeze(BQ_store(2,:,:));  % GP coefficient (dim: quantile x time)
    coef_by_quantile(h).coef_ip_all = squeeze(BQ_store(3,:,:)); % IP coefficient
    coef_by_quantile(h).se_all = squeeze(SE_store(2,:,:));
    coef_by_quantile(h).ci_low_95 = coef_by_quantile(h).coef_all - 1.96 .* coef_by_quantile(h).se_all;
    coef_by_quantile(h).ci_high_95 = coef_by_quantile(h).coef_all + 1.96 .* coef_by_quantile(h).se_all;
    coef_by_quantile(h).ci_low_68 = coef_by_quantile(h).coef_all - 1.00 .* coef_by_quantile(h).se_all;
    coef_by_quantile(h).ci_high_68 = coef_by_quantile(h).coef_all + 1.00 .* coef_by_quantile(h).se_all;

    % Save table from final rolling window
    last_idx = n_obs - h;
    BQ_final = BQ_store(:,:,last_idx);
    SE_final = SE_store(:,:,last_idx);
    for jq = 1:length(QQ)
        q = QQ(jq);
        if ismember(round(q,4), round(plot_qs,4))
            bq = BQ_final(:,jq);
            se_boot = SE_final(:,jq);
            pvals = 2*(1-normcdf(abs(bq'./se_boot)));
            for i = 1:length(var_label)
                ci_low = bq(i) - 1.96 * se_boot(i);
                ci_high = bq(i) + 1.96 * se_boot(i);
                ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
                row = {h, q, var_label{i}, bq(i), se_boot(i), pvals(i), ci_str};
                resultsTable = [resultsTable; row];
            end
        end
    end

    disp(['Regression Results for Horizon ', num2str(h)]);
    disp(resultsTable);

    % Save table
    filename = fullfile(TabFolder, sprintf('QuantReg_Roll_H%d.csv', h));
    writetable(resultsTable, filename);

    % Use last rolling window's BQ to compute in-sample lines (for scatter plot)
    last_idx = n_obs - h;
    BQ = BQ_store(:,:,last_idx);
    SE_boot = SE_store(:,:,last_idx);

    % Forecast lines based on final window
    yhat_q05 = Z(1:last_idx,:) * BQ(:,jq05);
    yhat_q50 = Z(1:last_idx,:) * BQ(:,jq50);
    yhat_q95 = Z(1:last_idx,:) * BQ(:,jq95);
    yhat_ols = Z(1:last_idx,:) * (Z(last_idx-window_size+1:last_idx,:)\y(last_idx-window_size+1:last_idx));

    % Scatter plots using last window
    yh = y((h+1):end);
    Zh = Z(1:(end-h), :);

    [x_sorted, sortIdx] = sort(Zh(:, 2));
    x_range = [x_sorted(1); x_sorted(end)];
    if any(isnan(yhat_q05)) || any(isnan(yhat_q50)) || any(isnan(yhat_q95))
        warning('One or more quantile forecasts contain NaNs');
    end
    line_q05 = [yhat_q05(sortIdx(1)); yhat_q05(sortIdx(end))];
    line_q50 = [yhat_q50(sortIdx(1)); yhat_q50(sortIdx(end))];
    line_q95 = [yhat_q95(sortIdx(1)); yhat_q95(sortIdx(end))];
    line_ols = [yhat_ols(sortIdx(1)); yhat_ols(sortIdx(end))];

    f = figure;
    scatter(Zh(:, 2), yh, 50);
    box on; hold on;
    plot(x_range,line_q05,'-k',x_range,line_q50,'-r',x_range,line_q95,'-g',x_range,line_ols,'-b');
    hold off; axis tight;
    legend('Q5','Q50','Q95','OLS','Location','SouthEast');
    ylabel(['IP Index change ',num2str(h),' months ahead']);
    xlabel('Gas Price Change');
    filename = fullfile(FigSubFolder,['IPIvGasPrice_Roll_M',num2str(h),'.pdf']);
    printpdf(f,filename);

    f = figure;
    box on; hold on;
    % Predictive quantile time series (rolling forecasts)
    filename = fullfile(FigSubFolder, ['ModelFit_Roll_M', num2str(h), '_TS.pdf']);
    legendLocation = 'NorthWest';
    %PlotPredictiveTS(predictions_q, QQ, Time, predictions_ols, ...
    %    'filename', filename, ...
    %    'legendLocation', legendLocation);
    valid_idx = window_size:(length(y) - h);
    plot_time = Time(valid_idx + h);  % shift for forecast horizon
    realized_y = y(valid_idx + h);   % true y(t+h)
    %median_forecast = predictions_q(valid_idx, jq50);  % predicted y(t+h)   
    % Quantile forecast lines
    q05_forecast = predictions_q(valid_idx, jq05);
    q50_forecast = predictions_q(valid_idx, jq50);
    q95_forecast = predictions_q(valid_idx, jq95);

    % Mask to exclude NaNs
    valid_mask = ~isnan(q05_forecast) & ~isnan(q95_forecast);
    t = plot_time(valid_mask);
    lo = q05_forecast(valid_mask);
    hi = q95_forecast(valid_mask);
    % Fill using your structure
    p95 = fill([t' fliplr(t')], [lo' fliplr(hi')], ...
        [0.7 0.7 0.7], ...
        'FaceAlpha', 0.3, ...
        'EdgeColor', 'none', ...
        'DisplayName', '5–95% interval');    % --- Shaded area between 5th and 95th quantiles ---
   
    plot(plot_time, realized_y, '--b', 'DisplayName', 'Realized');
    plot(plot_time, q50_forecast, '-k', 'DisplayName', 'Median');
   
    legend('Location', legendLocation);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% Plot coefficients of Gas Price across quantiles for selected lags

for i = 1:length(selectedH)
    h = selectedH(i);
    coef = coef_by_quantile(h).coef;
    ci_low_95 = coef_by_quantile(h).ci_low_95;
    ci_high_95 = coef_by_quantile(h).ci_high_95;
    ci_low_68 = coef_by_quantile(h).ci_low_68;
    ci_high_68 = coef_by_quantile(h).ci_high_68;

    f = figure;
    hold on; box on;

    % Confidence band (gray fill)
    p95 = fill([QQ, fliplr(QQ)], [ci_low_95, fliplr(ci_high_95)], ...
        [0.7 0.7 0.7], 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'DisplayName', '95% CI');

    % 68% CI band
    p68 = fill([QQ, fliplr(QQ)], [ci_low_68, fliplr(ci_high_68)], ...
        [0.5 0.5 0.5], 'FaceAlpha', 0.4, 'EdgeColor', 'none', 'DisplayName', '68% CI');

    % Coefficient line in consistent color
    pline = plot(QQ, coef, '-r', 'LineWidth', 2, 'DisplayName', 'Value');

    % Zero line
    yline(0, '--k', 'LineWidth', 1);

    hold off;
    legend([pline, p68, p95], 'Value', '68% CI', '95% CI', 'Location', 'Best');

    xlabel('Quantile'); ylabel('Gas Price Coefficient');
    title(sprintf('Gas Price Coefficients at Quantile (H = %d)', h));

    filename = fullfile(FigSubFolder, sprintf('CoeffQuantile_H%d.pdf', h));
    printpdf(f, filename);
    clear('f', 'filename');

end

%% Plot coefficients of Gas Price for fixed quantiles across horizons
fixed_quantiles = plot_qs;

for i = 1:length(fixed_quantiles)
    q = fixed_quantiles(i);
    mask = abs(coef_matrix(:,2) - q) < 1e-6;
    h_vec = coef_matrix(mask, 1);
    coef = coef_matrix(mask, 3);
    
    ci_low_95 = coef_matrix(mask, 5);
    ci_high_95 = coef_matrix(mask, 6);
    ci_low_68 = coef_matrix(mask, 7);
    ci_high_68 = coef_matrix(mask, 8);

    f = figure;
    hold on; box on;
    p95 = fill([h_vec' fliplr(h_vec')], [ci_low_95' fliplr(ci_high_95')], ...
        [0.7 0.7 0.7], 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'DisplayName', '95% CI');

    p68 = fill([h_vec' fliplr(h_vec')], [ci_low_68' fliplr(ci_high_68')], ...
        [0.5 0.5 0.5], 'FaceAlpha', 0.4, 'EdgeColor', 'none', 'DisplayName', '68% CI');

    pline = plot(h_vec, coef, '-r', 'LineWidth', 2, 'DisplayName', 'Value'); % red line

    % Zero line
    yline(0, '--k', 'LineWidth', 1);

    hold off;
    legend([pline, p68, p95], 'Value', '68% CI', '95% CI', 'Location', 'Best');

    xlabel('Horizon'); ylabel('Gas Price Coefficient');
    title(sprintf('Gas Price Coefficients (Q %.2f)', q));
    filename = fullfile(FigSubFolder, sprintf('GasPriceCoeff_Q%.2f_vs_Horizon.pdf', q));
    printpdf(f, filename);
    clear f;

end

%% ROLLING FUNCTION

[coef_by_quantile, predictions_q, predictions_ols, BQ_final_store, coef_time_series] = run_rolling_forecast2( ...
    Yh, Diff_GP, Diff_IP, Time, H, QQ, plot_qs, window_size, nBoot, var_label, FigSubFolder, TabFolder);

%% PLOTS

plot_rolling_forecast2(coef_time_series, H, var_label, FigSubFolder);

%%

for i = 1:length(H)
    h = H(i);
    y = Yh(:, h);
    Z = [ones(length(y), 1), Diff_GP, Diff_IP];
    BQ = BQ_final_store(h).BQ;

    plot_rolling_forecast(Time, y, Z, ...
        predictions_q(h).values, predictions_ols(h).values, ...
        h, QQ, plot_qs, var_label, window_size, FigSubFolder, BQ);
end

%% NGPI ROLLING


% Folder to store figures
FigSubFolder = 'RollFig_NGPI';
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = 'RollTab_NGPI';
if ~exist(TabFolder, 'dir')
    mkdir(TabFolder);
end


% Load data and fix forecast settings
load('DataIP_GaR.mat', 'X', 'Time', 'Mnem')

% Use 2004-2023 subsample
jtFirst = find(year(Time) == 2004 & month(Time) ==  1);
jtLast  = find(year(Time) == 2023 & month(Time) == 12);
Time = Time(jtFirst:jtLast);
X = X(jtFirst:jtLast, :);
clear('jtFirst', 'jtLast')

% Extract relevant data
Diff_IP = X(:, strcmp(Mnem, 'Diff_IP')); % Industrial Production Index (First Differences)
Diff_GP = X(:, strcmp(Mnem, 'Diff_GP')); % Gas Prices (First Differences)

logGP = 100*log(X(:, strcmp(Mnem, 'GAS_PRICE')));

% Hamilton (1996) 12-month net price increase on p = 100*log(P), computed
% by netIncrease.m (single definition for the whole project). The first 12
% months have no full look-back window and are NaN, so they are excluded
% from estimation instead of entering as artificial zeros.
NGPI = netIncrease(X(:, strcmp(Mnem, 'GAS_PRICE')), 12);


%% Inference

var_label = {'Intercept', 'NGPI', 'Diff_IP'};


%Finds the indices in QQ that correspond to 0.05, 0.50, and 0.95 quantiles.
%These will be used later for quantile regression.

selectedH = [1:12];
coef_by_quantile = struct();
coef_matrix = [];

q5 = quantile(Diff_IP,0.05);
q95 = quantile(Diff_IP,0.95);


% Settings
H = [1, 3];          % Horizons to forecast (# of months ahead)


nBoot = 1000;

window_size = 120;  % 12 months rolling

QQ = 0.05:0.05:0.95; % Quantiles to estimate in quantile regressions

plot_qs = [0.05, 0.50, 0.95]; % Quantiles with which perform quantile regression "quantreg"

% Indices for selected quantiles% Match indices robustly (avoid floating point issues)
[~, jq05] = min(abs(QQ - 0.05));
[~, jq50] = min(abs(QQ - 0.50));
[~, jq95] = min(abs(QQ - 0.95));



raw_y = X(:, strcmp(Mnem, 'Diff_IP'));  % original series
Yh = NaN(length(raw_y), max(H));        % preallocate targets

% Compute h-step ahead target: y(t+h)
for h_iter = H
    Yh(1:end - h_iter, h_iter) = raw_y((1 + h_iter):end);
end

ylimsScatter = [NaN, NaN];


%% ROLLING FUNCTION

[coef_by_quantile, predictions_q, predictions_ols, BQ_final_store, coef_time_series] = run_rolling_forecast2( ...
    Yh, NGPI, Diff_IP, Time, H, QQ, plot_qs, window_size, nBoot, var_label, FigSubFolder, TabFolder);

%% PLOTS

plot_rolling_forecast2(coef_time_series, H, var_label, FigSubFolder);

%%

for i = 1:length(H)
    h = H(i);
    y = Yh(:, h);
    Z = [ones(length(y), 1), Diff_GP, Diff_IP];
    BQ = BQ_final_store(h).BQ;

    plot_rolling_forecast(Time, y, Z, ...
        predictions_q(h).values, predictions_ols(h).values, ...
        h, QQ, plot_qs, var_label, window_size, FigSubFolder, BQ);
end

%% BRENT PRICE

%
clear
close all
clc

set(0, 'defaultAxesFontName', 'Times');
set(0, 'DefaultAxesFontSize', 15)
set(0, 'defaultAxesLineStyleOrder', '-|--|:', 'defaultLineLineWidth', 1.5)
setappdata(0, 'defaultAxesXTickFontSize', 1)
setappdata(0, 'defaultAxesYTickFontSize', 1)

rng(123, 'twister')

%These lines customize the appearance of plots:
%
%Font settings: Set the default font for axis labels to Times New Roman and the font size to 15.
%Line styles: Defines a repeating sequence of solid (-), dashed (--), and dotted (:) line styles for plots.
%Line width: Sets default line width to 1.5 for better visibility.
%Tick font sizes: Stores default font size values for X and Y axis ticks.

% Folder to store figures
FigSubFolder = 'Roll_Fig_BP';
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = 'Roll_Tab_BP';
if ~exist(TabFolder, 'dir')
    mkdir(TabFolder);
end

%Defines the folder where generated figures will be saved (FigSubFolder).
%Checks if the folder exists using exist(FigSubFolder, 'dir').
%If the folder doesnit exist, it creates one using mkdir(FigSubFolder).

load('DataOIL.mat', 'X', 'Time', 'Mnem')

%Loads the MATLAB .mat file DataIP_GaR.mat.
%Extracts three variables from the file:
%X → A matrix of data (likely containing macroeconomic variables).
%Time → A vector containing time stamps for the observations.
%Mnem → A list of mnemonic (short-form) variable names, which likely correspond to columns in X.

% Use 2004-2023 subsample
jtFirst = find(year(Time) == 2004 & month(Time) ==  1);
jtLast  = find(year(Time) == 2023 & month(Time) == 12);
Time = Time(jtFirst:jtLast);
X = X(jtFirst:jtLast, :);
clear('jtFirst', 'jtLast')

% Extract relevant data
Diff_BP = X(:, strcmp(Mnem, 'Diff_BP')); % Industrial Production Index (First Differences)
BRENT_PRICE = X(:, strcmp(Mnem, 'BRENT_PRICE'));
% Load data and fix forecast settings
load('DataIP_GaR.mat', 'X', 'Time', 'Mnem')

%Loads the MATLAB .mat file DataIP_GaR.mat.
%Extracts three variables from the file:
%X → A matrix of data (likely containing macroeconomic variables).
%Time → A vector containing time stamps for the observations.
%Mnem → A list of mnemonic (short-form) variable names, which likely correspond to columns in X.

% Use 2004-2023 subsample
jtFirst = find(year(Time) == 2004 & month(Time) ==  1);
jtLast  = find(year(Time) == 2023 & month(Time) == 12);
Time = Time(jtFirst:jtLast);
X = X(jtFirst:jtLast, :);
clear('jtFirst', 'jtLast')

% Extract relevant data
Diff_IP = X(:, strcmp(Mnem, 'Diff_IP')); % Industrial Production Index (First Differences)
IP = X(:, strcmp(Mnem, 'IP'));

q5 = quantile(Diff_IP,0.05);
q95 = quantile(Diff_IP,0.95);


%% Rolling Window Forecast

% Settings
H = [1, 3];          % Horizons to forecast (# of months ahead)

var_label = {'Intercept', 'Diff_BP', 'Diff_IP'};

nBoot = 1000;

window_size = 120;  % 12 months rolling

QQ = 0.05:0.05:0.95; % Quantiles to estimate in quantile regressions

plot_qs = [0.05, 0.50, 0.95]; % Quantiles with which perform quantile regression "quantreg"

% Indices for selected quantiles% Match indices robustly (avoid floating point issues)
[~, jq05] = min(abs(QQ - 0.05));
[~, jq50] = min(abs(QQ - 0.50));
[~, jq95] = min(abs(QQ - 0.95));

%Finds the indices in QQ that correspond to 0.05, 0.50, and 0.95 quantiles.
%These will be used later for quantile regression.

% Construct average growth rates
%y = X(:, strcmp(Mnem, 'Diff_IP')); %Extracts the column from X that corresponds to the mnemonic 'Diff_IP', which represents the difference (growth rate) of industrial production (IP)
%for h = H
%    %Yh(:, h) = y;
%    Yh(:, h) = filter(ones(1, h) / h, 1, y);
%    Yh(1:(h - 1), h) = NaN;
%end

raw_y = X(:, strcmp(Mnem, 'Diff_IP'));  % original series
Yh = NaN(length(raw_y), max(H));        % preallocate targets

% Compute h-step ahead target: y(t+h)
for h_iter = H
    Yh(1:end - h_iter, h_iter) = raw_y((1 + h_iter):end);
end

selectedH = [1, 3, 6, 12];
coef_by_quantile = struct();
coef_matrix = [];

% Computes moving averages of y over different forecast horizons (h).
% Uses a moving average filter:
% ones(1, h) / h creates a filter that takes the mean over h periods.
% filter(ones(1, h) / h, 1, y) applies this filter to smooth y. 

% Should I removed it since I want just raw data?

% The first (h-1) values are set to NaN because they don't have enough data to compute the moving average.

%% Figure 3: Quantile Regressions (multivariate)
% y-axis limits for scatter plots (these are horizon-dependent)
ylimsScatter = [NaN, NaN];

%% ROLLING FUNCTION

[coef_by_quantile, predictions_q, predictions_ols, BQ_final_store, coef_time_series] = run_rolling_forecast2( ...
    Yh, Diff_BP, Diff_IP, Time, H, QQ, plot_qs, window_size, nBoot, var_label, FigSubFolder, TabFolder);

%% PLOTS

plot_rolling_forecast2(coef_time_series, H, var_label, FigSubFolder);

%%

for i = 1:length(H)
    h = H(i);
    y = Yh(:, h);
    Z = [ones(length(y), 1), Diff_GP, Diff_IP];
    BQ = BQ_final_store(h).BQ;

    plot_rolling_forecast(Time, y, Z, ...
        predictions_q(h).values, predictions_ols(h).values, ...
        h, QQ, plot_qs, var_label, window_size, FigSubFolder, BQ);
end
