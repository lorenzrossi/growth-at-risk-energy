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
FigSubFolder = 'FigExploratory_OilShock';
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = 'TabExploratory_OilShock';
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
OilSurprise = X(:, strcmp(Mnem, 'OilSurprise')); % Industrial Production Index (First Differences)
OilNewsShock = X(:, strcmp(Mnem, 'OilNewsShock')); % Gas Prices (First Differences)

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


%% Inference

% Settings
H = [1:12];          % Horizons to forecast (# of months ahead)
QQ = 0.05:0.05:0.95; % Quantiles to estimate in quantile regressions

plot_qs = [0.0500, 0.5000, 0.9500]; % Quantiles with which perform quantile regression "quantreg"

var_label = {'Intercept', 'OilSurprise', 'Diff_IP'};

nBoot = 1000;

%
%H = [1, 3]: Forecast horizons (e.g., 1-month and 3-month predictions).
%QQ = 0.05:0.50:0.95: The set of quantiles to estimate (0.05, 0.10, etc.).

% Indices for selected quantiles
[~, jq05] = min(abs(QQ - 0.05));
[~, jq25] = min(abs(QQ - 0.25));
[~, jq50] = min(abs(QQ - 0.50));
[~, jq75] = min(abs(QQ - 0.75));
[~, jq95] = min(abs(QQ - 0.95));

%Finds the indices in QQ that correspond to 0.05, 0.50, and 0.95 quantiles.
%These will be used later for quantile regression.

% Construct average growth rates
y = X(:, strcmp(Mnem, 'Diff_IP')); %Extracts the column from X that corresponds to the mnemonic 'Diff_IP', which represents the difference (growth rate) of industrial production (IP)
for h = H
    %Yh(:, h) = y;
    Yh(:, h) = filter(ones(1, h) / h, 1, y);
    Yh(1:(h - 1), h) = NaN;
end

selectedH = [1:12];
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
%    -0.3,  0.3;
%    -0.3,  0.3; % Replace NaN with reasonable limits
%    -0.3,  0.3;
%];
%
% Defines pre-set y-axis limits for scatter plots based on different forecast horizons.
% If the values are NaN (missing), the script automatically determines y-axis limits later.


for h = H % The script iterates over different forecast horizons (1-month, 2-months, ..., 12-months forecasts).
    
    % Regression Table
    varNames = {'Horizon', 'Quantile', 'Variable', 'Coefficient', 'SE', 'Pval', 'CI'};
    resultsTable = table([], [], [], [], [], [], [], 'VariableNames', varNames);

    % Build Y and Z matrices
    yh = y((h + 1):end);
    Z = [ones(length(y), 1), OilSurprise, Diff_IP];
    Zh = Z(1:(end - h), :);

    % OLS Regression
    B2 = Zh \ yh;
    Y2 = [NaN(h, 1); Zh * B2];

    % Manual Std Errors
    n = size(Zh, 1);
    k = size(Zh, 2);
    residuals = yh - Zh * B2;
    s2 = sum(residuals .^ 2) / (n - k);
    covB = s2 * inv(Zh' * Zh);
    se_ols = sqrt(diag(covB));

    for i = 1:length(var_label)
        ci_low = B2(i) - 1.96 * se_ols(i);
        ci_high = B2(i) + 1.96 * se_ols(i);
        ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
        t_stat = abs(B2(i) / se_ols(i));
        pval = 2 * (1 - tcdf(t_stat, n - k));
        stars = ''; if pval < 0.01, stars = '***'; elseif pval < 0.05, stars = '**'; elseif pval < 0.1, stars = '*'; end
        row = {h, 'OLS', var_label{i}, B2(i), se_ols(i), pval, ci_str};
        resultsTable = [resultsTable; row];
    end


    % Unified Quantile Regression + Bootstrap
    %resultsTable = table([], [], [], [], [], [], [], 'VariableNames', {'Horizon', 'Quantile', 'Variable', 'Coefficient', 'SE', 'Pval', 'CI'});

    BQ = zeros(k, length(QQ));
    SE_boot = zeros(k, length(QQ));

    for jq = 1:length(QQ)
        q = QQ(jq);
        BQ(:, jq) = rq(Zh, yh, q);
        YQ(:, jq) = [NaN(h, 1); Zh * BQ(:, jq)];

        % Bootstrap
        boot_samples = zeros(nBoot, size(Zh, 2));
        for b = 1:nBoot
            % Moving-block bootstrap (Kunsch 1989), block = max(12, h): h-step targets
            % are serially dependent, so iid resampling understates uncertainty.
            % Rows with NaN (e.g. the NGPI/NOPI burn-in) are excluded.
            idx = blockBootIdx(n, max(12, h), all(isfinite([yh(:), Zh]), 2));
            Zh_boot = Zh(idx, :);
            yh_boot = yh(idx);
            bq_boot = rq(Zh_boot, yh_boot, q);
            boot_samples(b, :) = bq_boot';
        end

        cov_q = cov(boot_samples);
        se_boot = std(boot_samples);
        pvals = 2 * (1 - normcdf(abs(BQ(:, jq)' ./ se_boot)));
        SE_boot(:, jq) = se_boot';

     if ismember(round(q, 4), round(plot_qs, 4))
        for i = 1:length(var_label)
                ci_low = BQ(i, jq) - 1.96 * se_boot(i);
                ci_high = BQ(i, jq) + 1.96 * se_boot(i);
                ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
                stars = ''; if pvals(i) < 0.01, stars = '***'; elseif pvals(i) < 0.05, stars = '**'; elseif pvals(i) < 0.1, stars = '*'; end
                row = {h, q, var_label{i}, BQ(i, jq), se_boot(i), pvals(i), ci_str};
                resultsTable = [resultsTable; row];
         end
     end

    % Save bootstrap covariances for CI bands (plots)
    cov_q_all{jq} = cov_q;

    end

    disp(['Regression Results for Horizon ', num2str(h)]);
    disp(resultsTable);

    filename = fullfile(TabFolder, sprintf('QuantReg_H%d.csv', h));
    writetable(resultsTable, filename);
    
    
    % Store coefficients for plotting
    if ismember(h, selectedH)
        coef_by_quantile(h).QQ = QQ;
        coef_by_quantile(h).coef = BQ(2, :); % NGPI
        coef_by_quantile(h).coef_ip = BQ(3, :);      % Diff_IP
        %coef_by_quantile(h).coef_ngpi = BQ(4, :);    %
        coef_by_quantile(h).se = SE_boot(2, :);
        coef_by_quantile(h).ci_low_95 = BQ(2, :) - 1.96 * SE_boot(2, :);
        coef_by_quantile(h).ci_high_95 = BQ(2, :) + 1.96 * SE_boot(2, :);
        coef_by_quantile(h).ci_low_68 = BQ(2, :) - 1.00 * SE_boot(2, :);
        coef_by_quantile(h).ci_high_68 = BQ(2, :) + 1.00 * SE_boot(2, :);
        coef_by_quantile(h).se_ip = SE_boot(3, :);
        coef_by_quantile(h).ci_low_ip = BQ(3, :) - 1.96 * SE_boot(3, :);
        coef_by_quantile(h).ci_high_ip = BQ(3, :) + 1.96 * SE_boot(3, :);
        %coef_by_quantile(h).se_ngpi = SE_boot(4, :);
        %coef_by_quantile(h).ci_low_ngpi = BQ(4, :) - 1.96 * SE_boot(4, :);
        %coef_by_quantile(h).ci_high_ngpi = BQ(4, :) + 1.96 * SE_boot(4, :);
    end

    for q = plot_qs
        [~, jq] = min(abs(QQ - q));
        coef_val = BQ(2, jq);
        se_val = SE_boot(2, jq);
        ci_low_95 = coef_val - 1.96 * se_val;
        ci_high_95 = coef_val + 1.96 * se_val;
        ci_low_68 = coef_val - 1.00 * se_val;
        ci_high_68 = coef_val + 1.00 * se_val;
        coef_matrix = [coef_matrix; h, q, coef_val, se_val, ci_low_95, ci_high_95, ci_low_68, ci_high_68];
    end

    % In-sample predictions
    yhat_q05 = Zh * BQ(:, jq05);
    yhat_q50 = Zh * BQ(:, jq50);
    yhat_q95 = Zh * BQ(:, jq95);
    yhat_ols = Zh * B2;

    %% NGPI plot: Straight lines: first to last sorted by X
    [x_sorted, sortIdx] = sort(Zh(:, 2));
    x_range = [x_sorted(1); x_sorted(end)];
    line_q05 = [yhat_q05(sortIdx(1)); yhat_q05(sortIdx(end))];
    line_q50 = [yhat_q50(sortIdx(1)); yhat_q50(sortIdx(end))];
    line_q95 = [yhat_q95(sortIdx(1)); yhat_q95(sortIdx(end))];
    line_ols = [yhat_ols(sortIdx(1)); yhat_ols(sortIdx(end))];

    f = figure;
    scatter(Zh(:, 2), yh, 50);
    box on; hold on;
    p1 = plot(x_range, line_q05, '-k', ...
              x_range, line_q50, '-r', ...
              x_range, line_q95, '-g', ...
              x_range, line_ols, '-b');
    hold off; axis tight;

    if h > size(ylimsScatter, 1) || any(isnan(ylimsScatter(h, :)))
        yl = [min(yh), max(yh)];
    else
        yl = ylimsScatter(h, :);
    end
    ylim(yl);

    legend(p1, 'Q5', 'Q50', 'Q95', 'OLS', 'Location', 'SouthEast');
    if h == 1
        ylabel('IP Index change 1 month ahead');
    else
        ylabel(['IP Index change ', num2str(h), ' months ahead']);
    end
    xlabel('Oil Surprise');
    filename = fullfile(FigSubFolder, ['IPIvNOPI_M', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename');

    %%% NGPI Plot: Straight lines: first to last sorted by X
    %[x_sorted, sortIdx] = sort(Zh(:, 2));
    %x_range = [x_sorted(1); x_sorted(end)];
    %line_q05 = [yhat_q05(sortIdx(1)); yhat_q05(sortIdx(end))];
    %line_q50 = [yhat_q50(sortIdx(1)); yhat_q50(sortIdx(end))];
    %line_q95 = [yhat_q95(sortIdx(1)); yhat_q95(sortIdx(end))];
    %line_ols = [yhat_ols(sortIdx(1)); yhat_ols(sortIdx(end))];
%
    %f = figure;
    %scatter(Zh(:, 2), yh, 50);
    %box on; hold on;
    %p1 = plot(x_range, line_q05, '-k', ...
    %          x_range, line_q50, '-r', ...
    %          x_range, line_q95, '-g', ...
    %          x_range, line_ols, '-b');
    %hold off; axis tight;
%
    %if h > size(ylimsScatter, 1) || any(isnan(ylimsScatter(h, :)))
    %    yl = [min(yh), max(yh)];
    %else
    %    yl = ylimsScatter(h, :);
    %end
    %ylim(yl);
%
    %legend(p1, 'Q5', 'Q50', 'Q95', 'OLS', 'Location', 'SouthEast');
    %if h == 1
    %    ylabel('IP Index change 1 month ahead');
    %else
    %    ylabel(['IP Index change ', num2str(h), ' months ahead']);
    %end
    %xlabel('Net Gas Price Increase');
    %filename = fullfile(FigSubFolder, ['IPIvNGPI_M', num2str(h), '.pdf']);
    %printpdf(f, filename);
    %clear('f', 'filename');


    %% Plot predictive quantile time series (area bands + actual + median)
    filename = fullfile(FigSubFolder, ['ModelFit_M', num2str(h), '_TS.pdf']);
    legendLocation = 'NorthWest';
    PlotPredictiveTS(YQ, QQ, Time, Y2(:, 1), ...
        'filename', filename, ...
        'legendLocation', legendLocation);

    clear filename legendLocation

end


%% Plot coefficients of NGPI across quantiles for selected lags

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

    xlabel('Quantile'); ylabel('Oil Surprise Coefficient');
    title(sprintf('Oil Surprise at Quantile (H = %d)', h));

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

    plot(h_vec, coef, '-r', 'LineWidth', 2, 'DisplayName', 'Value'); % red line

    % Zero line
    yline(0, '--k', 'LineWidth', 1);

    hold off;
    legend([pline, p68, p95], 'Value', '68% CI', '95% CI', 'Location', 'Best');

    xlabel('Horizon'); ylabel('Oil Surprise Coefficient');
    title(sprintf('Oil Surprise Coefficients (Q %.2f)', q));
    filename = fullfile(FigSubFolder, sprintf('OilSurpriseCoeff_Q%.2f_vs_Horizon.pdf', q));
    printpdf(f, filename);
    clear f;

end


%% OIL NEWS SHOCK %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


% Folder to store figures
FigSubFolder = 'FigExploratory_OilNews';
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = 'TabExploratory_OilNews';
if ~exist(TabFolder, 'dir')
    mkdir(TabFolder);
end

%% Inference

% Settings
H = [1:12];          % Horizons to forecast (# of months ahead)
QQ = 0.05:0.05:0.95; % Quantiles to estimate in quantile regressions

plot_qs = [0.0500, 0.5000, 0.9500]; % Quantiles with which perform quantile regression "quantreg"

var_label = {'Intercept', 'OilNewsShock', 'Diff_IP'};

nBoot = 1000;

%
%H = [1, 3]: Forecast horizons (e.g., 1-month and 3-month predictions).
%QQ = 0.05:0.50:0.95: The set of quantiles to estimate (0.05, 0.10, etc.).

% Indices for selected quantiles
[~, jq05] = min(abs(QQ - 0.05));
[~, jq25] = min(abs(QQ - 0.25));
[~, jq50] = min(abs(QQ - 0.50));
[~, jq75] = min(abs(QQ - 0.75));
[~, jq95] = min(abs(QQ - 0.95));

%Finds the indices in QQ that correspond to 0.05, 0.50, and 0.95 quantiles.
%These will be used later for quantile regression.

% Construct average growth rates
y = X(:, strcmp(Mnem, 'Diff_IP')); %Extracts the column from X that corresponds to the mnemonic 'Diff_IP', which represents the difference (growth rate) of industrial production (IP)
for h = H
    %Yh(:, h) = y;
    Yh(:, h) = filter(ones(1, h) / h, 1, y);
    Yh(1:(h - 1), h) = NaN;
end

selectedH = [1:12];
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
%    -0.3,  0.3;
%    -0.3,  0.3; % Replace NaN with reasonable limits
%    -0.3,  0.3;
%];
%
% Defines pre-set y-axis limits for scatter plots based on different forecast horizons.
% If the values are NaN (missing), the script automatically determines y-axis limits later.


for h = H % The script iterates over different forecast horizons (1-month, 2-months, ..., 12-months forecasts).
    
    % Regression Table
    varNames = {'Horizon', 'Quantile', 'Variable', 'Coefficient', 'SE', 'Pval', 'CI'};
    resultsTable = table([], [], [], [], [], [], [], 'VariableNames', varNames);

    % Build Y and Z matrices
    yh = y((h + 1):end);
    Z = [ones(length(y), 1), OilNewsShock, Diff_IP];
    Zh = Z(1:(end - h), :);

    % OLS Regression
    B2 = Zh \ yh;
    Y2 = [NaN(h, 1); Zh * B2];

    % Manual Std Errors
    n = size(Zh, 1);
    k = size(Zh, 2);
    residuals = yh - Zh * B2;
    s2 = sum(residuals .^ 2) / (n - k);
    covB = s2 * inv(Zh' * Zh);
    se_ols = sqrt(diag(covB));

    for i = 1:length(var_label)
        ci_low = B2(i) - 1.96 * se_ols(i);
        ci_high = B2(i) + 1.96 * se_ols(i);
        ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
        t_stat = abs(B2(i) / se_ols(i));
        pval = 2 * (1 - tcdf(t_stat, n - k));
        stars = ''; if pval < 0.01, stars = '***'; elseif pval < 0.05, stars = '**'; elseif pval < 0.1, stars = '*'; end
        row = {h, 'OLS', var_label{i}, B2(i), se_ols(i), pval, ci_str};
        resultsTable = [resultsTable; row];
    end


    % Unified Quantile Regression + Bootstrap
    %resultsTable = table([], [], [], [], [], [], [], 'VariableNames', {'Horizon', 'Quantile', 'Variable', 'Coefficient', 'SE', 'Pval', 'CI'});

    BQ = zeros(k, length(QQ));
    SE_boot = zeros(k, length(QQ));

    for jq = 1:length(QQ)
        q = QQ(jq);
        BQ(:, jq) = rq(Zh, yh, q);
        YQ(:, jq) = [NaN(h, 1); Zh * BQ(:, jq)];

        % Bootstrap
        boot_samples = zeros(nBoot, size(Zh, 2));
        for b = 1:nBoot
            % Moving-block bootstrap (Kunsch 1989), block = max(12, h): h-step targets
            % are serially dependent, so iid resampling understates uncertainty.
            % Rows with NaN (e.g. the NGPI/NOPI burn-in) are excluded.
            idx = blockBootIdx(n, max(12, h), all(isfinite([yh(:), Zh]), 2));
            Zh_boot = Zh(idx, :);
            yh_boot = yh(idx);
            bq_boot = rq(Zh_boot, yh_boot, q);
            boot_samples(b, :) = bq_boot';
        end

        cov_q = cov(boot_samples);
        se_boot = std(boot_samples);
        pvals = 2 * (1 - normcdf(abs(BQ(:, jq)' ./ se_boot)));
        SE_boot(:, jq) = se_boot';

     if ismember(round(q, 4), round(plot_qs, 4))
        for i = 1:length(var_label)
                ci_low = BQ(i, jq) - 1.96 * se_boot(i);
                ci_high = BQ(i, jq) + 1.96 * se_boot(i);
                ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
                stars = ''; if pvals(i) < 0.01, stars = '***'; elseif pvals(i) < 0.05, stars = '**'; elseif pvals(i) < 0.1, stars = '*'; end
                row = {h, q, var_label{i}, BQ(i, jq), se_boot(i), pvals(i), ci_str};
                resultsTable = [resultsTable; row];
         end
     end

    % Save bootstrap covariances for CI bands (plots)
    cov_q_all{jq} = cov_q;

    end

    disp(['Regression Results for Horizon ', num2str(h)]);
    disp(resultsTable);

    filename = fullfile(TabFolder, sprintf('QuantReg_H%d.csv', h));
    writetable(resultsTable, filename);
    
    
    % Store coefficients for plotting
    if ismember(h, selectedH)
        coef_by_quantile(h).QQ = QQ;
        coef_by_quantile(h).coef = BQ(2, :); % NGPI
        coef_by_quantile(h).coef_ip = BQ(3, :);      % Diff_IP
        %coef_by_quantile(h).coef_ngpi = BQ(4, :);    %
        coef_by_quantile(h).se = SE_boot(2, :);
        coef_by_quantile(h).ci_low_95 = BQ(2, :) - 1.96 * SE_boot(2, :);
        coef_by_quantile(h).ci_high_95 = BQ(2, :) + 1.96 * SE_boot(2, :);
        coef_by_quantile(h).ci_low_68 = BQ(2, :) - 1.00 * SE_boot(2, :);
        coef_by_quantile(h).ci_high_68 = BQ(2, :) + 1.00 * SE_boot(2, :);
        coef_by_quantile(h).se_ip = SE_boot(3, :);
        coef_by_quantile(h).ci_low_ip = BQ(3, :) - 1.96 * SE_boot(3, :);
        coef_by_quantile(h).ci_high_ip = BQ(3, :) + 1.96 * SE_boot(3, :);
        %coef_by_quantile(h).se_ngpi = SE_boot(4, :);
        %coef_by_quantile(h).ci_low_ngpi = BQ(4, :) - 1.96 * SE_boot(4, :);
        %coef_by_quantile(h).ci_high_ngpi = BQ(4, :) + 1.96 * SE_boot(4, :);
    end

    for q = plot_qs
        [~, jq] = min(abs(QQ - q));
        coef_val = BQ(2, jq);
        se_val = SE_boot(2, jq);
        ci_low_95 = coef_val - 1.96 * se_val;
        ci_high_95 = coef_val + 1.96 * se_val;
        ci_low_68 = coef_val - 1.00 * se_val;
        ci_high_68 = coef_val + 1.00 * se_val;
        coef_matrix = [coef_matrix; h, q, coef_val, se_val, ci_low_95, ci_high_95, ci_low_68, ci_high_68];
    end

    % In-sample predictions
    yhat_q05 = Zh * BQ(:, jq05);
    yhat_q50 = Zh * BQ(:, jq50);
    yhat_q95 = Zh * BQ(:, jq95);
    yhat_ols = Zh * B2;

    %% NGPI plot: Straight lines: first to last sorted by X
    [x_sorted, sortIdx] = sort(Zh(:, 2));
    x_range = [x_sorted(1); x_sorted(end)];
    line_q05 = [yhat_q05(sortIdx(1)); yhat_q05(sortIdx(end))];
    line_q50 = [yhat_q50(sortIdx(1)); yhat_q50(sortIdx(end))];
    line_q95 = [yhat_q95(sortIdx(1)); yhat_q95(sortIdx(end))];
    line_ols = [yhat_ols(sortIdx(1)); yhat_ols(sortIdx(end))];

    f = figure;
    scatter(Zh(:, 2), yh, 50);
    box on; hold on;
    p1 = plot(x_range, line_q05, '-k', ...
              x_range, line_q50, '-r', ...
              x_range, line_q95, '-g', ...
              x_range, line_ols, '-b');
    hold off; axis tight;

    if h > size(ylimsScatter, 1) || any(isnan(ylimsScatter(h, :)))
        yl = [min(yh), max(yh)];
    else
        yl = ylimsScatter(h, :);
    end
    ylim(yl);

    legend(p1, 'Q5', 'Q50', 'Q95', 'OLS', 'Location', 'SouthEast');
    if h == 1
        ylabel('IP Index change 1 month ahead');
    else
        ylabel(['IP Index change ', num2str(h), ' months ahead']);
    end
    xlabel('Oil News Shock');
    filename = fullfile(FigSubFolder, ['IPIvNewsShock_M', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename');

    %%% NGPI Plot: Straight lines: first to last sorted by X
    %[x_sorted, sortIdx] = sort(Zh(:, 2));
    %x_range = [x_sorted(1); x_sorted(end)];
    %line_q05 = [yhat_q05(sortIdx(1)); yhat_q05(sortIdx(end))];
    %line_q50 = [yhat_q50(sortIdx(1)); yhat_q50(sortIdx(end))];
    %line_q95 = [yhat_q95(sortIdx(1)); yhat_q95(sortIdx(end))];
    %line_ols = [yhat_ols(sortIdx(1)); yhat_ols(sortIdx(end))];
%
    %f = figure;
    %scatter(Zh(:, 2), yh, 50);
    %box on; hold on;
    %p1 = plot(x_range, line_q05, '-k', ...
    %          x_range, line_q50, '-r', ...
    %          x_range, line_q95, '-g', ...
    %          x_range, line_ols, '-b');
    %hold off; axis tight;
%
    %if h > size(ylimsScatter, 1) || any(isnan(ylimsScatter(h, :)))
    %    yl = [min(yh), max(yh)];
    %else
    %    yl = ylimsScatter(h, :);
    %end
    %ylim(yl);
%
    %legend(p1, 'Q5', 'Q50', 'Q95', 'OLS', 'Location', 'SouthEast');
    %if h == 1
    %    ylabel('IP Index change 1 month ahead');
    %else
    %    ylabel(['IP Index change ', num2str(h), ' months ahead']);
    %end
    %xlabel('Net Gas Price Increase');
    %filename = fullfile(FigSubFolder, ['IPIvNGPI_M', num2str(h), '.pdf']);
    %printpdf(f, filename);
    %clear('f', 'filename');


    %% Plot predictive quantile time series (area bands + actual + median)
    filename = fullfile(FigSubFolder, ['ModelFit_M', num2str(h), '_TS.pdf']);
    legendLocation = 'NorthWest';
    PlotPredictiveTS(YQ, QQ, Time, Y2(:, 1), ...
        'filename', filename, ...
        'legendLocation', legendLocation);

    clear filename legendLocation

end


%% Plot coefficients of NGPI across quantiles for selected lags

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

    xlabel('Quantile'); ylabel('Oil News Shock Coefficient');
    title(sprintf('Oil News Shock at Quantile (H = %d)', h));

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

    plot(h_vec, coef, '-r', 'LineWidth', 2, 'DisplayName', 'Value'); % red line

    % Zero line
    yline(0, '--k', 'LineWidth', 1);

    hold off;
    legend([pline, p68, p95], 'Value', '68% CI', '95% CI', 'Location', 'Best');

    xlabel('Horizon'); ylabel('Oil News Shock Coefficient');
    title(sprintf('Oil News Shock Coefficients (Q %.2f)', q));
    filename = fullfile(FigSubFolder, sprintf('OilNewsCoeff_Q%.2f_vs_Horizon.pdf', q));
    printpdf(f, filename);
    clear f;

end









%% FOR ENERGY %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Folder to store figures
FigSubFolder = 'FigExploratory_OilShock_Energy';
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = 'TabExploratory_OilShock_Energy';
if ~exist(TabFolder, 'dir')
    mkdir(TabFolder);
end

%Defines the folder where generated figures will be saved (FigSubFolder).
%Checks if the folder exists using exist(FigSubFolder, 'dir').
%If the folder doesnit exist, it creates one using mkdir(FigSubFolder).

% Load data and fix forecast settings
load('DataIP_GaR_MIG_-_energy_(except_section_E).mat', 'X', 'Time', 'Mnem')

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

%% Inference

% Settings
H = [1:12];          % Horizons to forecast (# of months ahead)
QQ = 0.05:0.05:0.95; % Quantiles to estimate in quantile regressions

plot_qs = [0.0500, 0.5000, 0.9500]; % Quantiles with which perform quantile regression "quantreg"

var_label = {'Intercept', 'OilSurprise', 'Diff_IP'};

nBoot = 1000;

%
%H = [1, 3]: Forecast horizons (e.g., 1-month and 3-month predictions).
%QQ = 0.05:0.50:0.95: The set of quantiles to estimate (0.05, 0.10, etc.).

% Indices for selected quantiles
[~, jq05] = min(abs(QQ - 0.05));
[~, jq25] = min(abs(QQ - 0.25));
[~, jq50] = min(abs(QQ - 0.50));
[~, jq75] = min(abs(QQ - 0.75));
[~, jq95] = min(abs(QQ - 0.95));

%Finds the indices in QQ that correspond to 0.05, 0.50, and 0.95 quantiles.
%These will be used later for quantile regression.

% Construct average growth rates
y = X(:, strcmp(Mnem, 'Diff_IP')); %Extracts the column from X that corresponds to the mnemonic 'Diff_IP', which represents the difference (growth rate) of industrial production (IP)
for h = H
    %Yh(:, h) = y;
    Yh(:, h) = filter(ones(1, h) / h, 1, y);
    Yh(1:(h - 1), h) = NaN;
end

selectedH = [1:12];
coef_by_quantile = struct();
coef_matrix = [];



for h = H % The script iterates over different forecast horizons (1-month, 2-months, ..., 12-months forecasts).
    
    % Regression Table
    varNames = {'Horizon', 'Quantile', 'Variable', 'Coefficient', 'SE', 'Pval', 'CI'};
    resultsTable = table([], [], [], [], [], [], [], 'VariableNames', varNames);

    % Build Y and Z matrices
    yh = y((h + 1):end);
    Z = [ones(length(y), 1), OilSurprise, Diff_IP];
    Zh = Z(1:(end - h), :);

    % OLS Regression
    B2 = Zh \ yh;
    Y2 = [NaN(h, 1); Zh * B2];

    % Manual Std Errors
    n = size(Zh, 1);
    k = size(Zh, 2);
    residuals = yh - Zh * B2;
    s2 = sum(residuals .^ 2) / (n - k);
    covB = s2 * inv(Zh' * Zh);
    se_ols = sqrt(diag(covB));

    for i = 1:length(var_label)
        ci_low = B2(i) - 1.96 * se_ols(i);
        ci_high = B2(i) + 1.96 * se_ols(i);
        ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
        t_stat = abs(B2(i) / se_ols(i));
        pval = 2 * (1 - tcdf(t_stat, n - k));
        stars = ''; if pval < 0.01, stars = '***'; elseif pval < 0.05, stars = '**'; elseif pval < 0.1, stars = '*'; end
        row = {h, 'OLS', var_label{i}, B2(i), se_ols(i), pval, ci_str};
        resultsTable = [resultsTable; row];
    end


    % Unified Quantile Regression + Bootstrap
    %resultsTable = table([], [], [], [], [], [], [], 'VariableNames', {'Horizon', 'Quantile', 'Variable', 'Coefficient', 'SE', 'Pval', 'CI'});

    BQ = zeros(k, length(QQ));
    SE_boot = zeros(k, length(QQ));

    for jq = 1:length(QQ)
        q = QQ(jq);
        BQ(:, jq) = rq(Zh, yh, q);
        YQ(:, jq) = [NaN(h, 1); Zh * BQ(:, jq)];

        % Bootstrap
        boot_samples = zeros(nBoot, size(Zh, 2));
        for b = 1:nBoot
            % Moving-block bootstrap (Kunsch 1989), block = max(12, h): h-step targets
            % are serially dependent, so iid resampling understates uncertainty.
            % Rows with NaN (e.g. the NGPI/NOPI burn-in) are excluded.
            idx = blockBootIdx(n, max(12, h), all(isfinite([yh(:), Zh]), 2));
            Zh_boot = Zh(idx, :);
            yh_boot = yh(idx);
            bq_boot = rq(Zh_boot, yh_boot, q);
            boot_samples(b, :) = bq_boot';
        end

        cov_q = cov(boot_samples);
        se_boot = std(boot_samples);
        pvals = 2 * (1 - normcdf(abs(BQ(:, jq)' ./ se_boot)));
        SE_boot(:, jq) = se_boot';

     if ismember(round(q, 4), round(plot_qs, 4))
        for i = 1:length(var_label)
                ci_low = BQ(i, jq) - 1.96 * se_boot(i);
                ci_high = BQ(i, jq) + 1.96 * se_boot(i);
                ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
                stars = ''; if pvals(i) < 0.01, stars = '***'; elseif pvals(i) < 0.05, stars = '**'; elseif pvals(i) < 0.1, stars = '*'; end
                row = {h, q, var_label{i}, BQ(i, jq), se_boot(i), pvals(i), ci_str};
                resultsTable = [resultsTable; row];
         end
     end

    % Save bootstrap covariances for CI bands (plots)
    cov_q_all{jq} = cov_q;

    end

    disp(['Regression Results for Horizon ', num2str(h)]);
    disp(resultsTable);

    filename = fullfile(TabFolder, sprintf('QuantReg_H%d.csv', h));
    writetable(resultsTable, filename);
    
    
    % Store coefficients for plotting
    if ismember(h, selectedH)
        coef_by_quantile(h).QQ = QQ;
        coef_by_quantile(h).coef = BQ(2, :); % NGPI
        coef_by_quantile(h).coef_ip = BQ(3, :);      % Diff_IP
        %coef_by_quantile(h).coef_ngpi = BQ(4, :);    %
        coef_by_quantile(h).se = SE_boot(2, :);
        coef_by_quantile(h).ci_low_95 = BQ(2, :) - 1.96 * SE_boot(2, :);
        coef_by_quantile(h).ci_high_95 = BQ(2, :) + 1.96 * SE_boot(2, :);
        coef_by_quantile(h).ci_low_68 = BQ(2, :) - 1.00 * SE_boot(2, :);
        coef_by_quantile(h).ci_high_68 = BQ(2, :) + 1.00 * SE_boot(2, :);
        coef_by_quantile(h).se_ip = SE_boot(3, :);
        coef_by_quantile(h).ci_low_ip = BQ(3, :) - 1.96 * SE_boot(3, :);
        coef_by_quantile(h).ci_high_ip = BQ(3, :) + 1.96 * SE_boot(3, :);
        %coef_by_quantile(h).se_ngpi = SE_boot(4, :);
        %coef_by_quantile(h).ci_low_ngpi = BQ(4, :) - 1.96 * SE_boot(4, :);
        %coef_by_quantile(h).ci_high_ngpi = BQ(4, :) + 1.96 * SE_boot(4, :);
    end

    for q = plot_qs
        [~, jq] = min(abs(QQ - q));
        coef_val = BQ(2, jq);
        se_val = SE_boot(2, jq);
        ci_low_95 = coef_val - 1.96 * se_val;
        ci_high_95 = coef_val + 1.96 * se_val;
        ci_low_68 = coef_val - 1.00 * se_val;
        ci_high_68 = coef_val + 1.00 * se_val;
        coef_matrix = [coef_matrix; h, q, coef_val, se_val, ci_low_95, ci_high_95, ci_low_68, ci_high_68];
    end

    % In-sample predictions
    yhat_q05 = Zh * BQ(:, jq05);
    yhat_q50 = Zh * BQ(:, jq50);
    yhat_q95 = Zh * BQ(:, jq95);
    yhat_ols = Zh * B2;

    %% Diff GP plot: Straight lines: first to last sorted by X
    [x_sorted, sortIdx] = sort(Zh(:, 2));
    x_range = [x_sorted(1); x_sorted(end)];
    line_q05 = [yhat_q05(sortIdx(1)); yhat_q05(sortIdx(end))];
    line_q50 = [yhat_q50(sortIdx(1)); yhat_q50(sortIdx(end))];
    line_q95 = [yhat_q95(sortIdx(1)); yhat_q95(sortIdx(end))];
    line_ols = [yhat_ols(sortIdx(1)); yhat_ols(sortIdx(end))];

    f = figure;
    scatter(Zh(:, 2), yh, 50);
    box on; hold on;
    p1 = plot(x_range, line_q05, '-k', ...
              x_range, line_q50, '-r', ...
              x_range, line_q95, '-g', ...
              x_range, line_ols, '-b');
    hold off; axis tight;

    if h > size(ylimsScatter, 1) || any(isnan(ylimsScatter(h, :)))
        yl = [min(yh), max(yh)];
    else
        yl = ylimsScatter(h, :);
    end
    ylim(yl);

    legend(p1, 'Q5', 'Q50', 'Q95', 'OLS', 'Location', 'SouthEast');
    if h == 1
        ylabel('IP Index change 1 month ahead');
    else
        ylabel(['IP Index change ', num2str(h), ' months ahead']);
    end
    xlabel('Oil Surprise');
    filename = fullfile(FigSubFolder, ['IPIvOilSurprise_M', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename');

    %%% NGPI Plot: Straight lines: first to last sorted by X
    %[x_sorted, sortIdx] = sort(Zh(:, 4));
    %x_range = [x_sorted(1); x_sorted(end)];
    %line_q05 = [yhat_q05(sortIdx(1)); yhat_q05(sortIdx(end))];
    %line_q50 = [yhat_q50(sortIdx(1)); yhat_q50(sortIdx(end))];
    %line_q95 = [yhat_q95(sortIdx(1)); yhat_q95(sortIdx(end))];
    %line_ols = [yhat_ols(sortIdx(1)); yhat_ols(sortIdx(end))];
%
    %f = figure;
    %scatter(Zh(:, 4), yh, 50);
    %box on; hold on;
    %p1 = plot(x_range, line_q05, '-k', ...
    %          x_range, line_q50, '-r', ...
    %          x_range, line_q95, '-g', ...
    %          x_range, line_ols, '-b');
    %hold off; axis tight;
%
    %if h > size(ylimsScatter, 1) || any(isnan(ylimsScatter(h, :)))
    %    yl = [min(yh), max(yh)];
    %else
    %    yl = ylimsScatter(h, :);
    %end
    %ylim(yl);
%
    %legend(p1, 'Q5', 'Q50', 'Q95', 'OLS', 'Location', 'SouthEast');
    %if h == 1
    %    ylabel('IP Index change 1 month ahead');
    %else
    %    ylabel(['IP Index change ', num2str(h), ' months ahead']);
    %end
    %xlabel('Net Gas Price Increase');
    %filename = fullfile(FigSubFolder, ['IPIvNGPI_M', num2str(h), '.pdf']);
    %printpdf(f, filename);
    %clear('f', 'filename');


    %% Plot predictive quantile time series (area bands + actual + median)
    filename = fullfile(FigSubFolder, ['ModelFit_M', num2str(h), '_TS.pdf']);
    legendLocation = 'NorthWest';
    PlotPredictiveTS(YQ, QQ, Time, Y2(:, 1), ...
        'filename', filename, ...
        'legendLocation', legendLocation);

    clear filename legendLocation

end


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

    xlabel('Quantile'); ylabel('Oil Surprise Coefficient');
    title(sprintf('Oil Surprise Coefficients at Quantile (H = %d)', h));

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

    plot(h_vec, coef, '-r', 'LineWidth', 2, 'DisplayName', 'Value'); % red line

    % Zero line
    yline(0, '--k', 'LineWidth', 1);

    hold off;
    legend([pline, p68, p95], 'Value', '68% CI', '95% CI', 'Location', 'Best');

    xlabel('Horizon'); ylabel('Oil Surprise Coefficient');
    title(sprintf('Oil Surprise Coefficients (Q %.2f)', q));
    filename = fullfile(FigSubFolder, sprintf('OilSurpriseCoeff_Q%.2f_vs_Horizon.pdf', q));
    printpdf(f, filename);
    clear f;

end


%% OIL NEWS SHOCK %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Folder to store figures
FigSubFolder = 'FigExploratory_OilNews_Energy';
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = 'TabExploratory_OilNews_Energy';
if ~exist(TabFolder, 'dir')
    mkdir(TabFolder);
end

%% Inference

% Settings
H = [1:12];          % Horizons to forecast (# of months ahead)
QQ = 0.05:0.05:0.95; % Quantiles to estimate in quantile regressions

plot_qs = [0.0500, 0.5000, 0.9500]; % Quantiles with which perform quantile regression "quantreg"

var_label = {'Intercept', 'OilNewsShock', 'Diff_IP'};

nBoot = 1000;

%
%H = [1, 3]: Forecast horizons (e.g., 1-month and 3-month predictions).
%QQ = 0.05:0.50:0.95: The set of quantiles to estimate (0.05, 0.10, etc.).

% Indices for selected quantiles
[~, jq05] = min(abs(QQ - 0.05));
[~, jq25] = min(abs(QQ - 0.25));
[~, jq50] = min(abs(QQ - 0.50));
[~, jq75] = min(abs(QQ - 0.75));
[~, jq95] = min(abs(QQ - 0.95));

%Finds the indices in QQ that correspond to 0.05, 0.50, and 0.95 quantiles.
%These will be used later for quantile regression.

% Construct average growth rates
y = X(:, strcmp(Mnem, 'Diff_IP')); %Extracts the column from X that corresponds to the mnemonic 'Diff_IP', which represents the difference (growth rate) of industrial production (IP)
for h = H
    %Yh(:, h) = y;
    Yh(:, h) = filter(ones(1, h) / h, 1, y);
    Yh(1:(h - 1), h) = NaN;
end

selectedH = [1:12];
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
%    -0.3,  0.3;
%    -0.3,  0.3; % Replace NaN with reasonable limits
%    -0.3,  0.3;
%];
%
% Defines pre-set y-axis limits for scatter plots based on different forecast horizons.
% If the values are NaN (missing), the script automatically determines y-axis limits later.


for h = H % The script iterates over different forecast horizons (1-month, 2-months, ..., 12-months forecasts).
    
    % Regression Table
    varNames = {'Horizon', 'Quantile', 'Variable', 'Coefficient', 'SE', 'Pval', 'CI'};
    resultsTable = table([], [], [], [], [], [], [], 'VariableNames', varNames);

    % Build Y and Z matrices
    yh = y((h + 1):end);
    Z = [ones(length(y), 1), OilNewsShock, Diff_IP];
    Zh = Z(1:(end - h), :);

    % OLS Regression
    B2 = Zh \ yh;
    Y2 = [NaN(h, 1); Zh * B2];

    % Manual Std Errors
    n = size(Zh, 1);
    k = size(Zh, 2);
    residuals = yh - Zh * B2;
    s2 = sum(residuals .^ 2) / (n - k);
    covB = s2 * inv(Zh' * Zh);
    se_ols = sqrt(diag(covB));

    for i = 1:length(var_label)
        ci_low = B2(i) - 1.96 * se_ols(i);
        ci_high = B2(i) + 1.96 * se_ols(i);
        ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
        t_stat = abs(B2(i) / se_ols(i));
        pval = 2 * (1 - tcdf(t_stat, n - k));
        stars = ''; if pval < 0.01, stars = '***'; elseif pval < 0.05, stars = '**'; elseif pval < 0.1, stars = '*'; end
        row = {h, 'OLS', var_label{i}, B2(i), se_ols(i), pval, ci_str};
        resultsTable = [resultsTable; row];
    end


    % Unified Quantile Regression + Bootstrap
    %resultsTable = table([], [], [], [], [], [], [], 'VariableNames', {'Horizon', 'Quantile', 'Variable', 'Coefficient', 'SE', 'Pval', 'CI'});

    BQ = zeros(k, length(QQ));
    SE_boot = zeros(k, length(QQ));

    for jq = 1:length(QQ)
        q = QQ(jq);
        BQ(:, jq) = rq(Zh, yh, q);
        YQ(:, jq) = [NaN(h, 1); Zh * BQ(:, jq)];

        % Bootstrap
        boot_samples = zeros(nBoot, size(Zh, 2));
        for b = 1:nBoot
            % Moving-block bootstrap (Kunsch 1989), block = max(12, h): h-step targets
            % are serially dependent, so iid resampling understates uncertainty.
            % Rows with NaN (e.g. the NGPI/NOPI burn-in) are excluded.
            idx = blockBootIdx(n, max(12, h), all(isfinite([yh(:), Zh]), 2));
            Zh_boot = Zh(idx, :);
            yh_boot = yh(idx);
            bq_boot = rq(Zh_boot, yh_boot, q);
            boot_samples(b, :) = bq_boot';
        end

        cov_q = cov(boot_samples);
        se_boot = std(boot_samples);
        pvals = 2 * (1 - normcdf(abs(BQ(:, jq)' ./ se_boot)));
        SE_boot(:, jq) = se_boot';

     if ismember(round(q, 4), round(plot_qs, 4))
        for i = 1:length(var_label)
                ci_low = BQ(i, jq) - 1.96 * se_boot(i);
                ci_high = BQ(i, jq) + 1.96 * se_boot(i);
                ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
                stars = ''; if pvals(i) < 0.01, stars = '***'; elseif pvals(i) < 0.05, stars = '**'; elseif pvals(i) < 0.1, stars = '*'; end
                row = {h, q, var_label{i}, BQ(i, jq), se_boot(i), pvals(i), ci_str};
                resultsTable = [resultsTable; row];
         end
     end

    % Save bootstrap covariances for CI bands (plots)
    cov_q_all{jq} = cov_q;

    end

    disp(['Regression Results for Horizon ', num2str(h)]);
    disp(resultsTable);

    filename = fullfile(TabFolder, sprintf('QuantReg_H%d.csv', h));
    writetable(resultsTable, filename);
    
    
    % Store coefficients for plotting
    if ismember(h, selectedH)
        coef_by_quantile(h).QQ = QQ;
        coef_by_quantile(h).coef = BQ(2, :); % NGPI
        coef_by_quantile(h).coef_ip = BQ(3, :);      % Diff_IP
        %coef_by_quantile(h).coef_ngpi = BQ(4, :);    %
        coef_by_quantile(h).se = SE_boot(2, :);
        coef_by_quantile(h).ci_low_95 = BQ(2, :) - 1.96 * SE_boot(2, :);
        coef_by_quantile(h).ci_high_95 = BQ(2, :) + 1.96 * SE_boot(2, :);
        coef_by_quantile(h).ci_low_68 = BQ(2, :) - 1.00 * SE_boot(2, :);
        coef_by_quantile(h).ci_high_68 = BQ(2, :) + 1.00 * SE_boot(2, :);
        coef_by_quantile(h).se_ip = SE_boot(3, :);
        coef_by_quantile(h).ci_low_ip = BQ(3, :) - 1.96 * SE_boot(3, :);
        coef_by_quantile(h).ci_high_ip = BQ(3, :) + 1.96 * SE_boot(3, :);
        %coef_by_quantile(h).se_ngpi = SE_boot(4, :);
        %coef_by_quantile(h).ci_low_ngpi = BQ(4, :) - 1.96 * SE_boot(4, :);
        %coef_by_quantile(h).ci_high_ngpi = BQ(4, :) + 1.96 * SE_boot(4, :);
    end

    for q = plot_qs
        [~, jq] = min(abs(QQ - q));
        coef_val = BQ(2, jq);
        se_val = SE_boot(2, jq);
        ci_low_95 = coef_val - 1.96 * se_val;
        ci_high_95 = coef_val + 1.96 * se_val;
        ci_low_68 = coef_val - 1.00 * se_val;
        ci_high_68 = coef_val + 1.00 * se_val;
        coef_matrix = [coef_matrix; h, q, coef_val, se_val, ci_low_95, ci_high_95, ci_low_68, ci_high_68];
    end

    % In-sample predictions
    yhat_q05 = Zh * BQ(:, jq05);
    yhat_q50 = Zh * BQ(:, jq50);
    yhat_q95 = Zh * BQ(:, jq95);
    yhat_ols = Zh * B2;

    %% NGPI plot: Straight lines: first to last sorted by X
    [x_sorted, sortIdx] = sort(Zh(:, 2));
    x_range = [x_sorted(1); x_sorted(end)];
    line_q05 = [yhat_q05(sortIdx(1)); yhat_q05(sortIdx(end))];
    line_q50 = [yhat_q50(sortIdx(1)); yhat_q50(sortIdx(end))];
    line_q95 = [yhat_q95(sortIdx(1)); yhat_q95(sortIdx(end))];
    line_ols = [yhat_ols(sortIdx(1)); yhat_ols(sortIdx(end))];

    f = figure;
    scatter(Zh(:, 2), yh, 50);
    box on; hold on;
    p1 = plot(x_range, line_q05, '-k', ...
              x_range, line_q50, '-r', ...
              x_range, line_q95, '-g', ...
              x_range, line_ols, '-b');
    hold off; axis tight;

    if h > size(ylimsScatter, 1) || any(isnan(ylimsScatter(h, :)))
        yl = [min(yh), max(yh)];
    else
        yl = ylimsScatter(h, :);
    end
    ylim(yl);

    legend(p1, 'Q5', 'Q50', 'Q95', 'OLS', 'Location', 'SouthEast');
    if h == 1
        ylabel('IP Index change 1 month ahead');
    else
        ylabel(['IP Index change ', num2str(h), ' months ahead']);
    end
    xlabel('Oil News Shock');
    filename = fullfile(FigSubFolder, ['IPIvNewsShock_M', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename');

    %%% NGPI Plot: Straight lines: first to last sorted by X
    %[x_sorted, sortIdx] = sort(Zh(:, 2));
    %x_range = [x_sorted(1); x_sorted(end)];
    %line_q05 = [yhat_q05(sortIdx(1)); yhat_q05(sortIdx(end))];
    %line_q50 = [yhat_q50(sortIdx(1)); yhat_q50(sortIdx(end))];
    %line_q95 = [yhat_q95(sortIdx(1)); yhat_q95(sortIdx(end))];
    %line_ols = [yhat_ols(sortIdx(1)); yhat_ols(sortIdx(end))];
%
    %f = figure;
    %scatter(Zh(:, 2), yh, 50);
    %box on; hold on;
    %p1 = plot(x_range, line_q05, '-k', ...
    %          x_range, line_q50, '-r', ...
    %          x_range, line_q95, '-g', ...
    %          x_range, line_ols, '-b');
    %hold off; axis tight;
%
    %if h > size(ylimsScatter, 1) || any(isnan(ylimsScatter(h, :)))
    %    yl = [min(yh), max(yh)];
    %else
    %    yl = ylimsScatter(h, :);
    %end
    %ylim(yl);
%
    %legend(p1, 'Q5', 'Q50', 'Q95', 'OLS', 'Location', 'SouthEast');
    %if h == 1
    %    ylabel('IP Index change 1 month ahead');
    %else
    %    ylabel(['IP Index change ', num2str(h), ' months ahead']);
    %end
    %xlabel('Net Gas Price Increase');
    %filename = fullfile(FigSubFolder, ['IPIvNGPI_M', num2str(h), '.pdf']);
    %printpdf(f, filename);
    %clear('f', 'filename');


    %% Plot predictive quantile time series (area bands + actual + median)
    filename = fullfile(FigSubFolder, ['ModelFit_M', num2str(h), '_TS.pdf']);
    legendLocation = 'NorthWest';
    PlotPredictiveTS(YQ, QQ, Time, Y2(:, 1), ...
        'filename', filename, ...
        'legendLocation', legendLocation);

    clear filename legendLocation

end


%% Plot coefficients of NGPI across quantiles for selected lags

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

    xlabel('Quantile'); ylabel('Oil News Shock Coefficient');
    title(sprintf('Oil News Shock at Quantile (H = %d)', h));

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

    plot(h_vec, coef, '-r', 'LineWidth', 2, 'DisplayName', 'Value'); % red line

    % Zero line
    yline(0, '--k', 'LineWidth', 1);

    hold off;
    legend([pline, p68, p95], 'Value', '68% CI', '95% CI', 'Location', 'Best');

    xlabel('Horizon'); ylabel('Oil News Shock Coefficient');
    title(sprintf('Oil News Shock Coefficients (Q %.2f)', q));
    filename = fullfile(FigSubFolder, sprintf('OilNewsCoeff_Q%.2f_vs_Horizon.pdf', q));
    printpdf(f, filename);
    clear f;

end
