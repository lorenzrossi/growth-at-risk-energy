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
figSubFolder = 'MultiFigExploratory';
if ~exist(figSubFolder, 'dir')
    mkdir(figSubFolder);
end

% Create Output Folder for Tables
TabFolder = 'MultiTabExploratory';
if ~exist(TabFolder, 'dir')
    mkdir(TabFolder);
end

%Defines the folder where generated figures will be saved (FigSubFolder).
%Checks if the folder exists using exist(FigSubFolder, 'dir').
%If the folder doesnit exist, it creates one using mkdir(FigSubFolder).

%% Load data and fix forecast settings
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

% Create lagged Diff_IP variable
Diff_IP_t1 = [NaN; X(1:end-1, strcmp(Mnem, 'Diff_IP'))];

% Replace NaN with mean value
mean_Diff_IP = mean(X(:, strcmp(Mnem, 'Diff_IP')), 'omitnan');
Diff_IP_t1(isnan(Diff_IP_t1)) = mean_Diff_IP;

%%Compute Descriptive Statistics
summaryStats_IPI = [mean(Diff_IP), median(Diff_IP), std(Diff_IP), skewness(Diff_IP), kurtosis(Diff_IP)];
summaryStats_Gas = [mean(Diff_GP), median(Diff_GP), std(Diff_GP), skewness(Diff_GP), kurtosis(Diff_GP)];

% Compute percentiles
percentiles_IPI = prctile(Diff_IP, [5 50 95]);
percentiles_Gas = prctile(Diff_GP, [5 50 95]);

%% Inference

% Settings
H = [1:12];          % Horizons to forecast (# of months ahead)
QQ = 0.05:0.05:0.95; % Quantiles to estimate in quantile regressions

Qs = [0.05, 0.5, 0.95]; % Quantiles with which perform quantile regression "quantreg"

nBoot = 1000;

%
%H = [1, 3]: Forecast horizons (e.g., 1-month and 3-month predictions).
%QQ = 0.05:0.50:0.95: The set of quantiles to estimate (0.05, 0.10, etc.).

% Indices for selected quantiles
[~, jq05] = min(abs(QQ - 0.05));
[~, jq50] = min(abs(QQ - 0.50));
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

% Computes moving averages of y over different forecast horizons (h).
% Uses a moving average filter:
% ones(1, h) / h creates a filter that takes the mean over h periods.
% filter(ones(1, h) / h, 1, y) applies this filter to smooth y. 


% The first (h-1) values are set to NaN because they don't have enough data to compute the moving average.

%% Figure 3: Quantile Regressions (univariate)
% y-axis limits for scatter plots (these are horizon-dependent)
ylimsScatter = [NaN, NaN];
%    -0.3,  0.3;
%    -0.3,  0.3; % Replace NaN with reasonable limits
%    -0.3,  0.3;
%    -0.3,  0.3;
%    -0.3,  0.3; 
%    -0.3,  0.3;
%    -0.3,  0.3;
%    -0.3,  0.3; 
%    -0.3,  0.3;
%    -0.3,  0.3;
%    -0.3,  0.3; 
%    -0.3,  0.3;
%];
%%
% Defines pre-set y-axis limits for scatter plots based on different forecast horizons.
% If the values are NaN (missing), the script automatically determines y-axis limits later.

for h = H % The script iterates over different forecast horizons (1-month, 2-months, ..., 12-months forecasts).


    % IP on Gas Price and lagged IP
    Z = [ones(size(y)), X(:, strcmp(Mnem, 'Diff_GP')), X(:, strcmp(Mnem, 'Diff_IP'))];
    yh = Yh((h + 1):end, h);
    Zh = Z(1:(end - h), :);
    B2 = Zh \ yh;
    Y2 = [ones(h, 1) * NaN; Zh * B2];
    
    for jq = 1:length(QQ)
        BQ(:, jq) = rq(Zh, yh, QQ(jq));
        YQ(:, jq) = [ones(h, 1) * NaN; Zh * BQ(:, jq)];
    end
    
    % Plot the partial effect of Gas Price
    f = figure;
    % Create a mesh grid to visualize the partial effect
    x1grid = linspace(min(Zh(:, 2)), max(Zh(:, 2)), 100)';
    % Use median value of lagged IP for visualization
    median_ip_lag = median(Zh(:, 3));
    Zgrid = [ones(100, 1), x1grid, ones(100, 1) * median_ip_lag];
    
    % Calculate predicted values for different quantiles
    Ypred_05 = Zgrid * BQ(:, jq05);
    Ypred_50 = Zgrid * BQ(:, jq50);
    Ypred_95 = Zgrid * BQ(:, jq95);
    Ypred_OLS = Zgrid * B2;
    
    % Create scatter plot with partial regression lines
    scatter(Zh(:, 2), yh, 50, 'o', 'filled', 'MarkerFaceAlpha', 0.3);
    hold on;
    p1 = plot(x1grid, Ypred_05, '-k', ...
        x1grid, Ypred_50, '-r', ...
        x1grid, Ypred_95, '-g', ...
        x1grid, Ypred_OLS, '-b', 'LineWidth', 1.5);
    hold off;
    box on;
    axis tight;
    
    % Add labels and legend
    legend(p1, 'Q5', 'Q50', 'Q95', 'OLS', 'Location', 'SouthEast');
    if h == 1
        ylabel('IP Index change 1 month ahead')
    else
        ylabel(['IP Index change ', num2str(h), ' months ahead'])
    end
    xlabel('Gas Price Change');
    title(['Partial Effect of Gas Price - Horizon ', num2str(h)]);
    
    % Save figure
    filename = fullfile(figSubFolder, ['IPIvGasPrice_M', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename');

    % Plot the partial effect of Lagged IP
    f = figure;
    % Create a mesh grid to visualize the partial effect
    x1grid = linspace(min(Zh(:, 3)), max(Zh(:, 3)), 100)';
    % Use median value of lagged IP for visualization
    median_ip_lag = median(Zh(:, 3));
    Zgrid = [ones(100, 1), x1grid, ones(100, 1) * median_ip_lag];

    % Calculate predicted values for different quantiles
    Ypred_05 = Zgrid * BQ(:, jq05);
    Ypred_50 = Zgrid * BQ(:, jq50);
    Ypred_95 = Zgrid * BQ(:, jq95);
    Ypred_OLS = Zgrid * B2;
    
    % Create scatter plot with partial regression lines
    scatter(Zh(:, 3), yh, 50, 'o', 'filled', 'MarkerFaceAlpha', 0.3);
    hold on;
    p1 = plot(x1grid, Ypred_05, '-k', ...
        x1grid, Ypred_50, '-r', ...
        x1grid, Ypred_95, '-g', ...
        x1grid, Ypred_OLS, '-b', 'LineWidth', 1.5);
    hold off;
    box on;
    axis tight;
    
    % Add labels and legend
    legend(p1, 'Q5', 'Q50', 'Q95', 'OLS', 'Location', 'SouthEast');
    if h == 1
        ylabel('IP Index change 1 month ahead')
    else
        ylabel(['IP Index change ', num2str(h), ' months ahead'])
    end
    xlabel('IP Index');
    title(['Partial Effect of current IPI - Horizon ', num2str(h)]);
    
    % Save figure
    filename = fullfile(figSubFolder, ['IPIvLaggedIP_M', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename');
    

   % COEFF TABLES

    % Initialize table for storing results
    varNames = {'Horizon', 'Quantile', 'Variable', 'Coefficient', 'SE', 'Pval', 'CI'};
    resultsTable = table([], [], [], [], [], [], [], 'VariableNames', varNames);
    
    % Add OLS results to table
    [~, se_ols, coef_ols, ~, stats_ols] = regress(yh, Zh);
    
    % Add intercept results
    ci_low = B2(1) - 1.96 * se_ols(1);
    ci_high = B2(1) + 1.96 * se_ols(1);
    ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
    
    row = {h, 'OLS', 'Intercept', B2(1), se_ols(1), stats_ols(3), ci_str};
    resultsTable = [resultsTable; row];
    
    % Add regressor results
    ci_low = B2(2) - 1.96 * se_ols(2);
    ci_high = B2(2) + 1.96 * se_ols(2);
    ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
    
    row = {h, 'OLS', 'Gas_Price', B2(2), se_ols(2), stats_ols(3), ci_str};
    resultsTable = [resultsTable; row];

    % In the coefficient table section, add the lagged IP regressor
    ci_low = B2(3) - 1.96 * se_ols(3);
    ci_high = B2(3) + 1.96 * se_ols(3);
    ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
    
    row = {h, 'OLS', 'Lagged_IP_Growth', B2(3), se_ols(3), stats_ols(3), ci_str};
    resultsTable = [resultsTable; row];

    
    % Add quantile regression results
    for q_idx = 1:length(Qs)
        q = Qs(q_idx);
        
        % Find the matching quantile in QQ
        [~, q_col] = min(abs(QQ - q));
        
        % Get the coefficient values
        bq = BQ(:, q_col);
        
        % Perform bootstrap for standard errors
        boot_samples = zeros(nBoot, 3); % Store bootstrap coefficient estimates
        n = length(yh);
        
        for b = 1:nBoot
            % Bootstrap resampling
            % Moving-block bootstrap (Kunsch 1989), block = max(12, h): h-step targets
            % are serially dependent, so iid resampling understates uncertainty.
            % Rows with NaN (e.g. the NGPI/NOPI burn-in) are excluded.
            idx = blockBootIdx(n, max(12, h), all(isfinite([yh(:), Zh]), 2));
            Zh_boot = Zh(idx, :);
            yh_boot = yh(idx);
            
            % Run quantile regression on bootstrap sample
            bq_boot = rq(Zh_boot, yh_boot, q);
            boot_samples(b, :) = bq_boot';
        end
        
        % Calculate standard errors from bootstrap
        se_boot = std(boot_samples);
        
        % Calculate p-values (approximate)
        pvals = 2 * (1 - normcdf(abs(bq ./ se_boot')));
        
        % Add intercept results
        ci_low = bq(1) - 1.96 * se_boot(1);
        ci_high = bq(1) + 1.96 * se_boot(1);
        ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
        
        row = {h, q, 'Intercept', bq(1), se_boot(1), pvals(1), ci_str};
        resultsTable = [resultsTable; row];
        
        % Add regressor results
        ci_low = bq(2) - 1.96 * se_boot(2);
        ci_high = bq(2) + 1.96 * se_boot(2);
        ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
        
        row = {h, q, 'Gas_Price', bq(2), se_boot(2), pvals(2), ci_str};
        resultsTable = [resultsTable; row];
        
        % Add regressor results
        ci_low = bq(3) - 1.96 * se_boot(3);
        ci_high = bq(3) + 1.96 * se_boot(3);
        ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
        
        row = {h, q, 'Lagged_IP_Growth', bq(3), se_boot(3), pvals(3), ci_str};
        resultsTable = [resultsTable; row];

    end
    
    % Display results
    disp(['Regression Results for Horizon ', num2str(h)]);
    disp(resultsTable);
    
    % Save results to CSV
    filename = fullfile(TabFolder, ['QuantReg_H', num2str(h), '_IPIvGasPrice.csv']);
    writetable(resultsTable, filename);
end

