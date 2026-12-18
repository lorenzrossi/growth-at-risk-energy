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

% Specification (Dec 2026):
%   main       : IP lag + gas price growth (Diff_GP) + COVID dummy (useCISS = false)
%   robustness : IP lag + gas price growth (Diff_GP) + CISS + COVID dummy (useCISS = true)
% The dummy marks Mar-Jun 2020 (covidDummy.m) and enters on the target date
% (targetDummy.m); fitted lines set it to 0. CISS is the ECB Composite
% Indicator of Systemic Stress (monthly average, DataCISS.csv, loadCISS.m);
% all sections use the euro-area CISS. The rolling-window sections are
% left unchanged (a window without 2020 has no flagged month).
useCovidDummy = true;
useCISS       = false;
% RunAllSpecs.m overrides these through appdata (it survives the clear above)
if isappdata(0, 'GaR_useCovidDummy'), useCovidDummy = getappdata(0, 'GaR_useCovidDummy'); end
if isappdata(0, 'GaR_useCISS'),       useCISS       = getappdata(0, 'GaR_useCISS');       end
specTag = '';
if ~useCovidDummy, specTag = [specTag, '_noDUM']; end
if useCISS,        specTag = [specTag, '_CISS'];  end

% Folder to store figures
FigSubFolder = ['FigExploratory', specTag];
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = ['TabExploratory', specTag];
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

%% Compute Descriptive Statistics
summaryStats_IPI = [mean(Diff_IP), median(Diff_IP), std(Diff_IP), skewness(Diff_IP), kurtosis(Diff_IP)];
summaryStats_Gas = [mean(Diff_GP), median(Diff_GP), std(Diff_GP), skewness(Diff_GP), kurtosis(Diff_GP)];

% Compute percentiles
percentiles_IPI = prctile(Diff_IP, [5 50 95]);
percentiles_Gas = prctile(Diff_GP, [5 50 95]);

% Display summary statistics
fprintf('Summary Statistics for IPI (First Differences)\n');
fprintf('Mean: %.4f | Median: %.4f | Std Dev: %.4f | Skewness: %.4f | Kurtosis: %.4f\n', summaryStats_IPI);
fprintf('Percentiles (5th, 50th, 95th): %.4f, %.4f, %.4f\n\n', percentiles_IPI);

fprintf('Summary Statistics for Gas Prices (First Differences)\n');
fprintf('Mean: %.4f | Median: %.4f | Std Dev: %.4f | Skewness: %.4f | Kurtosis: %.4f\n', summaryStats_Gas);
fprintf('Percentiles (5th, 50th, 95th): %.4f, %.4f, %.4f\n\n', percentiles_Gas);

% Create table for IPI (Industrial Production Index)
summaryTable_IPI = table({'Mean'; 'Median'; 'Std Dev'; 'Skewness'; 'Kurtosis'; ...
                          '5th Percentile'; '50th Percentile'; '95th Percentile'}, ...
                         [summaryStats_IPI'; percentiles_IPI'], ...
                         'VariableNames', {'Statistic', 'IPI'});

% Create table for Gas Prices
summaryTable_Gas = table({'Mean'; 'Median'; 'Std Dev'; 'Skewness'; 'Kurtosis'; ...
                          '5th Percentile'; '50th Percentile'; '95th Percentile'}, ...
                         [summaryStats_Gas'; percentiles_Gas'], ...
                         'VariableNames', {'Statistic', 'GasPrice'});

% Save as CSV
writetable(summaryTable_IPI, fullfile(TabFolder, 'Summary_Stats_IPI.csv'));
writetable(summaryTable_Gas, fullfile(TabFolder, 'Summary_Stats_GasPrice.csv'));

%Finds the indices of the first and last data points corresponding to January 2004 and December 2023.
%Extracts the time range by selecting only rows between jtFirst and jtLast in Time and X.
%Clears temporary variables (jtFirst, jtLast) to free memory.

%%

q5 = quantile(Diff_IP,0.05);
q95 = quantile(Diff_IP,0.95);

%% Plot Histograms

% For IPI CDF
figure;
[f, xi] = ksdensity(Diff_IP, 'Function', 'pdf');  % Compute CDF
plot(xi, f, '-b', 'LineWidth', 2);  % Plot the CDF
xlabel('log IPI (First Differences)');
ylabel('Cumulative Probability');
title('CDF of IPI');
filename = fullfile(FigSubFolder, 'Histogram_KDE_IPI.pdf');
printpdf(gcf, filename);
clear filename;

% For Gas Prices
figure;
%histogram(Diff_GP, 'NumBins', 100, 'Normalization', 'pdf');
%hold on;
[f, xi] = ksdensity(Diff_GP); % Kernel Density Estimation
plot(xi, f, '-r', 'LineWidth', 2); % Plot the density curve
%hold off;
xlabel('log Gas Prices (First Differences)'); ylabel('Density');
title('Histogram of Gas Prices');
filename = fullfile(FigSubFolder, 'Histogram_KDE_GP.pdf');
printpdf(gcf, filename);
clear filename;

% Plot QQ-Plots
figure;
qqplot(Diff_IP);
title('QQ Plot of log IP Index in First DIfferences');
filename = fullfile(FigSubFolder, 'QQPlot_IPI.pdf');
printpdf(gcf, filename);
clear filename;

figure;
qqplot(Diff_GP);
title('QQ Plot of log Gas Price in First DIfferences');
filename = fullfile(FigSubFolder, 'QQPlot_GasPrice.pdf');
printpdf(gcf, filename);
clear filename;

% Boxplots for Outlier Detection
figure;
boxplot(Diff_IP);
title('Boxplot of log IP Index in First DIfferences');
ylabel('log IP Index');
filename = fullfile(FigSubFolder, 'Boxplot_IPI.pdf');
printpdf(gcf, filename);
clear filename;

figure;
boxplot(Diff_GP);
title('Boxplot of log Gas Price in First DIfferences');
ylabel('log Gas Price');
filename = fullfile(FigSubFolder, 'Boxplot_GasPrice.pdf');
printpdf(gcf, filename);
clear filename;

%% Figure: Raw Data (IP and Gas Prices)
f = figure;
ax = gca;

% figure creates a new figure window.
% gca (get current axis) retrieves the current axes for further customization.

yyaxis left
plot(Time, X(:, strcmp(Mnem, 'Diff_IP')))
ax.YColor = 'k';
ylabel('Log IPI (First Differences, 2015 = 100)');
datetick('x', 'yyyy')

% yyaxis left: Activates the left y-axis for plotting.
% plot(Time, X(:, strcmp(Mnem, 'Diff_IP'))):
% Extracts and plots the IP growth rate (First Differences of Industrial Production Index).
% ax.YColor = 'k';: Sets the left y-axis color to black ('k').
% ylabel('IPI (First Differences, 2015 = 100)');: Labels the left y-axis.
% datetick('x', 'yyyy'): Formats the x-axis to show years (e.g., 2004, 2005, ...).

yyaxis right
plot(Time, X(:, strcmp(Mnem, 'Diff_GP')))
ax.YColor = 'k';
ylabel('Log Gas Price (First Differences, Monthly Average)');

% yyaxis right: Activates the right y-axis for plotting.
% plot(Time, X(:, strcmp(Mnem, 'Diff_Gas_Price'))):
% Extracts and plots the Gas Price growth rate (First Differences of Monthly Average Gas Prices).
% ax.YColor = 'k';: Ensures the right y-axis color is black.
% ylabel('Gas Price (First Differences, Monthly Average)');: Labels the right y-axis.

legend('IPI', 'Gas Price', 'Location', 'NorthWest') 

% Adds a legend to differentiate the two plotted series.
% Places the legend in the NorthWest corner of the plot.

filename = fullfile(FigSubFolder, 'IP_GP.pdf');
printpdf(f, filename);
clear('f', 'filename')

% fullfile(FigSubFolder, 'IP_GP.pdf') constructs the file path for saving.
% printpdf(f, filename); saves the figure as a PDF.
% clear('f', 'filename') removes temporary variables from memory.


% Plots basic

f = figure;


plot(Time, X(:, strcmp(Mnem, 'IP')))
ylabel('IP Index (Levels');
datetick('x', 'yyyy')
filename = fullfile(FigSubFolder, 'IP.pdf');
printpdf(f, filename);
clear('f', 'filename')

%%
f = figure;
plot(Time, X(:, strcmp(Mnem, 'GAS_PRICE')))
ylabel('Gas Prices (Levels)');
datetick('x', 'yyyy')
filename = fullfile(FigSubFolder, 'GP.pdf');
printpdf(f, filename);
clear('f', 'filename')


% Figure: Raw Data (IP and Gas Prices)
f = figure;
ax = gca;

% figure creates a new figure window.
% gca (get current axis) retrieves the current axes for further customization.

yyaxis left
plot(Time, X(:, strcmp(Mnem, 'IP')))
ax.YColor = 'k'; 
ylabel('IP Index (Levels');
datetick('x', 'yyyy')

% yyaxis left: Activates the left y-axis for plotting.
% plot(Time, X(:, strcmp(Mnem, 'Diff_IP'))):
% Extracts and plots the IP growth rate (First Differences of Industrial Production Index).
% ax.YColor = 'k';: Sets the left y-axis color to black ('k').
% ylabel('IPI (First Differences, 2015 = 100)');: Labels the left y-axis.
% datetick('x', 'yyyy'): Formats the x-axis to show years (e.g., 2004, 2005, ...).

yyaxis right
plot(Time, X(:, strcmp(Mnem, 'GAS_PRICE')))
ax.YColor = 'k';
ylabel('Gas Prices (Levels)');

% yyaxis right: Activates the right y-axis for plotting.
% plot(Time, X(:, strcmp(Mnem, 'Diff_Gas_Price'))):
% Extracts and plots the Gas Price growth rate (First Differences of Monthly Average Gas Prices).
% ax.YColor = 'k';: Ensures the right y-axis color is black.
% ylabel('Gas Price (First Differences, Monthly Average)');: Labels the right y-axis.

legend('IPI', 'Gas Price', 'Location', 'NorthWest') 

% Adds a legend to differentiate the two plotted series.
% Places the legend in the NorthWest corner of the plot.

filename = fullfile(FigSubFolder, 'IP_GP_LEVELS.pdf');
printpdf(f, filename);
clear('f', 'filename')

% fullfile(FigSubFolder, 'IP_GP.pdf') constructs the file path for saving.
% printpdf(f, filename); saves the figure as a PDF.
% clear('f', 'filename') removes temporary variables from memory.




%% Inference

% Settings
H = [1:12];          % Horizons to forecast (# of months ahead)
QQ = 0.05:0.05:0.95; % Quantiles to estimate in quantile regressions

plot_qs = [0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95]; % Quantiles with which perform quantile regression "quantreg"

var_label = {'Intercept', 'Diff_GP', 'Diff_IP'};

nBoot = 1000;

%
%H = [1, 3]: Forecast horizons (e.g., 1-month and 3-month predictions).
%QQ = 0.05:0.50:0.95: The set of quantiles to estimate (0.05, 0.10, etc.).

% Indices for selected quantiles
[~, jq05] = min(abs(QQ - 0.05));
[~, jq10] = min(abs(QQ - 0.10));
[~, jq25] = min(abs(QQ - 0.25));
[~, jq50] = min(abs(QQ - 0.50));
[~, jq75] = min(abs(QQ - 0.75));
[~, jq90] = min(abs(QQ - 0.90));
[~, jq95] = min(abs(QQ - 0.95));

%Finds the indices in QQ that correspond to 0.05, 0.50, and 0.95 quantiles.
%These will be used later for quantile regression.
%%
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


%% Figure 3: Quantile Regressions (multivariate)
% y-axis limits for scatter plots (these are horizon-dependent)
ylimsScatter = [NaN, NaN];

%% STATIC


%run_static_qr(y, Diff_GP, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder);

%run_static_qr_extended(y, Diff_GP, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder);
% COVID dummy and (robustness) CISS for this sample
covD = [];
if useCovidDummy, covD = covidDummy(Time); end
CISSx = []; ciss_names = {};
if useCISS, CISSx = loadCISS(Time, 'EA'); ciss_names = {'CISS'}; end
var_label_all = [var_label, ciss_names];
if useCovidDummy, var_label_all{end + 1} = 'COVID_dummy'; end

run_static_qr(y, Diff_GP, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder, ...
    'independent_var_names', {'Nat. Gas Price Change', 'IP Index'}, ...
    'dependent_var_name', 'IP Index', ...
    'extra_regressors', CISSx, 'extra_names', ciss_names, 'target_dummy', covD);

%%

for h = H % The script iterates over different forecast horizons (1-month, 2-months, ..., 12-months forecasts).
    
    % Regression Table
    varNames = {'Horizon', 'Quantile', 'Variable', 'Coefficient', 'SE', 'Pval', 'CI'};
    resultsTable = table([], [], [], [], [], [], [], 'VariableNames', varNames);

    % Build Y and Z matrices
    yh = y((h + 1):end);
    Z = [ones(length(y), 1), Diff_GP, Diff_IP, CISSx];
    Zh = Z(1:(end - h), :);
    ZhFit = Zh;                       % fitted values / plots: dummy = 0
    if useCovidDummy
        Zh = [Zh, targetDummy(covD, h, false)];
        ZhFit = [ZhFit, zeros(size(ZhFit, 1), 1)];
    end

    % OLS Regression
    B2 = Zh \ yh;
    Y2 = [NaN(h, 1); ZhFit * B2];

    % Manual Std Errors
    n = size(Zh, 1);
    k = size(Zh, 2);
    residuals = yh - Zh * B2;
    s2 = sum(residuals .^ 2) / (n - k);
    covB = s2 * inv(Zh' * Zh);
    se_ols = sqrt(diag(covB));

    for i = 1:length(var_label_all)
        ci_low = B2(i) - 1.96 * se_ols(i);
        ci_high = B2(i) + 1.96 * se_ols(i);
        ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
        t_stat = abs(B2(i) / se_ols(i));
        pval = 2 * (1 - tcdf(t_stat, n - k));
        stars = ''; if pval < 0.01, stars = '***'; elseif pval < 0.05, stars = '**'; elseif pval < 0.1, stars = '*'; end
        row = {h, 'OLS', var_label_all{i}, B2(i), se_ols(i), pval, ci_str};
        resultsTable = [resultsTable; row];
    end


    % Unified Quantile Regression + Bootstrap
    %resultsTable = table([], [], [], [], [], [], [], 'VariableNames', {'Horizon', 'Quantile', 'Variable', 'Coefficient', 'SE', 'Pval', 'CI'});

    BQ = zeros(k, length(QQ));
    SE_boot = zeros(k, length(QQ));

    for jq = 1:length(QQ)
        q = QQ(jq);
        BQ(:, jq) = rq(Zh, yh, q);
        YQ(:, jq) = [NaN(h, 1); ZhFit * BQ(:, jq)];

        % Bootstrap
        boot_samples = zeros(nBoot, size(Zh, 2));
        for b = 1:nBoot
            % Moving-block bootstrap (Kunsch 1989), block = max(12, h): h-step targets
            % are serially dependent, so iid resampling understates uncertainty.
            % Rows with NaN (e.g. the NGPI/NOPI burn-in) are excluded.
            idx = blockBootIdx(n, max(12, h), all(isfinite([yh(:), Zh]), 2));
            Zh_boot = Zh(idx, :);
            yh_boot = yh(idx);
            bq_boot = rqSafe(Zh_boot, yh_boot, q);   % dummy may be absent in a resample
            boot_samples(b, :) = bq_boot';
        end

        cov_q = cov(boot_samples);
        se_boot = stdOmitNaN(boot_samples);
        pvals = 2 * (1 - normcdf(abs(BQ(:, jq)' ./ se_boot)));
        SE_boot(:, jq) = se_boot';

     if ismember(round(q, 4), round(plot_qs, 4))
        for i = 1:length(var_label_all)
                ci_low = BQ(i, jq) - 1.96 * se_boot(i);
                ci_high = BQ(i, jq) + 1.96 * se_boot(i);
                ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
                stars = ''; if pvals(i) < 0.01, stars = '***'; elseif pvals(i) < 0.05, stars = '**'; elseif pvals(i) < 0.1, stars = '*'; end
                row = {h, q, var_label_all{i}, BQ(i, jq), se_boot(i), pvals(i), ci_str};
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
        coef_by_quantile(h).coef = BQ(2, :); % Gas price coefficient
        coef_by_quantile(h).coef_ip = BQ(3, :);      % Diff_IP
        %coef_by_quantile(h).coef_ngpi = BQ(4, :);    % NGPI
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
    yhat_q05 = ZhFit * BQ(:, jq05);
    yhat_q50 = ZhFit * BQ(:, jq50);
    yhat_q95 = ZhFit * BQ(:, jq95);
    yhat_ols = ZhFit * B2;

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
    xlabel('Gas Price Change');
    filename = fullfile(FigSubFolder, ['IPIvGasPrice_M', num2str(h), '.pdf']);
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


%% ROLLING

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

raw_y = X(:, strcmp(Mnem, 'Diff_IP'));  % original series
Yh = NaN(length(raw_y), max(H));        % preallocate targets

% Compute h-step ahead target: y(t+h)
for h_iter = H
    Yh(1:end - h_iter, h_iter) = raw_y((1 + h_iter):end);
end

selectedH = [1, 3, 6, 12];
coef_by_quantile = struct();
coef_matrix = [];

%[coef_by_quantile, coef_matrix] = run_static_qr( ...
%    y, Diff_GP, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder);
window_size = 24;

raw_y = Diff_IP;
Yh = NaN(length(raw_y), max(H));
for h_iter = H
    Yh(1:end - h_iter, h_iter) = raw_y((1 + h_iter):end);
end

[coef_by_quantile, predictions_q, predictions_ols, BQ_final_store] = ...
    run_rolling_forecast(Yh, Diff_GP, Diff_IP, Time, [1,3], QQ, plot_qs, ...
                         window_size, nBoot, var_label, 'RollFig', 'RollTab');

rolling_horizons = [1, 3];
for i = 1:length(rolling_horizons)
    h = rolling_horizons(i);
    y = Yh(:, h);
    Z = [ones(length(y), 1), Diff_GP, Diff_IP];
    BQ = BQ_final_store(h).BQ;
    plot_rolling_forecast(Time, y, Z, predictions_q(h).values, predictions_ols(h).values, ...
                          h, QQ, plot_qs, var_label, window_size, 'RollFig', BQ);
end


%% FOR ENERGY %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Folder to store figures
FigSubFolder = ['FigExploratory_Energy', specTag];
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = ['TabExploratory_Energy', specTag];
if ~exist(TabFolder, 'dir')
    mkdir(TabFolder);
end


% Load data and fix forecast settings
load('DataIP_GaR_MIG_-_energy_(except_section_E).mat', 'X', 'Time', 'Mnem')

% Use 2004-2023 subsample
jtFirst = find(year(Time) == 2004 & month(Time) ==  1);
jtLast  = find(year(Time) == 2023 & month(Time) == 12);
Time = Time(jtFirst:jtLast);
X = X(jtFirst:jtLast, :);
clear('jtFirst', 'jtLast')

% Extract relevant data
Diff_IP = X(:, strcmp(Mnem, 'Diff_IP')); % Industrial Production Index (First Differences)
Diff_GP = X(:, strcmp(Mnem, 'Diff_GP')); % Gas Prices (First Differences)

%% Inference

% Settings
H = [1:12];          % Horizons to forecast (# of months ahead)
QQ = 0.05:0.05:0.95; % Quantiles to estimate in quantile regressions

plot_qs = [0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95]; % Quantiles with which perform quantile regression "quantreg"

var_label = {'Intercept', 'Diff_GP', 'Diff_IP'};

nBoot = 1000;

%
%H = [1, 3]: Forecast horizons (e.g., 1-month and 3-month predictions).
%QQ = 0.05:0.50:0.95: The set of quantiles to estimate (0.05, 0.10, etc.).

% Indices for selected quantiles
[~, jq05] = min(abs(QQ - 0.05));
[~, jq10] = min(abs(QQ - 0.10));
[~, jq25] = min(abs(QQ - 0.25));
[~, jq50] = min(abs(QQ - 0.50));
[~, jq75] = min(abs(QQ - 0.75));
[~, jq90] = min(abs(QQ - 0.90));
[~, jq95] = min(abs(QQ - 0.95));


%Finds the indices in QQ that correspond to 0.05, 0.50, and 0.95 quantiles.
%These will be used later for quantile regression.
%%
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


%% STATIC

%[coef_by_quantile, coef_matrix] = run_static_qr( ...
%    y, Diff_GP, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder);

% COVID dummy and (robustness) CISS for this sample
covD = [];
if useCovidDummy, covD = covidDummy(Time); end
CISSx = []; ciss_names = {};
if useCISS, CISSx = loadCISS(Time, 'EA'); ciss_names = {'CISS'}; end
var_label_all = [var_label, ciss_names];
if useCovidDummy, var_label_all{end + 1} = 'COVID_dummy'; end

run_static_qr(y, Diff_GP, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder, ...
    'independent_var_names', {'Nat. Gas Price Change', 'IP Index'}, ...
    'dependent_var_name', 'IP Index', ...
    'extra_regressors', CISSx, 'extra_names', ciss_names, 'target_dummy', covD);

%%

for h = H % The script iterates over different forecast horizons (1-month, 2-months, ..., 12-months forecasts).
    
    % Regression Table
    varNames = {'Horizon', 'Quantile', 'Variable', 'Coefficient', 'SE', 'Pval', 'CI'};
    resultsTable = table([], [], [], [], [], [], [], 'VariableNames', varNames);

    % Build Y and Z matrices
    yh = y((h + 1):end);
    Z = [ones(length(y), 1), Diff_GP, Diff_IP, CISSx];
    Zh = Z(1:(end - h), :);
    ZhFit = Zh;                       % fitted values / plots: dummy = 0
    if useCovidDummy
        Zh = [Zh, targetDummy(covD, h, false)];
        ZhFit = [ZhFit, zeros(size(ZhFit, 1), 1)];
    end

    % OLS Regression
    B2 = Zh \ yh;
    Y2 = [NaN(h, 1); ZhFit * B2];

    % Manual Std Errors
    n = size(Zh, 1);
    k = size(Zh, 2);
    residuals = yh - Zh * B2;
    s2 = sum(residuals .^ 2) / (n - k);
    covB = s2 * inv(Zh' * Zh);
    se_ols = sqrt(diag(covB));

    for i = 1:length(var_label_all)
        ci_low = B2(i) - 1.96 * se_ols(i);
        ci_high = B2(i) + 1.96 * se_ols(i);
        ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
        t_stat = abs(B2(i) / se_ols(i));
        pval = 2 * (1 - tcdf(t_stat, n - k));
        stars = ''; if pval < 0.01, stars = '***'; elseif pval < 0.05, stars = '**'; elseif pval < 0.1, stars = '*'; end
        row = {h, 'OLS', var_label_all{i}, B2(i), se_ols(i), pval, ci_str};
        resultsTable = [resultsTable; row];
    end


    % Unified Quantile Regression + Bootstrap
    %resultsTable = table([], [], [], [], [], [], [], 'VariableNames', {'Horizon', 'Quantile', 'Variable', 'Coefficient', 'SE', 'Pval', 'CI'});

    BQ = zeros(k, length(QQ));
    SE_boot = zeros(k, length(QQ));

    for jq = 1:length(QQ)
        q = QQ(jq);
        BQ(:, jq) = rq(Zh, yh, q);
        YQ(:, jq) = [NaN(h, 1); ZhFit * BQ(:, jq)];

        % Bootstrap
        boot_samples = zeros(nBoot, size(Zh, 2));
        for b = 1:nBoot
            % Moving-block bootstrap (Kunsch 1989), block = max(12, h): h-step targets
            % are serially dependent, so iid resampling understates uncertainty.
            % Rows with NaN (e.g. the NGPI/NOPI burn-in) are excluded.
            idx = blockBootIdx(n, max(12, h), all(isfinite([yh(:), Zh]), 2));
            Zh_boot = Zh(idx, :);
            yh_boot = yh(idx);
            bq_boot = rqSafe(Zh_boot, yh_boot, q);   % dummy may be absent in a resample
            boot_samples(b, :) = bq_boot';
        end

        cov_q = cov(boot_samples);
        se_boot = stdOmitNaN(boot_samples);
        pvals = 2 * (1 - normcdf(abs(BQ(:, jq)' ./ se_boot)));
        SE_boot(:, jq) = se_boot';

     if ismember(round(q, 4), round(plot_qs, 4))
        for i = 1:length(var_label_all)
                ci_low = BQ(i, jq) - 1.96 * se_boot(i);
                ci_high = BQ(i, jq) + 1.96 * se_boot(i);
                ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
                stars = ''; if pvals(i) < 0.01, stars = '***'; elseif pvals(i) < 0.05, stars = '**'; elseif pvals(i) < 0.1, stars = '*'; end
                row = {h, q, var_label_all{i}, BQ(i, jq), se_boot(i), pvals(i), ci_str};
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
        coef_by_quantile(h).coef = BQ(2, :); % Gas price coefficient
        coef_by_quantile(h).coef_ip = BQ(3, :);      % Diff_IP
        %coef_by_quantile(h).coef_ngpi = BQ(4, :);    % NGPI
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
    yhat_q05 = ZhFit * BQ(:, jq05);
    yhat_q50 = ZhFit * BQ(:, jq50);
    yhat_q95 = ZhFit * BQ(:, jq95);
    yhat_ols = ZhFit * B2;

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
    xlabel('Gas Price Change');
    filename = fullfile(FigSubFolder, ['IPIvGasPrice_M', num2str(h), '.pdf']);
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



%% ROLLING

% Folder to store figures
FigSubFolder = 'RollFig_Energy';
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = 'RollTab_Energy';
if ~exist(TabFolder, 'dir')
    mkdir(TabFolder);
end


%[coef_by_quantile, coef_matrix] = run_static_qr( ...
%    y, Diff_GP, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder);
window_size = 24;

raw_y = Diff_IP;
Yh = NaN(length(raw_y), max(H));
for h_iter = H
    Yh(1:end - h_iter, h_iter) = raw_y((1 + h_iter):end);
end

[coef_by_quantile, predictions_q, predictions_ols, BQ_final_store] = ...
    run_rolling_forecast(Yh, Diff_GP, Diff_IP, Time, [1,3], QQ, plot_qs, ...
                         window_size, nBoot, var_label, 'RollFig_Energy', 'RollTab_Energy');

rolling_horizons = [1, 3];
for i = 1:length(rolling_horizons)
    h = rolling_horizons(i);
    y = Yh(:, h);
    Z = [ones(length(y), 1), Diff_GP, Diff_IP];
    BQ = BQ_final_store(h).BQ;
    plot_rolling_forecast(Time, y, Z, predictions_q(h).values, predictions_ols(h).values, ...
                          h, QQ, plot_qs, var_label, window_size, 'RollFig_Energy', BQ);
end


%% DURABLE CONSUMER GOODS

% Folder to store figures
FigSubFolder = ['FigExploratory_DCG', specTag];
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = ['TabExploratory_DCG', specTag];
if ~exist(TabFolder, 'dir')
    mkdir(TabFolder);
end

% Load data and fix forecast settings
load('datasets_mat/DataIP_GaR_MIG_-_durable_consumer_goods.mat', 'X', 'Time', 'Mnem')

% Use 2004-2023 subsample
jtFirst = find(year(Time) == 2004 & month(Time) ==  1);
jtLast  = find(year(Time) == 2023 & month(Time) == 12);
Time = Time(jtFirst:jtLast);
X = X(jtFirst:jtLast, :);
clear('jtFirst', 'jtLast')

% Extract relevant data
Diff_IP = X(:, strcmp(Mnem, 'Diff_IP')); % Industrial Production Index (First Differences)
Diff_GP = X(:, strcmp(Mnem, 'Diff_GP')); % Gas Prices (First Differences)

%% Inference

% Settings
H = [1:12];          % Horizons to forecast (# of months ahead)
QQ = 0.05:0.05:0.95; % Quantiles to estimate in quantile regressions

plot_qs = [0.0500, 0.5000, 0.9500]; % Quantiles with which perform quantile regression "quantreg"

var_label = {'Intercept', 'Diff_GP', 'Diff_IP'};

nBoot = 1000;
ylimsScatter = [NaN, NaN];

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


%% STATIC

% COVID dummy and (robustness) CISS for this sample
covD = [];
if useCovidDummy, covD = covidDummy(Time); end
CISSx = []; ciss_names = {};
if useCISS, CISSx = loadCISS(Time, 'EA'); ciss_names = {'CISS'}; end
var_label_all = [var_label, ciss_names];
if useCovidDummy, var_label_all{end + 1} = 'COVID_dummy'; end

run_static_qr( ...
    y, Diff_GP, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder, ...
    'extra_regressors', CISSx, 'extra_names', ciss_names, 'target_dummy', covD);


%% NON DURABLE CG

% Folder to store figures
FigSubFolder = ['FigExploratory_NDCG', specTag];
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = ['TabExploratory_NDCG', specTag];
if ~exist(TabFolder, 'dir')
    mkdir(TabFolder);
end


% Load data and fix forecast settings
load('datasets_mat/DataIP_GaR_MIG_-_non-durable_consumer_goods.mat', 'X', 'Time', 'Mnem')

% Use 2004-2023 subsample
jtFirst = find(year(Time) == 2004 & month(Time) ==  1);
jtLast  = find(year(Time) == 2023 & month(Time) == 12);
Time = Time(jtFirst:jtLast);
X = X(jtFirst:jtLast, :);
clear('jtFirst', 'jtLast')

% Extract relevant data
Diff_IP = X(:, strcmp(Mnem, 'Diff_IP')); % Industrial Production Index (First Differences)
Diff_GP = X(:, strcmp(Mnem, 'Diff_GP')); % Gas Prices (First Differences)

%% Inference

% Settings
H = [1:12];          % Horizons to forecast (# of months ahead)
QQ = 0.05:0.05:0.95; % Quantiles to estimate in quantile regressions

plot_qs = [0.0500, 0.5000, 0.9500]; % Quantiles with which perform quantile regression "quantreg"

var_label = {'Intercept', 'Diff_GP', 'Diff_IP'};

nBoot = 1000;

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


%% STATIC

% COVID dummy and (robustness) CISS for this sample
covD = [];
if useCovidDummy, covD = covidDummy(Time); end
CISSx = []; ciss_names = {};
if useCISS, CISSx = loadCISS(Time, 'EA'); ciss_names = {'CISS'}; end
var_label_all = [var_label, ciss_names];
if useCovidDummy, var_label_all{end + 1} = 'COVID_dummy'; end

run_static_qr( ...
    y, Diff_GP, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder, ...
    'extra_regressors', CISSx, 'extra_names', ciss_names, 'target_dummy', covD);


%% CAPITAL GOODS


% Folder to store figures
FigSubFolder = ['FigExploratory_CAPITAL', specTag];
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = ['TabExploratory_CAPITAL', specTag];
if ~exist(TabFolder, 'dir')
    mkdir(TabFolder);
end


% Load data and fix forecast settings
load('datasets_mat/DataIP_GaR_MIG_-_capital_goods.mat', 'X', 'Time', 'Mnem')

% Use 2004-2023 subsample
jtFirst = find(year(Time) == 2004 & month(Time) ==  1);
jtLast  = find(year(Time) == 2023 & month(Time) == 12);
Time = Time(jtFirst:jtLast);
X = X(jtFirst:jtLast, :);
clear('jtFirst', 'jtLast')

% Extract relevant data
Diff_IP = X(:, strcmp(Mnem, 'Diff_IP')); % Industrial Production Index (First Differences)
Diff_GP = X(:, strcmp(Mnem, 'Diff_GP')); % Gas Prices (First Differences)

%% Inference

% Settings
H = [1:12];          % Horizons to forecast (# of months ahead)
QQ = 0.05:0.05:0.95; % Quantiles to estimate in quantile regressions

plot_qs = [0.0500, 0.5000, 0.9500]; % Quantiles with which perform quantile regression "quantreg"

var_label = {'Intercept', 'Diff_GP', 'Diff_IP'};

nBoot = 1000;
ylimsScatter = [NaN, NaN];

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


% STATIC
% COVID dummy and (robustness) CISS for this sample
covD = [];
if useCovidDummy, covD = covidDummy(Time); end
CISSx = []; ciss_names = {};
if useCISS, CISSx = loadCISS(Time, 'EA'); ciss_names = {'CISS'}; end
var_label_all = [var_label, ciss_names];
if useCovidDummy, var_label_all{end + 1} = 'COVID_dummy'; end

run_static_qr( ...
    y, Diff_GP, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder, ...
    'extra_regressors', CISSx, 'extra_names', ciss_names, 'target_dummy', covD);


