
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

% Set folders
inputFolder = 'sector_datasets';
figFolder = 'MULTI_FigExploratory';
tabFolder = 'MULTI_TabExploratory';

if ~exist(figFolder, 'dir'), mkdir(figFolder); end
if ~exist(tabFolder, 'dir'), mkdir(tabFolder); end

% File list
files = dir(fullfile(inputFolder, '*.csv'));

%% Process each dataset
for fileIdx = 1:length(files)
    filename = files(fileIdx).name;
    fprintf('Processing %s...\n', filename);
    [~, baseName, ~] = fileparts(filename);

    % Clean up the dataset name for display in plots
    % Remove redundant prefixes like "DataIP_GaR_" that might appear multiple times
    cleanDatasetName = baseName;
    while contains(cleanDatasetName, 'DataIP_GaR_')
        cleanDatasetName = strrep(cleanDatasetName, 'DataIP_GaR_', '');
    end

    % Replace underscores with spaces or hyphens to avoid LaTeX interpretation issues
    displayName = strrep(cleanDatasetName, '_-_', ' - ');
    displayName = strrep(displayName, '_', ' ');

    datasetFolder = fullfile('output_by_dataset', baseName); % main folder for each dataset
    figSubFolder = fullfile(datasetFolder, 'figures');
    tabSubFolder = fullfile(datasetFolder, 'tables');
    
    if ~exist(figSubFolder, 'dir'), mkdir(figSubFolder); end
    if ~exist(tabSubFolder, 'dir'), mkdir(tabSubFolder); end

    % Load & Transform Data
    fullpath = fullfile(inputFolder, filename);
    opts = detectImportOptions(fullpath);
    opts.SelectedVariableNames = {'Time', 'IP', 'IP_t1', 'GAS_PRICE', 'GAS_PRICE_t1'};
    DATA = readtable(fullpath, opts);
    Time = datetime(DATA.Time, 'InputFormat', 'yyyy/MM/dd');
    logIP = 100*log(DATA.IP);
    logGP = 100*log(DATA.GAS_PRICE);
    logIP_t1 = 100*log(DATA.IP_t1);
    logGP_t1 = 100*log(DATA.GAS_PRICE_t1);

    Diff_IP = logIP - logIP_t1;
    Diff_GP = logGP - logGP_t1;
    Growth_IP = 100*((DATA.IP - DATA.IP_t1)./DATA.IP_t1);
    Growth_GP = 100*((DATA.GAS_PRICE - DATA.GAS_PRICE_t1)./DATA.GAS_PRICE_t1);
    logGrowth_IP = 100*(Diff_IP./logIP_t1);
    logGrowth_GP = 100*(Diff_GP./logGP_t1);

    X = [DATA.IP, DATA.IP_t1, DATA.GAS_PRICE, DATA.GAS_PRICE_t1, Diff_IP, Diff_GP, Growth_IP, Growth_GP, logGrowth_IP, logGrowth_GP];
    Mnem = {'IP', 'IP_t1', 'GAS_PRICE', 'GAS_PRICE_t1', 'Diff_IP', 'Diff_GP', 'Growth_IP', 'Growth_GP', 'logGrowth_IP', 'logGrowth_GP'};

    assert(length(Time) == size(X, 1));
    save(fullfile(inputFolder, ['DataIP_GaR_' baseName '.mat']), 'X', 'Time', 'Mnem');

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
    fprintf('Summary Statistics for IPI (First Differences)\n:');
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
    writetable(summaryTable_IPI, fullfile(tabSubFolder, ['Summary_Stats_IPI_' baseName '.csv']));
    writetable(summaryTable_Gas, fullfile(tabSubFolder, ['Summary_Stats_GasPrice_' baseName '.csv']));
    
    %Finds the indices of the first and last data points corresponding to January 2004 and December 2023.
    %Extracts the time range by selecting only rows between jtFirst and jtLast in Time and X.
    %Clears temporary variables (jtFirst, jtLast) to free memory.
    
    % Plot Histograms
    
    % For IPI
    figure;
    histogram(Diff_IP, 'NumBins', 100, 'Normalization', 'pdf');
    hold on;
    [f, xi] = ksdensity(Diff_IP); % Kernel Density Estimation
    plot(xi, f, '-r', 'LineWidth', 2); % Plot the density curve
    hold off;
    xlabel('log IPI (First Differences)'); ylabel('Density');
    title(['Histogram of IPI']);
    filename = fullfile(figSubFolder, 'Histogram_KDE_IPI.pdf');
    printpdf(gcf, filename);
    clear filename;
    
    % For Gas Prices
    figure;
    histogram(Diff_GP, 'NumBins', 100, 'Normalization', 'pdf');
    hold on;
    [f, xi] = ksdensity(Diff_GP); % Kernel Density Estimation
    plot(xi, f, '-r', 'LineWidth', 2); % Plot the density curve
    hold off;
    xlabel('log Gas Prices (First Differences)'); ylabel('Density');
    title('Histogram of Gas Prices');
    filename = fullfile(figSubFolder, 'Histogram_KDE_GP.pdf');
    printpdf(gcf, filename);
    clear filename;
    
    % Plot QQ-Plots
    figure;
    qqplot(Diff_IP);
    title('QQ Plot of log IP Index in First DIfferences');
    filename = fullfile(figSubFolder, 'QQPlot_IPI.pdf');
    printpdf(gcf, filename);
    clear filename;
    
    figure;
    qqplot(Diff_GP);
    title('QQ Plot of log Gas Price in First DIfferences');
    filename = fullfile(figSubFolder, 'QQPlot_GasPrice.pdf');
    printpdf(gcf, filename);
    clear filename;
    
    % Boxplots for Outlier Detection
    figure;
    boxplot(Diff_IP);
    title('Boxplot of log IP Index in First DIfferences');
    ylabel('log IP Index');
    filename = fullfile(figSubFolder, 'Boxplot_IPI.pdf');
    printpdf(gcf, filename);
    clear filename;
    
    figure;
    boxplot(Diff_GP);
    title('Boxplot of log Gas Price in First DIfferences');
    ylabel('log Gas Price');
    filename = fullfile(figSubFolder, 'Boxplot_GasPrice.pdf');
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
    
    filename = fullfile(figSubFolder, 'IP_GP.pdf');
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
    filename = fullfile(figSubFolder, 'IP.pdf');
    printpdf(f, filename);
    clear('f', 'filename')
    
    %
    f = figure;
    plot(Time, X(:, strcmp(Mnem, 'GAS_PRICE')))
    ylabel('Gas Prices (Levels)');
    datetick('x', 'yyyy')
    filename = fullfile(figSubFolder, 'GP.pdf');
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
    
    filename = fullfile(figSubFolder, 'IP_GP_LEVELS.pdf');
    printpdf(f, filename);
    clear('f', 'filename')
    
    % fullfile(FigSubFolder, 'IP_GP.pdf') constructs the file path for saving.
    % printpdf(f, filename); saves the figure as a PDF.
    % clear('f', 'filename') removes temporary variables from memory.


    % filenameSafe = strrep(displayName, ' ', '_'); % Make the display name safe for filenames

    
    %% Inference
    
    % Settings
H = [1:12];          % Horizons to forecast (# of months ahead)
QQ = 0.05:0.05:0.95; % Quantiles to estimate in quantile regressions

plot_qs = [0.0500, 0.5000, 0.9500]; % Quantiles with which perform quantile regression "quantreg"

var_label = {'Intercept', 'Diff_GP', 'Diff_IP'};

nBoot = 1000;

%
%H = [1, 3]: Forecast horizons (e.g., 1-month and 3-month predictions).
%QQ = 0.05:0.50:0.95: The set of quantiles to estimate (0.05, 0.10, etc.).

% Indices for selected quantiles
[~, jq05] = min(abs(QQ - 0.0500));
[~, jq50] = min(abs(QQ - 0.5000));
[~, jq95] = min(abs(QQ - 0.9500));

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
        Z = [ones(length(y), 1), Diff_GP, Diff_IP];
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
            coef_by_quantile(h).coef = BQ(2, :); % Gas price coefficient
            coef_by_quantile(h).se = SE_boot(2, :);
            coef_by_quantile(h).ci_low = BQ(2, :) - 1.96 * SE_boot(2, :);
            coef_by_quantile(h).ci_high = BQ(2, :) + 1.96 * SE_boot(2, :);
        end
    
        for q = plot_qs
            [~, jq] = min(abs(QQ - q));
            coef_val = BQ(2, jq);
            se_val = SE_boot(2, jq);
            ci_low = coef_val - 1.96 * se_val;
            ci_high = coef_val + 1.96 * se_val;
            coef_matrix = [coef_matrix; h, q, coef_val, se_val, ci_low, ci_high];
        end
    
        % In-sample predictions
        yhat_q05 = Zh * BQ(:, jq05);
        yhat_q50 = Zh * BQ(:, jq50);
        yhat_q95 = Zh * BQ(:, jq95);
        yhat_ols = Zh * B2;
    
        % Straight lines: first to last sorted by X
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
        filenameSafe = strrep(displayName, ' ', '_'); % Make the display name safe for filenames
        printpdf(f, filename);
        clear('f', 'filename');
    end
    
    
    %% Plot coefficients of Gas Price across quantiles for selected lags
    
    for i = 1:length(selectedH)
        h = selectedH(i);
        coef = coef_by_quantile(h).coef;
        ci_low = coef_by_quantile(h).ci_low;
        ci_high = coef_by_quantile(h).ci_high;
    
        f = figure;
        hold on; box on;
    
        % Confidence band (gray fill)
        fill([QQ, fliplr(QQ)], [ci_low, fliplr(ci_high)], ...
             [0.7 0.7 0.7], 'FaceAlpha', 0.5, 'EdgeColor', 'none');
    
        % Coefficient line in consistent color
        plot(QQ, coef, '-r', 'LineWidth', 2);
    
        % Zero line
        yline(0, '--k', 'LineWidth', 1);
    
        hold off;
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
        ci_low = coef_matrix(mask, 5);
        ci_high = coef_matrix(mask, 6);
    
        f = figure;
        hold on; box on;
        fill([h_vec' fliplr(h_vec')], [ci_low' fliplr(ci_high')], ...
             [0.7 0.7 0.7], 'FaceAlpha', 0.4, 'EdgeColor', 'none', 'HandleVisibility', 'off'); % gray CI
        plot(h_vec, coef, '-r', 'LineWidth', 2); % red line
    
        % Zero line
        yline(0, '--k', 'LineWidth', 1);
    
    
        xlabel('Horizon'); ylabel('Gas Price Coefficient');
        title(sprintf('Gas Price Coefficients (Q %.2f)', q));
        filename = fullfile(FigSubFolder, sprintf('GasPriceCoeff_Q%.2f_vs_Horizon.pdf', q));
        printpdf(f, filename);
        clear f;
    end
end
fprintf('All datasets processed.\n');
