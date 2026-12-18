%% FRANCE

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
%%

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

% Specification (Dec 2026): IP lag + price variable + COVID dummy (main),
% + France's own CISS ('FR', useCISS = true) as robustness. The dummy marks
% Mar-Jun 2020 and is dropped automatically in pre-2020 sections. Output
% folders carry specTag.
useCovidDummy = true;
useCISS       = false;
% RunAllSpecs.m overrides these through appdata (it survives the clear above)
if isappdata(0, 'GaR_useCovidDummy'), useCovidDummy = getappdata(0, 'GaR_useCovidDummy'); end
if isappdata(0, 'GaR_useCISS'),       useCISS       = getappdata(0, 'GaR_useCISS');       end
specTag = '';
if ~useCovidDummy, specTag = [specTag, '_noDUM']; end
if useCISS,        specTag = [specTag, '_CISS'];  end

% Folder to store figures
FigSubFolder = ['FRA_FigExploratory', specTag];
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = ['FRA_TabExploratory', specTag];
if ~exist(TabFolder, 'dir')
    mkdir(TabFolder);
end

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



%Defines the folder where generated figures will be saved (FigSubFolder).
%Checks if the folder exists using exist(FigSubFolder, 'dir').
%If the folder doesnit exist, it creates one using mkdir(FigSubFolder).

% Load data and fix forecast settings
load('France/Manufacturing_DataIP_GaR.mat', 'X', 'Time', 'Mnem')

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
logGP = 100*log(X(:, strcmp(Mnem, 'GAS_PRICE')));

% Hamilton (1996) 12-month net price increase on p = 100*log(P), computed
% by netIncrease.m (single definition for the whole project). The first 12
% months have no full look-back window and are NaN, so they are excluded
% from estimation instead of entering as artificial zeros.
NGPI = netIncrease(X(:, strcmp(Mnem, 'GAS_PRICE')), 12);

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


% Indices for selected quantiles
[~, jq05] = min(abs(QQ - 0.05));
[~, jq10] = min(abs(QQ - 0.10));
[~, jq25] = min(abs(QQ - 0.25));
[~, jq50] = min(abs(QQ - 0.50));
[~, jq75] = min(abs(QQ - 0.75));
[~, jq90] = min(abs(QQ - 0.90));
[~, jq95] = min(abs(QQ - 0.95));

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

%run_static_qr(y, NGPI, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder);
% COVID dummy (only if this sample contains flagged months) and
% (robustness) France's own CISS
covD = [];
if useCovidDummy
    covD = covidDummy(Time);
    if ~any(covD), covD = []; end   % pre-2020 sample: no flagged month, no dummy
end
CISSx = []; ciss_names = {};
if useCISS, CISSx = loadCISS(Time, 'FR'); ciss_names = {'CISS'}; end

run_static_qr(y, Diff_GP, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder, ...
    'independent_var_names', {'Nat. Gas Price Change', 'IP Index'}, ...
    'dependent_var_name', 'IP Index', ...
    'extra_regressors', CISSx, 'extra_names', ciss_names, 'target_dummy', covD);


%% NGPI

% Folder to store figures
FigSubFolder = ['FRA_FigExploratory_NGPI', specTag];
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = ['FRA_TabExploratory_NGPI', specTag];
if ~exist(TabFolder, 'dir')
    mkdir(TabFolder);
end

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

% Settings
H = [1:12];          % Horizons to forecast (# of months ahead)
QQ = 0.05:0.05:0.95; % Quantiles to estimate in quantile regressions

plot_qs = [0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95]; % Quantiles with which perform quantile regression "quantreg"

var_label = {'Intercept', 'NGPI', 'Diff_IP'};

nBoot = 1000;


% Indices for selected quantiles
[~, jq05] = min(abs(QQ - 0.05));
[~, jq10] = min(abs(QQ - 0.10));
[~, jq25] = min(abs(QQ - 0.25));
[~, jq50] = min(abs(QQ - 0.50));
[~, jq75] = min(abs(QQ - 0.75));
[~, jq90] = min(abs(QQ - 0.90));
[~, jq95] = min(abs(QQ - 0.95));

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

%run_static_qr(y, NGPI, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder);
% COVID dummy (only if this sample contains flagged months) and
% (robustness) France's own CISS
covD = [];
if useCovidDummy
    covD = covidDummy(Time);
    if ~any(covD), covD = []; end   % pre-2020 sample: no flagged month, no dummy
end
CISSx = []; ciss_names = {};
if useCISS, CISSx = loadCISS(Time, 'FR'); ciss_names = {'CISS'}; end

run_static_qr(y, NGPI, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder, ...
    'independent_var_names', {'NGPI', 'IP Index'}, ...
    'dependent_var_name', 'IP Index', ...
    'extra_regressors', CISSx, 'extra_names', ciss_names, 'target_dummy', covD);


%% FOR ENERGY %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Folder to store figures
FigSubFolder = ['FRA_FigExploratory_Energy', specTag];
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = ['FRA_TabExploratory_Energy', specTag];
if ~exist(TabFolder, 'dir')
    mkdir(TabFolder);
end


% Load data and fix forecast settings
load('France/MIG - energy (except section E)_DataIP_GaR.mat', 'X', 'Time', 'Mnem')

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


% Indices for selected quantiles
[~, jq05] = min(abs(QQ - 0.05));
[~, jq10] = min(abs(QQ - 0.10));
[~, jq25] = min(abs(QQ - 0.25));
[~, jq50] = min(abs(QQ - 0.50));
[~, jq75] = min(abs(QQ - 0.75));
[~, jq90] = min(abs(QQ - 0.90));
[~, jq95] = min(abs(QQ - 0.95));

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

%run_static_qr(y, NGPI, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder);
% COVID dummy (only if this sample contains flagged months) and
% (robustness) France's own CISS
covD = [];
if useCovidDummy
    covD = covidDummy(Time);
    if ~any(covD), covD = []; end   % pre-2020 sample: no flagged month, no dummy
end
CISSx = []; ciss_names = {};
if useCISS, CISSx = loadCISS(Time, 'FR'); ciss_names = {'CISS'}; end

run_static_qr(y, Diff_GP, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder, ...
    'independent_var_names', {'Nat. Gas Price Change', 'IP Index'}, ...
    'dependent_var_name', 'IP Index', ...
    'extra_regressors', CISSx, 'extra_names', ciss_names, 'target_dummy', covD);

%% NGPI ENERGY

% Folder to store figures
FigSubFolder = ['FRA_FigExploratory_NGPI_Energy', specTag];
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = ['FRA_TabExploratory_NGPI_Energy', specTag];
if ~exist(TabFolder, 'dir')
    mkdir(TabFolder);
end

% NGPI recomputed on this section's data (X = energy-sector file loaded above);
% previously the manufacturing NGPI left in the workspace was reused.
NGPI = netIncrease(X(:, strcmp(Mnem, 'GAS_PRICE')), 12);   % Hamilton on 100*log(P); NaN for first 12 months
assert(numel(NGPI) == size(X, 1));

%Defines the folder where generated figures will be saved (FigSubFolder).
%Checks if the folder exists using exist(FigSubFolder, 'dir').
%If the folder doesnit exist, it creates one using mkdir(FigSubFolder).


%% Inference

% Settings
H = [1:12];          % Horizons to forecast (# of months ahead)
QQ = 0.05:0.05:0.95; % Quantiles to estimate in quantile regressions

plot_qs = [0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95]; % Quantiles with which perform quantile regression "quantreg"

var_label = {'Intercept', 'NGPI', 'Diff_IP'};

nBoot = 1000;


% Indices for selected quantiles
[~, jq05] = min(abs(QQ - 0.05));
[~, jq10] = min(abs(QQ - 0.10));
[~, jq25] = min(abs(QQ - 0.25));
[~, jq50] = min(abs(QQ - 0.50));
[~, jq75] = min(abs(QQ - 0.75));
[~, jq90] = min(abs(QQ - 0.90));
[~, jq95] = min(abs(QQ - 0.95));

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

%run_static_qr(y, NGPI, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder);
% COVID dummy (only if this sample contains flagged months) and
% (robustness) France's own CISS
covD = [];
if useCovidDummy
    covD = covidDummy(Time);
    if ~any(covD), covD = []; end   % pre-2020 sample: no flagged month, no dummy
end
CISSx = []; ciss_names = {};
if useCISS, CISSx = loadCISS(Time, 'FR'); ciss_names = {'CISS'}; end

run_static_qr(y, NGPI, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder, ...
    'independent_var_names', {'NGPI', 'IP Index'}, ...
    'dependent_var_name', 'IP Index', ...
    'extra_regressors', CISSx, 'extra_names', ciss_names, 'target_dummy', covD);

%% OIL

% Folder to store figures
FigSubFolder = ['FRA_FigExploratory_Oil', specTag];
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = ['FRA_TabExploratory_Oil', specTag];
if ~exist(TabFolder, 'dir')
    mkdir(TabFolder);
end

%Defines the folder where generated figures will be saved (FigSubFolder).
%Checks if the folder exists using exist(FigSubFolder, 'dir').
%If the folder doesnit exist, it creates one using mkdir(FigSubFolder).


%% Inference

% Settings
H = [1:12];          % Horizons to forecast (# of months ahead)
QQ = 0.05:0.05:0.95; % Quantiles to estimate in quantile regressions

plot_qs = [0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95]; % Quantiles with which perform quantile regression "quantreg"

var_label = {'Intercept', 'Diff_BP', 'Diff_IP'};

nBoot = 1000;


% Indices for selected quantiles
[~, jq05] = min(abs(QQ - 0.05));
[~, jq10] = min(abs(QQ - 0.10));
[~, jq25] = min(abs(QQ - 0.25));
[~, jq50] = min(abs(QQ - 0.50));
[~, jq75] = min(abs(QQ - 0.75));
[~, jq90] = min(abs(QQ - 0.90));
[~, jq95] = min(abs(QQ - 0.95));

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

%run_static_qr(y, NGPI, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder);
% COVID dummy (only if this sample contains flagged months) and
% (robustness) France's own CISS
covD = [];
if useCovidDummy
    covD = covidDummy(Time);
    if ~any(covD), covD = []; end   % pre-2020 sample: no flagged month, no dummy
end
CISSx = []; ciss_names = {};
if useCISS, CISSx = loadCISS(Time, 'FR'); ciss_names = {'CISS'}; end

run_static_qr(y, Diff_BP, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder, ...
    'independent_var_names', {'Brent Price Change', 'IP Index'}, ...
    'dependent_var_name', 'IP Index', ...
    'extra_regressors', CISSx, 'extra_names', ciss_names, 'target_dummy', covD);
