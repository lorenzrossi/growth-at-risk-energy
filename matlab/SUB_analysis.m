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

% Specification (Dec 2026): IP lag + gas price growth (Diff_GP) (main), + CISS (robustness,
% useCISS = true). The pre-2020 sections contain no COVID month, so the
% dummy is dropped there automatically; it enters only in the 2004-2023
% sections. Output folders carry specTag.
useCovidDummy = true;
useCISS       = false;
% RunAllSpecs.m overrides these through appdata (it survives the clear above)
if isappdata(0, 'GaR_useCovidDummy'), useCovidDummy = getappdata(0, 'GaR_useCovidDummy'); end
if isappdata(0, 'GaR_useCISS'),       useCISS       = getappdata(0, 'GaR_useCISS');       end
specTag = '';
if ~useCovidDummy, specTag = [specTag, '_noDUM']; end
if useCISS,        specTag = [specTag, '_CISS'];  end

% Folder to store figures
FigSubFolder = ['SUB_FigExploratory', specTag];
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = ['SUB_TabExploratory', specTag];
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
jtLast  = find(year(Time) == 2019 & month(Time) == 12);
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
% (robustness) CISS
covD = [];
if useCovidDummy
    covD = covidDummy(Time);
    if ~any(covD), covD = []; end   % pre-2020 sample: no flagged month, no dummy
end
CISSx = []; ciss_names = {};
if useCISS, CISSx = loadCISS(Time, 'EA'); ciss_names = {'CISS'}; end

run_static_qr(y, Diff_GP, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder, ...
    'independent_var_names', {'Nat. Gas Price Change', 'IP Index'}, ...
    'dependent_var_name', 'IP Index', ...
    'extra_regressors', CISSx, 'extra_names', ciss_names, 'target_dummy', covD);


%% FOR ENERGY %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Folder to store figures
FigSubFolder = ['SUB_FigExploratory_Energy', specTag];
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = ['SUB_TabExploratory_Energy', specTag];
if ~exist(TabFolder, 'dir')
    mkdir(TabFolder);
end


% Load data and fix forecast settings
load('DataIP_GaR_MIG_-_energy_(except_section_E).mat', 'X', 'Time', 'Mnem')

% Use 2004-2023 subsample
jtFirst = find(year(Time) == 2004 & month(Time) ==  1);
jtLast  = find(year(Time) == 2019 & month(Time) == 12);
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
% (robustness) CISS
covD = [];
if useCovidDummy
    covD = covidDummy(Time);
    if ~any(covD), covD = []; end   % pre-2020 sample: no flagged month, no dummy
end
CISSx = []; ciss_names = {};
if useCISS, CISSx = loadCISS(Time, 'EA'); ciss_names = {'CISS'}; end

run_static_qr(y, Diff_GP, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder, ...
    'independent_var_names', {'Nat. Gas Price Change', 'IP Index'}, ...
    'dependent_var_name', 'IP Index', ...
    'extra_regressors', CISSx, 'extra_names', ciss_names, 'target_dummy', covD);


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

% COVID dummy (only if this sample contains flagged months) and
% (robustness) CISS
covD = [];
if useCovidDummy
    covD = covidDummy(Time);
    if ~any(covD), covD = []; end   % pre-2020 sample: no flagged month, no dummy
end
CISSx = []; ciss_names = {};
if useCISS, CISSx = loadCISS(Time, 'EA'); ciss_names = {'CISS'}; end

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

% COVID dummy (only if this sample contains flagged months) and
% (robustness) CISS
covD = [];
if useCovidDummy
    covD = covidDummy(Time);
    if ~any(covD), covD = []; end   % pre-2020 sample: no flagged month, no dummy
end
CISSx = []; ciss_names = {};
if useCISS, CISSx = loadCISS(Time, 'EA'); ciss_names = {'CISS'}; end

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
% COVID dummy (only if this sample contains flagged months) and
% (robustness) CISS
covD = [];
if useCovidDummy
    covD = covidDummy(Time);
    if ~any(covD), covD = []; end   % pre-2020 sample: no flagged month, no dummy
end
CISSx = []; ciss_names = {};
if useCISS, CISSx = loadCISS(Time, 'EA'); ciss_names = {'CISS'}; end

run_static_qr( ...
    y, Diff_GP, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder, ...
    'extra_regressors', CISSx, 'extra_names', ciss_names, 'target_dummy', covD);


