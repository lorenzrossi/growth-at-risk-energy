% Script: BatchProcessSectors.m
% Description: Batch processing of multiple sector datasets with preprocessing and analysis

%% Setup
clear
clc
close all

% Add folder with CSVs
dataFolder = 'sector_datasets';
files = dir(fullfile(dataFolder, '*.csv'));

% Output folders
figRoot = 'MULTI_FigExploratory';
tabRoot = 'MULTI_TabExploratory';
if ~exist(figRoot, 'dir'), mkdir(figRoot); end
if ~exist(tabRoot, 'dir'), mkdir(tabRoot); end

% Loop through each dataset
for i = 1:length(files)
    %% Filenames and identifiers
    csvfilename = fullfile(files(i).folder, files(i).name);
    [~, baseName, ~] = fileparts(csvfilename);

    fprintf('Processing: %s\n', csvfilename);

    %% Read CSV file
    opts = detectImportOptions(csvfilename);
    opts.SelectedVariableNames = {'Time', 'IP', 'IP_t1', 'GAS_PRICE', 'GAS_PRICE_t1'};
    DATA = readtable(csvfilename, opts);
    Time = datetime(DATA.Time, 'InputFormat', 'yyyy/MM/dd');

    %% Transformations
    logIP = 100 * log(DATA.IP);
    logGP = 100 * log(DATA.GAS_PRICE);
    logIP_t1 = 100 * log(DATA.IP_t1);
    logGP_t1 = 100 * log(DATA.GAS_PRICE_t1);

    Diff_IP = logIP - logIP_t1;
    Diff_GP = logGP - logGP_t1;

    Growth_IP = 100 * ((DATA.IP - DATA.IP_t1) ./ DATA.IP_t1);
    Growth_GP = 100 * ((DATA.GAS_PRICE - DATA.GAS_PRICE_t1) ./ DATA.GAS_PRICE_t1);

    logGrowth_IP = 100 * (Diff_IP ./ logIP_t1);
    logGrowth_GP = 100 * (Diff_GP ./ logGP_t1);

    X = [DATA.IP, DATA.IP_t1, DATA.GAS_PRICE, DATA.GAS_PRICE_t1, Diff_IP, Diff_GP, Growth_IP, Growth_GP, logGrowth_IP, logGrowth_GP];
    Mnem = {'IP', 'IP_t1', 'GAS_PRICE', 'GAS_PRICE_t1', 'Diff_IP', 'Diff_GP', 'Growth_IP', 'Growth_GP', 'logGrowth_IP', 'logGrowth_GP'};

    assert(length(Time) == size(X, 1));

    %% Save MAT
    matname = fullfile(dataFolder, ['DataIP_GaR_' baseName '.mat']);
    save(matname, 'X', 'Time', 'Mnem');

    %% Save CSV
    T = array2table(X, 'VariableNames', Mnem);
    T = addvars(T, Time, 'Before', 1);
    writetable(T, fullfile(dataFolder, ['DataIP_GaR_' baseName '.csv']));

    %% Run analysis (Script 2 logic)
    %runAnalysis(matname, figRoot, tabRoot, baseName);
end

fprintf('Batch processing complete.\n');
