%% Exceedence Correlation Analysis: IP vs Gas Price and IP vs Oil Price
% This script computes and plots exceedence correlations for:
% - Aggregate level: EU27 IP vs Gas Price, EU27 IP vs Oil Price
% - Country level: Italy, Germany, France (IP vs Gas Price, IP vs Oil Price)
%
% Uses the plot_exceedence_correlation function for cleaner code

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

%% Create output folders
FigFolder = 'FigCorrel_Comprehensive';
if ~exist(FigFolder, 'dir')
    mkdir(FigFolder);
end

TabFolder = 'TabCorrel_Comprehensive';
if ~exist(TabFolder, 'dir')
    mkdir(TabFolder);
end

% Create subfolders for aggregate and country-level results
FigAggregate = fullfile(FigFolder, 'Aggregate');
FigCountries = fullfile(FigFolder, 'Countries');
if ~exist(FigAggregate, 'dir')
    mkdir(FigAggregate);
end
if ~exist(FigCountries, 'dir')
    mkdir(FigCountries);
end

%% Define quantiles and settings
qc = (0.5:0.05:0.95)';  % Quantiles from 50% to 95%
start_year = 2004;
end_year = 2023;

%% ========================================================================
% PART 1: AGGREGATE LEVEL ANALYSIS
% ========================================================================

fprintf('\n=== AGGREGATE LEVEL ANALYSIS ===\n');

%% Load aggregate data for Gas Price analysis
fprintf('\n[1] Loading aggregate data (Gas Price)...\n');
load('DataIP_GaR.mat', 'X', 'Time', 'Mnem')

% Filter time period
jtFirst = find(year(Time) == start_year & month(Time) == 1);
jtLast  = find(year(Time) == end_year & month(Time) == 12);
if isempty(jtFirst) || isempty(jtLast)
    error('Could not find specified time period in data');
end
Time_Agg = Time(jtFirst:jtLast);
X_Agg = X(jtFirst:jtLast, :);

% Extract variables
Diff_IP_Agg = X_Agg(:, strcmp(Mnem, 'Diff_IP'));
Diff_GP_Agg = X_Agg(:, strcmp(Mnem, 'Diff_GP'));

fprintf('   Sample period: %s to %s\n', datestr(Time_Agg(1)), datestr(Time_Agg(end)));
fprintf('   Observations: %d\n', length(Diff_IP_Agg));

%% Aggregate: IP vs Gas Price
fprintf('\n[2] Computing exceedence correlation: Aggregate IP vs Gas Price...\n');
[fig1_gas, fig2_gas, res_gas] = plot_exceedence_correlation(...
    Diff_IP_Agg, Diff_GP_Agg, ...
    'quantiles', qc, ...
    'var_names', {'Aggregate IP Diff', 'Aggregate Gas Price Diff'}, ...
    'plot_folder', FigAggregate, ...
    'save_plots', true, ...
    'verbose', true);

fprintf('   Test statistic: %.4f, p-value: %.4f\n', res_gas.teststat, res_gas.pval);

% Save results to table
if ~isempty(res_gas.lower_q) && ~isempty(res_gas.upper_q)
    T_gas = table([res_gas.lower_q; res_gas.upper_q], ...
        [res_gas.lower_corr; res_gas.upper_corr], ...
        'VariableNames', {'Quantile', 'ExceedenceCorr'});
    writetable(T_gas, fullfile(TabFolder, 'Aggregate_IP_vs_Gas.csv'));
end

%close all;

%% Load aggregate data for Oil Price analysis
fprintf('\n[3] Loading aggregate data (Oil Price)...\n');
load('DataOIL.mat', 'X', 'Time', 'Mnem')

% Filter time period
jtFirst = find(year(Time) == start_year & month(Time) == 1);
jtLast  = find(year(Time) == end_year & month(Time) == 12);
if isempty(jtFirst) || isempty(jtLast)
    error('Could not find specified time period in oil data');
end
Time_Oil = Time(jtFirst:jtLast);
X_Oil = X(jtFirst:jtLast, :);

% Extract variables - need IP from gas data and oil from oil data
% Check if IP is in oil data, otherwise use from gas data
if any(strcmp(Mnem, 'Diff_IP'))
    Diff_IP_Oil = X_Oil(:, strcmp(Mnem, 'Diff_IP'));
else
    % Use IP from gas data (should be same aggregate)
    fprintf('   Warning: IP not found in oil data, using from gas data\n');
    Diff_IP_Oil = Diff_IP_Agg(1:min(length(Diff_IP_Agg), length(X_Oil)));
    if length(Diff_IP_Oil) < length(X_Oil)
        X_Oil = X_Oil(1:length(Diff_IP_Oil), :);
        Time_Oil = Time_Oil(1:length(Diff_IP_Oil));
    end
end

% Extract oil price variable (check for different possible names)
if any(strcmp(Mnem, 'Diff_BP'))
    Diff_Oil_Agg = X_Oil(:, strcmp(Mnem, 'Diff_BP'));
elseif any(strcmp(Mnem, 'Diff_Brent'))
    Diff_Oil_Agg = X_Oil(:, strcmp(Mnem, 'Diff_Brent'));
elseif any(strcmp(Mnem, 'Diff_Oil'))
    Diff_Oil_Agg = X_Oil(:, strcmp(Mnem, 'Diff_Oil'));
else
    error('Could not find oil price variable in DataOIL.mat');
end

% Ensure same length
min_len = min(length(Diff_IP_Oil), length(Diff_Oil_Agg));
Diff_IP_Oil = Diff_IP_Oil(1:min_len);
Diff_Oil_Agg = Diff_Oil_Agg(1:min_len);

fprintf('   Sample period: %s to %s\n', datestr(Time_Oil(1)), datestr(Time_Oil(end)));
fprintf('   Observations: %d\n', length(Diff_IP_Oil));

%% Aggregate: IP vs Oil Price
fprintf('\n[4] Computing exceedence correlation: Aggregate IP vs Oil Price...\n');
[fig1_oil, fig2_oil, res_oil] = plot_exceedence_correlation(...
    Diff_IP_Oil, Diff_Oil_Agg, ...
    'quantiles', qc, ...
    'var_names', {'Aggregate IP Diff', 'Aggregate Oil Price Diff'}, ...
    'plot_folder', FigAggregate, ...
    'save_plots', true, ...
    'verbose', true);

fprintf('   Test statistic: %.4f, p-value: %.4f\n', res_oil.teststat, res_oil.pval);

% Save results to table
if ~isempty(res_oil.lower_q) && ~isempty(res_oil.upper_q)
    T_oil = table([res_oil.lower_q; res_oil.upper_q], ...
        [res_oil.lower_corr; res_oil.upper_corr], ...
        'VariableNames', {'Quantile', 'ExceedenceCorr'});
    writetable(T_oil, fullfile(TabFolder, 'Aggregate_IP_vs_Oil.csv'));
end

%close all;

%% ========================================================================
% PART 2: COUNTRY-LEVEL ANALYSIS
% ========================================================================

fprintf('\n=== COUNTRY-LEVEL ANALYSIS ===\n');

countries = {'Italy', 'Germany', 'France'};
country_codes = {'ITA', 'GER', 'FRA'};

for c = 1:length(countries)
    country = countries{c};
    country_code = country_codes{c};
    
    fprintf('\n--- %s ---\n', country);
    
    % Create country-specific folders
    FigCountry = fullfile(FigCountries, country);
    if ~exist(FigCountry, 'dir')
        mkdir(FigCountry);
    end
    
    %% Load country data for Gas Price analysis
    country_file = fullfile(country, 'Manufacturing_DataIP_GaR.mat');
    if ~exist(country_file, 'file')
        fprintf('   Warning: %s not found, skipping...\n', country_file);
        continue;
    end
    
    fprintf('\n[%d.1] Loading %s data (Gas Price)...\n', c, country);
    load(country_file, 'X', 'Time', 'Mnem');
    
    % Filter time period
    jtFirst = find(year(Time) == start_year & month(Time) == 1);
    jtLast  = find(year(Time) == end_year & month(Time) == 12);
    if isempty(jtFirst) || isempty(jtLast)
        fprintf('   Warning: Could not find specified time period, using available data\n');
        jtFirst = 1;
        jtLast = length(Time);
    end
    Time_Country = Time(jtFirst:jtLast);
    X_Country = X(jtFirst:jtLast, :);
    
    % Extract variables
    Diff_IP_Country = X_Country(:, strcmp(Mnem, 'Diff_IP'));
    Diff_GP_Country = X_Country(:, strcmp(Mnem, 'Diff_GP'));
    
    % Remove NaN values
    valid_idx = ~isnan(Diff_IP_Country) & ~isnan(Diff_GP_Country);
    Diff_IP_Country = Diff_IP_Country(valid_idx);
    Diff_GP_Country = Diff_GP_Country(valid_idx);
    
    fprintf('   Sample period: %s to %s\n', datestr(Time_Country(find(valid_idx, 1))), ...
        datestr(Time_Country(find(valid_idx, 1, 'last'))));
    fprintf('   Observations: %d\n', length(Diff_IP_Country));
    
    %% Country: IP vs Gas Price
    fprintf('\n[%d.2] Computing exceedence correlation: %s IP vs Gas Price...\n', c, country);
    [fig1_gas_country, fig2_gas_country, res_gas_country] = plot_exceedence_correlation(...
        Diff_IP_Country, Diff_GP_Country, ...
        'quantiles', qc, ...
        'var_names', {sprintf('%s IP Dff', country), sprintf('%s Gas Price Diff', country)}, ...
        'plot_folder', FigCountry, ...
        'save_plots', true, ...
        'verbose', true);
    
    fprintf('   Test statistic: %.4f, p-value: %.4f\n', res_gas_country.teststat, res_gas_country.pval);
    
    % Save results to table
    if ~isempty(res_gas_country.lower_q) && ~isempty(res_gas_country.upper_q)
        T_gas_country = table([res_gas_country.lower_q; res_gas_country.upper_q], ...
            [res_gas_country.lower_corr; res_gas_country.upper_corr], ...
            'VariableNames', {'Quantile', 'ExceedenceCorr'});
        writetable(T_gas_country, fullfile(TabFolder, sprintf('%s_IP_vs_Gas.csv', country_code)));
    end
    
    %close all;
    
    %% Country: IP vs Oil Price
    % For oil, we use aggregate oil data with country IP data
    fprintf('\n[%d.3] Computing exceedence correlation: %s IP vs Oil Price...\n', c, country);
    
    % Align oil data with country IP data by matching time periods
    % Find overlapping time period
    [~, idx_country_start] = min(abs(Time_Country - Time_Oil(1)));
    [~, idx_country_end] = min(abs(Time_Country - Time_Oil(end)));
    [~, idx_oil_start] = min(abs(Time_Oil - Time_Country(1)));
    [~, idx_oil_end] = min(abs(Time_Oil - Time_Country(end)));
    
    % Use the intersection of time periods
    country_start = max(1, idx_country_start);
    country_end = min(length(Time_Country), idx_country_end);
    oil_start = max(1, idx_oil_start);
    oil_end = min(length(Time_Oil), idx_oil_end);
    
    % Ensure same length
    min_len = min(country_end - country_start + 1, oil_end - oil_start + 1);
    Diff_IP_Country_Oil = Diff_IP_Country(country_start:country_start+min_len-1);
    Diff_Oil_Country = Diff_Oil_Agg(oil_start:oil_start+min_len-1);
    
    % Remove NaN values
    valid_idx_oil = ~isnan(Diff_IP_Country_Oil) & ~isnan(Diff_Oil_Country);
    Diff_IP_Country_Oil = Diff_IP_Country_Oil(valid_idx_oil);
    Diff_Oil_Country = Diff_Oil_Country(valid_idx_oil);
    
    fprintf('   Observations: %d (aligned by time period)\n', length(Diff_IP_Country_Oil));
    
    [fig1_oil_country, fig2_oil_country, res_oil_country] = plot_exceedence_correlation(...
        Diff_IP_Country_Oil, Diff_Oil_Country, ...
        'quantiles', qc, ...
        'var_names', {sprintf('%s IP Growth', country), 'Aggregate Oil Price Diff'}, ...
        'plot_folder', FigCountry, ...
        'save_plots', true, ...
        'verbose', true);
    
    fprintf('   Test statistic: %.4f, p-value: %.4f\n', res_oil_country.teststat, res_oil_country.pval);
    
    % Save results to table
    if ~isempty(res_oil_country.lower_q) && ~isempty(res_oil_country.upper_q)
        T_oil_country = table([res_oil_country.lower_q; res_oil_country.upper_q], ...
            [res_oil_country.lower_corr; res_oil_country.upper_corr], ...
            'VariableNames', {'Quantile', 'ExceedenceCorr'});
        writetable(T_oil_country, fullfile(TabFolder, sprintf('%s_IP_vs_Oil.csv', country_code)));
    end
    
    %close all;
end

%% ========================================================================
% SUMMARY
% ========================================================================

fprintf('\n=== ANALYSIS COMPLETE ===\n');
fprintf('\nResults saved in:\n');
fprintf('  Figures: %s\n', FigFolder);
fprintf('  Tables:  %s\n', TabFolder);
fprintf('\n');

