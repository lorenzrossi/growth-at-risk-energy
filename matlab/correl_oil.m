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
FigSubFolder = 'FigCorrel_Oil';
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = 'TabCorrel_Oil';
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

%% Extract relevant data
Diff_IP = X(:, strcmp(Mnem, 'Diff_IP')); % Industrial Production Index (First Differences)

%% EXCEDENCE CORRELATION
    
fprintf('\n[Exceedence Correlation] IP vs. Gas Prices across quantiles 5%% to 95%%...\n');

    % Define quantiles to explore (fine granularity)
qc = (0.5:0.05:0.95)';
    
    % Compute exceedence correlations using quantile method
[out1, qc1, teststat, pval] = exceedence_correl(Diff_IP, Diff_BP, qc, 1);

% Print raw outputs for debugging
fprintf('Raw correlation values:\n');
disp(out1);
fprintf('Quantiles used:\n');
disp(qc1);

% Remove NaNs
valid_idx = ~isnan(out1);
out1_clean = out1(valid_idx);
fprintf('Filtered correlation values:\n');
disp(out1_clean);

% Find midpoint in the original correlation array (before NaN removal)
midpoint = floor(length(out1_clean)/2);

% Create separate arrays for lower and upper tails from the filtered data
% Ensure we don't exceed array bounds
lower_corr = out1_clean(1:min(midpoint, length(out1_clean)));
lower_corr = flipud(lower_corr);
upper_corr = out1_clean(min(midpoint+1, length(out1_clean)):end);
upper_corr = flipud(upper_corr);

fprintf('Number of lower tail values: %d\n', length(lower_corr));
fprintf('Number of upper tail values: %d\n', length(upper_corr));

%% Calculate the midpoint of the quantiles array
q_midpoint = floor(length(qc1)/2);

% Get corresponding quantiles, ensuring we don't exceed array bounds
if q_midpoint <= length(qc1)
    lower_q = qc1(1:q_midpoint);
    upper_q = qc1(q_midpoint+1:end);
else
    lower_q = qc1;
    upper_q = [];
end

% Adjust if the lengths don't match
if length(lower_corr) > length(lower_q)
    lower_corr = lower_corr(1:length(lower_q));
elseif length(lower_corr) < length(lower_q)
    lower_q = lower_q(1:length(lower_corr));
end

if length(upper_corr) > length(upper_q)
    upper_corr = upper_corr(1:length(upper_q));
elseif length(upper_corr) < length(upper_q)
    upper_q = upper_q(1:length(upper_corr));
end

fprintf('Quantiles for lower tail: %d\n', length(lower_q));
fprintf('Quantiles for upper tail: %d\n', length(upper_q));


%% If there are values in both tails, create a plot
if ~isempty(lower_q) && ~isempty(upper_q)
    % Save data
    T1 = table(lower_q, lower_corr, 'VariableNames', {'Quantile', 'LowerTailCorr'});
    T2 = table(upper_q, upper_corr, 'VariableNames', {'Quantile', 'UpperTailCorr'});
    writetable(T1, fullfile(TabFolder, 'LowerTailCorr.csv'));
    writetable(T2, fullfile(TabFolder, 'UpperTailCorr.csv'));
    
    % First, create the combined plot with a central line
    figure;
    plot(lower_q, lower_corr, '-o', 'LineWidth', 2, 'DisplayName', 'Lower Tail Corr');
    hold on;
    plot(upper_q, upper_corr, '-s', 'LineWidth', 2, 'DisplayName', 'Upper Tail Corr');
    
    % Add a vertical line at quantile 0.5 (or wherever your data division occurs)
    central_q = 0.5; % Adjust if your central quantile is different
    line([central_q, central_q], ylim, 'LineStyle', '--', 'Color', 'k', 'LineWidth', 1.5, 'DisplayName', 'Median');
    
    xlabel('Quantile Threshold');
    ylabel('Exceedence Correlation');
    title('Complete Exceedence Correlation Profile');
    legend('Location', 'best');
    grid on;
    
    % Save the combined plot
    saveas(gcf, fullfile(FigSubFolder, 'Exceedence_Profile_Complete.pdf'));
    
    % Now create two separate plots
    figure;
    
    % Lower tail plot
    subplot(2,1,1);
    plot(lower_q, lower_corr, '-o', 'LineWidth', 2, 'Color', [0, 0.447, 0.741]);
    grid on;
    title('Lower Tail Correlations (X ≤ q, Y ≤ q)');
    xlabel('Quantile (q)');
    ylabel('Correlation');
    if ~isempty(lower_q)
        xlim([min(lower_q), max(lower_q)]);
    end
    
    % Upper tail plot
    subplot(2,1,2);
    plot(upper_q, upper_corr, '-s', 'LineWidth', 2, 'Color', [0.85, 0.325, 0.098]);
    grid on;
    title('Upper Tail Correlations (X ≥ q, Y ≥ q)');
    xlabel('Quantile (q)');
    ylabel('Correlation');
    if ~isempty(upper_q)
        xlim([min(upper_q), max(upper_q)]);
    end
    
    % Save the separate plots
    saveas(gcf, fullfile(FigSubFolder, 'Exceedence_Separate_Plots.pdf'));
else
    fprintf('Not enough data to create a meaningful plot.\n');
end

% Print key statistics
fprintf('Test statistic: %.4f, p-value: %.4f\n', teststat, pval);
fprintf('Analysis complete.\n');
