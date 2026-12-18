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
FigSubFolder = 'FigARIMA';
if ~exist(FigSubFolder, 'dir')
    mkdir(FigSubFolder);
end

% Create Output Folder for Tables
TabFolder = 'TabARIMA';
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

%% Extract relevant data
Diff_IP = X(:, strcmp(Mnem, 'Diff_IP')); % Industrial Production Index (First Differences)
Diff_GP = X(:, strcmp(Mnem, 'Diff_GP')); % Gas Prices (First Differences)

%% Add AR model fitting
% Industrial Production AR(1) model
model_IP_ar1 = arima(1,0,0); % AR(1) model specification
fit_IP_ar1 = estimate(model_IP_ar1, Diff_IP);
[residuals_IP_ar1, variance_IP_ar1] = infer(fit_IP_ar1, Diff_IP);

% Industrial Production AR(3) model
model_IP_ar3 = arima(3,0,0); % AR(3) model specification
fit_IP_ar3 = estimate(model_IP_ar3, Diff_IP);
[residuals_IP_ar3, variance_IP_ar3] = infer(fit_IP_ar3, Diff_IP);

% Display results for IP AR(1)
disp('AR(1) Model for Industrial Production:')
disp(fit_IP_ar1)
fprintf('AR(1) coefficient: %.4f\n', fit_IP_ar1.AR{1})
fprintf('Constant term: %.4f\n', fit_IP_ar1.Constant)
fprintf('Variance: %.4f\n\n', fit_IP_ar1.Variance)

% Display results for IP AR(3)
disp('AR(3) Model for Industrial Production:')
disp(fit_IP_ar3)
fprintf('AR coefficients: %.4f, %.4f, %.4f\n', fit_IP_ar3.AR{1}, fit_IP_ar3.AR{2}, fit_IP_ar3.AR{3})
fprintf('Constant term: %.4f\n', fit_IP_ar3.Constant)
fprintf('Variance: %.4f\n\n', fit_IP_ar3.Variance)

% Gas Prices AR(1) model
model_GP_ar1 = arima(1,0,0); % AR(1) model specification
fit_GP_ar1 = estimate(model_GP_ar1, Diff_GP);
[residuals_GP_ar1, variance_GP_ar1] = infer(fit_GP_ar1, Diff_GP);

% Display results for GP
disp('AR(1) Model for Gas Prices:')
disp(fit_GP_ar1)
fprintf('AR(1) coefficient: %.4f\n', fit_GP_ar1.AR{1})
fprintf('Constant term: %.4f\n', fit_GP_ar1.Constant)
fprintf('Variance: %.4f\n\n', fit_GP_ar1.Variance)

%% Plot the original series and fitted values
% IP with AR(1) and AR(3)
figure
subplot(3,1,1)
plot(Time, Diff_IP, 'b-', Time, Diff_IP - residuals_IP_ar1, 'r--')
title('Industrial Production: Original vs. AR(1) Fitted Values')
legend('Original', 'AR(1) Fitted', 'Location', 'best')
grid on

subplot(3,1,2)
plot(Time, Diff_IP, 'b-', Time, Diff_IP - residuals_IP_ar3, 'g--')
title('Industrial Production: Original vs. AR(3) Fitted Values')
legend('Original', 'AR(3) Fitted', 'Location', 'best')
grid on

subplot(3,1,3)
plot(Time, Diff_GP, 'b-', Time, Diff_GP - residuals_GP_ar1, 'r--')
title('Gas Prices: Original vs. AR(1) Fitted Values')
legend('Original', 'AR(1) Fitted', 'Location', 'best')
grid on

% Save the figure
saveas(gcf, fullfile(FigSubFolder, 'AR_Model_Fit.fig'))
saveas(gcf, fullfile(FigSubFolder, 'AR_Model_Fit.png'))

%% Compare and analyze residuals
% Plot residuals
figure
subplot(3,1,1)
plot(Time, residuals_IP_ar1)
title('Residuals - IP AR(1) Model')
grid on
ylabel('Residual')

subplot(3,1,2)
plot(Time, residuals_IP_ar3)
title('Residuals - IP AR(3) Model')
grid on
ylabel('Residual')

subplot(3,1,3)
plot(Time, residuals_GP_ar1)
title('Residuals - GP AR(1) Model')
grid on
ylabel('Residual')
xlabel('Time')

saveas(gcf, fullfile(FigSubFolder, 'AR_Model_Residuals.fig'))
saveas(gcf, fullfile(FigSubFolder, 'AR_Model_Residuals.png'))

% Save residuals to a table and export
residuals_table = table(Time, residuals_IP_ar1, residuals_IP_ar3, residuals_GP_ar1, ...
    'VariableNames', {'Time', 'IP_AR1_Residuals', 'IP_AR3_Residuals', 'GP_AR1_Residuals'});

% Display basic statistics of residuals
disp('Residuals Statistics:')
disp('IP AR(1) Residuals:')
disp(['Mean: ', num2str(mean(residuals_IP_ar1))])
disp(['Std Dev: ', num2str(std(residuals_IP_ar1))])

disp('IP AR(3) Residuals:')
disp(['Mean: ', num2str(mean(residuals_IP_ar3))])
disp(['Std Dev: ', num2str(std(residuals_IP_ar3))])

disp('GP AR(1) Residuals:')
disp(['Mean: ', num2str(mean(residuals_GP_ar1))])
disp(['Std Dev: ', num2str(std(residuals_GP_ar1))])

% Export residuals to CSV
writetable(residuals_table, fullfile(TabFolder, 'AR_Model_Residuals.csv'))

% Check residual autocorrelation
figure
subplot(3,1,1)
autocorr(residuals_IP_ar1)
title('ACF of IP AR(1) Residuals')

subplot(3,1,2)
autocorr(residuals_IP_ar3)
title('ACF of IP AR(3) Residuals')

subplot(3,1,3)
autocorr(residuals_GP_ar1)
title('ACF of GP AR(1) Residuals')

saveas(gcf, fullfile(FigSubFolder, 'AR_Model_Residuals_ACF.fig'))
saveas(gcf, fullfile(FigSubFolder, 'AR_Model_Residuals_ACF.png'))


%% EXCEEDENCE CORRELATION FOR MODEL RESIDUALS
    
fprintf('\n[Exceedence Correlation] AR(1) IP Residuals vs. AR(1) Gas Prices Residuals across quantiles 5%% to 95%%...\n');

% Define quantiles to explore (fine granularity)
qc = (0.5:0.05:0.95)';
    
% Compute exceedence correlations for AR(1) IP vs AR(1) GP residuals
[out1_ar1, qc1_ar1, teststat_ar1, pval_ar1] = exceedence_correl(residuals_IP_ar1, residuals_GP_ar1, qc, 1);

% Print raw outputs for debugging
fprintf('Raw correlation values (AR1-IP vs AR1-GP):\n');
disp(out1_ar1);
fprintf('Quantiles used:\n');
disp(qc1_ar1);

% Remove NaNs
valid_idx_ar1 = ~isnan(out1_ar1);
out1_clean_ar1 = out1_ar1(valid_idx_ar1);

% Find midpoint in the original correlation array (before NaN removal)
midpoint_ar1 = floor(length(out1_clean_ar1)/2);

% Create separate arrays for lower and upper tails from the filtered data
% Ensure we don't exceed array bounds
lower_corr_ar1 = out1_clean_ar1(1:min(midpoint_ar1, length(out1_clean_ar1)));
lower_corr_ar1 = flipud(lower_corr_ar1);
upper_corr_ar1 = out1_clean_ar1(min(midpoint_ar1+1, length(out1_clean_ar1)):end);
upper_corr_ar1 = flipud(upper_corr_ar1);
fprintf('Filtered correlation values (AR1-IP vs AR1-GP):\n');
disp(lower_corr_ar1); 
disp(upper_corr_ar1);

fprintf('Number of lower tail values (AR1-IP vs AR1-GP): %d\n', length(lower_corr_ar1));
fprintf('Number of upper tail values (AR1-IP vs AR1-GP): %d\n', length(upper_corr_ar1));

% Calculate the midpoint of the quantiles array
q_midpoint_ar1 = floor(length(qc1_ar1)/2);

% Get corresponding quantiles, ensuring we don't exceed array bounds
if q_midpoint_ar1 <= length(qc1_ar1)
    lower_q_ar1 = qc1_ar1(1:q_midpoint_ar1);
    upper_q_ar1 = qc1_ar1(q_midpoint_ar1+1:end);
else
    lower_q_ar1 = qc1_ar1;
    upper_q_ar1 = [];
end

% Adjust if the lengths don't match
if length(lower_corr_ar1) > length(lower_q_ar1)
    lower_corr_ar1 = lower_corr_ar1(1:length(lower_q_ar1));
elseif length(lower_corr_ar1) < length(lower_q_ar1)
    lower_q_ar1 = lower_q_ar1(1:length(lower_corr_ar1));
end

if length(upper_corr_ar1) > length(upper_q_ar1)
    upper_corr_ar1 = upper_corr_ar1(1:length(upper_q_ar1));
elseif length(upper_corr_ar1) < length(upper_q_ar1)
    upper_q_ar1 = upper_q_ar1(1:length(upper_corr_ar1));
end

%% If there are values in both tails, create a plot
if ~isempty(lower_q_ar1) && ~isempty(upper_q_ar1)
    % Save data
    T1_ar1 = table(lower_q_ar1, lower_corr_ar1, 'VariableNames', {'Quantile', 'LowerTailCorr'});
    T2_ar1 = table(upper_q_ar1, upper_corr_ar1, 'VariableNames', {'Quantile', 'UpperTailCorr'});
    writetable(T1_ar1, fullfile(TabFolder, 'LowerTailCorr_AR1_Residuals.csv'));
    writetable(T2_ar1, fullfile(TabFolder, 'UpperTailCorr_AR1_Residuals.csv'));
    
    % First, create the combined plot with a central line
    figure;
    plot(lower_q_ar1, lower_corr_ar1, '-o', 'LineWidth', 2, 'DisplayName', 'Lower Tail Corr');
    hold on;
    plot(upper_q_ar1, upper_corr_ar1, '-s', 'LineWidth', 2, 'DisplayName', 'Upper Tail Corr');
    
    % Add a vertical line at quantile 0.5 (or wherever your data division occurs)
    central_q = 0.5; % Adjust if your central quantile is different
    line([central_q, central_q], ylim, 'LineStyle', '--', 'Color', 'k', 'LineWidth', 1.5, 'DisplayName', 'Median');
    
    xlabel('Quantile Threshold');
    ylabel('Exceedence Correlation');
    title('Exceedence Correlation: AR(1) IP vs AR(1) GP Residuals');
    legend('Location', 'best');
    grid on;
    
    % Save the combined plot
    saveas(gcf, fullfile(FigSubFolder, 'Exceedence_Profile_AR1_Residuals.pdf'));
    saveas(gcf, fullfile(FigSubFolder, 'Exceedence_Profile_AR1_Residuals.png'));
    
    % Now create two separate plots
    figure;
    
    % Lower tail plot
    subplot(2,1,1);
    plot(lower_q_ar1, lower_corr_ar1, '-o', 'LineWidth', 2, 'Color', [0, 0.447, 0.741]);
    grid on;
    title('Lower Tail Correlations: AR(1) IP vs AR(1) GP Residuals (X ≤ q, Y ≤ q)');
    xlabel('Quantile (q)');
    ylabel('Correlation');
    if ~isempty(lower_q_ar1)
        xlim([min(lower_q_ar1), max(lower_q_ar1)]);
    end
    
    % Upper tail plot
    subplot(2,1,2);
    plot(upper_q_ar1, upper_corr_ar1, '-s', 'LineWidth', 2, 'Color', [0.85, 0.325, 0.098]);
    grid on;
    title('Upper Tail Correlations: AR(1) IP vs AR(1) GP Residuals (X ≥ q, Y ≥ q)');
    xlabel('Quantile (q)');
    ylabel('Correlation');
    if ~isempty(upper_q_ar1)
        xlim([min(upper_q_ar1), max(upper_q_ar1)]);
    end
    
    % Save the separate plots
    saveas(gcf, fullfile(FigSubFolder, 'Exceedence_Separate_Plots_AR1_Residuals.pdf'));
    saveas(gcf, fullfile(FigSubFolder, 'Exceedence_Separate_Plots_AR1_Residuals.png'));
else
    fprintf('Not enough data to create a meaningful plot for AR(1) residuals.\n');
end

% Print key statistics
fprintf('Test statistic (AR1-IP vs AR1-GP): %.4f, p-value: %.4f\n', teststat_ar1, pval_ar1);

%% Now compute for AR(3) IP vs AR(1) GP residuals
fprintf('\n[Exceedence Correlation] AR(3) IP Residuals vs. AR(1) Gas Prices Residuals across quantiles 5%% to 95%%...\n');

% Compute exceedence correlations for the second pair
[out1_ar3, qc1_ar3, teststat_ar3, pval_ar3] = exceedence_correl(residuals_IP_ar3, residuals_GP_ar1, qc, 1);

% Print raw outputs for debugging
fprintf('Raw correlation values (AR3-IP vs AR1-GP):\n');
disp(out1_ar3);

% Remove NaNs
valid_idx_ar3 = ~isnan(out1_ar3) & out1_ar3 > -0.99;

out1_clean_ar3 = out1_ar3(valid_idx_ar3);

% Find midpoint in the original correlation array (before NaN removal)
midpoint_ar3 = floor(length(out1_clean_ar3)/2);

% Create separate arrays for lower and upper tails from the filtered data
lower_corr_ar3 = out1_clean_ar3(1:min(midpoint_ar3, length(out1_clean_ar3)));
lower_corr_ar3 = flipud(lower_corr_ar3);
upper_corr_ar3 = out1_clean_ar3(min(midpoint_ar3+1, length(out1_clean_ar3)):end);
upper_corr_ar3 = flipud(upper_corr_ar3);
fprintf('Filtered correlation values (AR3-IP vs AR1-GP):\n');
disp(lower_corr_ar3);
disp(upper_corr_ar3);

fprintf('Number of lower tail values (AR3-IP vs AR1-GP): %d\n', length(lower_corr_ar3));
fprintf('Number of upper tail values (AR3-IP vs AR1-GP): %d\n', length(upper_corr_ar3));

% Calculate the midpoint of the quantiles array
q_midpoint_ar3 = floor(length(qc1_ar3)/2);

% Get corresponding quantiles, ensuring we don't exceed array bounds
if q_midpoint_ar3 <= length(qc1_ar3)
    lower_q_ar3 = qc1_ar3(1:q_midpoint_ar3);
    upper_q_ar3 = qc1_ar3(q_midpoint_ar3+1:end);
else
    lower_q_ar3 = qc1_ar3;
    upper_q_ar3 = [];
end

% Adjust if the lengths don't match
if length(lower_corr_ar3) > length(lower_q_ar3)
    lower_corr_ar3 = lower_corr_ar3(1:length(lower_q_ar3));
elseif length(lower_corr_ar3) < length(lower_q_ar3)
    lower_q_ar3 = lower_q_ar3(1:length(lower_corr_ar3));
end

if length(upper_corr_ar3) > length(upper_q_ar3)
    upper_corr_ar3 = upper_corr_ar3(1:length(upper_q_ar3));
elseif length(upper_corr_ar3) < length(upper_q_ar3)
    upper_q_ar3 = upper_q_ar3(1:length(upper_corr_ar3));
end

%% If there are values in both tails, create plots
if ~isempty(lower_q_ar3) && ~isempty(upper_q_ar3)
    % Save data
    T1_ar3 = table(lower_q_ar3, lower_corr_ar3, 'VariableNames', {'Quantile', 'LowerTailCorr'});
    T2_ar3 = table(upper_q_ar3, upper_corr_ar3, 'VariableNames', {'Quantile', 'UpperTailCorr'});
    writetable(T1_ar3, fullfile(TabFolder, 'LowerTailCorr_AR3_Residuals.csv'));
    writetable(T2_ar3, fullfile(TabFolder, 'UpperTailCorr_AR3_Residuals.csv'));
    
    % First, create the combined plot with a central line
    figure;
    plot(lower_q_ar3, lower_corr_ar3, '-o', 'LineWidth', 2, 'DisplayName', 'Lower Tail Corr');
    hold on;
    plot(upper_q_ar3, upper_corr_ar3, '-s', 'LineWidth', 2, 'DisplayName', 'Upper Tail Corr');
    
    % Add a vertical line at quantile 0.5
    central_q = 0.5;
    line([central_q, central_q], ylim, 'LineStyle', '--', 'Color', 'k', 'LineWidth', 1.5, 'DisplayName', 'Median');
    
    xlabel('Quantile Threshold');
    ylabel('Exceedence Correlation');
    title('Exceedence Correlation: AR(3) IP vs AR(1) GP Residuals');
    legend('Location', 'best');
    grid on;
    
    % Save the combined plot
    saveas(gcf, fullfile(FigSubFolder, 'Exceedence_Profile_AR3_Residuals.pdf'));
    saveas(gcf, fullfile(FigSubFolder, 'Exceedence_Profile_AR3_Residuals.png'));
    
    % Two separate plots
    figure;
    
    % Lower tail plot
    subplot(2,1,1);
    plot(lower_q_ar3, lower_corr_ar3, '-o', 'LineWidth', 2, 'Color', [0, 0.447, 0.741]);
    grid on;
    title('Lower Tail Correlations: AR(3) IP vs AR(1) GP Residuals (X ≤ q, Y ≤ q)');
    xlabel('Quantile (q)');
    ylabel('Correlation');
    if ~isempty(lower_q_ar3)
        xlim([min(lower_q_ar3), max(lower_q_ar3)]);
    end
    
    % Upper tail plot
    subplot(2,1,2);
    plot(upper_q_ar3, upper_corr_ar3, '-s', 'LineWidth', 2, 'Color', [0.85, 0.325, 0.098]);
    grid on;
    title('Upper Tail Correlations: AR(3) IP vs AR(1) GP Residuals (X ≥ q, Y ≥ q)');
    xlabel('Quantile (q)');
    ylabel('Correlation');
    if ~isempty(upper_q_ar3)
        xlim([min(upper_q_ar3), max(upper_q_ar3)]);
    end
    
    % Save the separate plots
    saveas(gcf, fullfile(FigSubFolder, 'Exceedence_Separate_Plots_AR3_Residuals.pdf'));
    saveas(gcf, fullfile(FigSubFolder, 'Exceedence_Separate_Plots_AR3_Residuals.png'));
else
    fprintf('Not enough data to create a meaningful plot for AR(3) residuals.\n');
end

% Print key statistics
fprintf('Test statistic (AR3-IP vs AR1-GP): %.4f, p-value: %.4f\n', teststat_ar3, pval_ar3);

%% Create a comparison plot of both residual correlation profiles
figure;

% Plot both sets of correlations on one graph
subplot(2,1,1);
plot(lower_q_ar1, lower_corr_ar1, '-o', 'LineWidth', 2, 'DisplayName', 'AR(1) IP vs AR(1) GP');
hold on;
plot(lower_q_ar3, lower_corr_ar3, '-s', 'LineWidth', 2, 'DisplayName', 'AR(3) IP vs AR(1) GP');
grid on;
title('Lower Tail Correlations Comparison');
xlabel('Quantile (q)');
ylabel('Correlation');
legend('Location', 'best');

subplot(2,1,2);
plot(upper_q_ar1, upper_corr_ar1, '-o', 'LineWidth', 2, 'DisplayName', 'AR(1) IP vs AR(1) GP');
hold on;
plot(upper_q_ar3, upper_corr_ar3, '-s', 'LineWidth', 2, 'DisplayName', 'AR(3) IP vs AR(1) GP');
grid on;
title('Upper Tail Correlations Comparison');
xlabel('Quantile (q)');
ylabel('Correlation');
legend('Location', 'best');

% Save the comparison plot
saveas(gcf, fullfile(FigSubFolder, 'Residual_Correlations_Comparison.pdf'));
saveas(gcf, fullfile(FigSubFolder, 'Residual_Correlations_Comparison.png'));

% Create a table to compare the test statistics
test_comparison = table();
test_comparison.Model = {'AR(1) IP vs AR(1) GP'; 'AR(3) IP vs AR(1) GP'};
test_comparison.TestStatistic = [teststat_ar1; teststat_ar3];
test_comparison.PValue = [pval_ar1; pval_ar3];
writetable(test_comparison, fullfile(TabFolder, 'Residual_Correlation_TestStats.csv'));

fprintf('Residual correlation analysis complete.\n');