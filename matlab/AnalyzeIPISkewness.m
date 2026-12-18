%% Analyze IPI Skewness and Compute Rolling Skewness
% This script analyzes the skewness of IPI data and computes rolling
% skewness using a 12-month window with 1-step ahead approach

clear
clc
close all

%% Load data
load('DataIP_GaR.mat', 'X', 'Time', 'Mnem')

% Use 2004-2023 subsample
jtFirst = find(year(Time) == 2004 & month(Time) ==  1);
jtLast  = find(year(Time) == 2023 & month(Time) == 12);
Time = Time(jtFirst:jtLast);
X = X(jtFirst:jtLast, :);
clear('jtFirst', 'jtLast')

% Extract IPI data (first differences)
Diff_IP = X(:, strcmp(Mnem, 'Diff_IP'));

%% Overall descriptive statistics
fprintf('=== OVERALL IPI STATISTICS ===\n');
fprintf('Sample period: %s to %s\n', datestr(Time(1)), datestr(Time(end)));
fprintf('Number of observations: %d\n', length(Diff_IP));

mean_IP = mean(Diff_IP, 'omitnan');
median_IP = median(Diff_IP, 'omitnan');
std_IP = std(Diff_IP, 'omitnan');
skew_IP = skewness(Diff_IP);
kurt_IP = kurtosis(Diff_IP);

fprintf('\nOverall Statistics:\n');
fprintf('Mean:     %.4f\n', mean_IP);
fprintf('Median:   %.4f\n', median_IP);
fprintf('Std Dev:  %.4f\n', std_IP);
fprintf('Skewness: %.4f\n', skew_IP);
fprintf('Kurtosis: %.4f\n', kurt_IP);

%% Compute rolling skewness with 12-month window (1-step ahead)
window_size = 12;
n_obs = length(Diff_IP);
rolling_skew = NaN(n_obs, 1);
rolling_kurt = NaN(n_obs, 1);
rolling_mean = NaN(n_obs, 1);
rolling_std = NaN(n_obs, 1);

fprintf('\n=== COMPUTING ROLLING SKEWNESS (12-month window) ===\n');

for t = window_size:(n_obs - 1)  % -1 because we need at least 1 step ahead
    % Extract window: from t-window_size+1 to t (12 months)
    window_data = Diff_IP((t - window_size + 1):t);
    
    % Remove NaNs
    window_data = window_data(~isnan(window_data));
    
    if length(window_data) >= window_size
        rolling_skew(t + 1) = skewness(window_data);  % Store at t+1 (1-step ahead)
        rolling_kurt(t + 1) = kurtosis(window_data);
        rolling_mean(t + 1) = mean(window_data);
        rolling_std(t + 1) = std(window_data);
    end
end

% Remove NaNs for analysis
valid_skew = rolling_skew(~isnan(rolling_skew));
valid_kurt = rolling_kurt(~isnan(rolling_kurt));
valid_time = Time(~isnan(rolling_skew));

fprintf('Number of valid rolling windows: %d\n', length(valid_skew));

%% Statistics of rolling skewness
fprintf('\n=== ROLLING SKEWNESS STATISTICS ===\n');
fprintf('Mean rolling skewness:   %.4f\n', mean(valid_skew));
fprintf('Median rolling skewness: %.4f\n', median(valid_skew));
fprintf('Std Dev rolling skewness: %.4f\n', std(valid_skew));
fprintf('Min rolling skewness:    %.4f\n', min(valid_skew));
fprintf('Max rolling skewness:    %.4f\n', max(valid_skew));
fprintf('5th percentile:          %.4f\n', prctile(valid_skew, 5));
fprintf('25th percentile:         %.4f\n', prctile(valid_skew, 25));
fprintf('75th percentile:         %.4f\n', prctile(valid_skew, 75));
fprintf('95th percentile:         %.4f\n', prctile(valid_skew, 95));

%% Recommendations for skewed t-distribution shape parameter
fprintf('\n=== RECOMMENDATIONS FOR SKEWED T-DISTRIBUTION ===\n');
fprintf('Overall skewness: %.4f (negative = left-skewed)\n', skew_IP);
fprintf('Overall kurtosis: %.4f (high = heavy tails)\n', kurt_IP);

% The shape parameter in skewed t-distribution controls skewness
% Negative shape parameter = left skew (matches your data)
% The magnitude relates to the degree of skewness

fprintf('\nSuggested shape parameter ranges:\n');
fprintf('Conservative (mild skew):  sh = [-2, -0.5]\n');
fprintf('Moderate (medium skew):   sh = [-5, -2]\n');
fprintf('Aggressive (strong skew): sh = [-10, -5]\n');

% Estimate based on empirical relationship
% For skewed t, shape parameter roughly relates to skewness as:
% skewness ≈ shape * (some function of df)
% For df around 5-10, shape ≈ skewness * 2-3
estimated_shape = skew_IP * 2.5;  % Rough approximation
fprintf('\nRough estimate based on overall skewness: sh ≈ %.2f\n', estimated_shape);

% Based on rolling skewness distribution
median_rolling_shape = median(valid_skew) * 2.5;
fprintf('Rough estimate based on median rolling skewness: sh ≈ %.2f\n', median_rolling_shape);

%% Plot rolling skewness over time
figure('Position', [100, 100, 1200, 800]);

% Subplot 1: Rolling skewness over time
subplot(2, 2, 1);
plot(valid_time, valid_skew, 'b-', 'LineWidth', 1.5);
hold on;
yline(0, 'r--', 'LineWidth', 1);
yline(skew_IP, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Overall skewness');
xlabel('Time');
ylabel('Rolling Skewness (12-month window)');
title('Rolling Skewness of IPI (First Differences)');
legend('Rolling skewness', 'Zero line', 'Overall skewness', 'Location', 'best');
grid on;
xtickformat('yyyy-MM');

% Subplot 2: Distribution of rolling skewness
subplot(2, 2, 2);
histogram(valid_skew, 30, 'FaceColor', 'blue', 'EdgeColor', 'black');
hold on;
xline(mean(valid_skew), 'r--', 'LineWidth', 2, 'DisplayName', 'Mean');
xline(median(valid_skew), 'g--', 'LineWidth', 2, 'DisplayName', 'Median');
xline(skew_IP, 'k--', 'LineWidth', 2, 'DisplayName', 'Overall');
xlabel('Rolling Skewness');
ylabel('Frequency');
title('Distribution of Rolling Skewness');
legend('Location', 'best');
grid on;

% Subplot 3: Rolling kurtosis over time
subplot(2, 2, 3);
plot(valid_time, valid_kurt, 'r-', 'LineWidth', 1.5);
hold on;
yline(3, 'b--', 'LineWidth', 1, 'DisplayName', 'Normal (kurtosis=3)');
yline(kurt_IP, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Overall kurtosis');
xlabel('Time');
ylabel('Rolling Kurtosis (12-month window)');
title('Rolling Kurtosis of IPI (First Differences)');
legend('Location', 'best');
grid on;
xtickformat('yyyy-MM');

% Subplot 4: Scatter plot: Skewness vs Kurtosis
subplot(2, 2, 4);
scatter(valid_skew, valid_kurt, 50, 'filled', 'MarkerFaceAlpha', 0.6);
xlabel('Rolling Skewness');
ylabel('Rolling Kurtosis');
title('Skewness vs Kurtosis (Rolling Windows)');
grid on;
hold on;
scatter(skew_IP, kurt_IP, 200, 'r', 'x', 'LineWidth', 3, 'DisplayName', 'Overall');
legend('Rolling windows', 'Overall', 'Location', 'best');

sgtitle('IPI Skewness Analysis: Rolling 12-Month Windows', 'FontSize', 14, 'FontWeight', 'bold');

%% Save figure
if ~exist('FigSkewnessAnalysis', 'dir')
    mkdir('FigSkewnessAnalysis');
end
filename = fullfile('FigSkewnessAnalysis', 'IPI_Rolling_Skewness_Analysis.pdf');
printpdf(gcf, filename);
fprintf('\nFigure saved to: %s\n', filename);

%% Create summary table
summary_table = table(...
    {'Overall'; 'Rolling Mean'; 'Rolling Median'; 'Rolling Std'; 'Rolling Min'; 'Rolling Max'}, ...
    [skew_IP; mean(valid_skew); median(valid_skew); std(valid_skew); min(valid_skew); max(valid_skew)], ...
    [kurt_IP; mean(valid_kurt); median(valid_kurt); std(valid_kurt); min(valid_kurt); max(valid_kurt)], ...
    'VariableNames', {'Statistic', 'Skewness', 'Kurtosis'});

fprintf('\n=== SUMMARY TABLE ===\n');
disp(summary_table);

%% Save results
save('IPI_Skewness_Analysis.mat', 'rolling_skew', 'rolling_kurt', 'rolling_mean', ...
     'rolling_std', 'valid_skew', 'valid_kurt', 'valid_time', 'summary_table', ...
     'skew_IP', 'kurt_IP', 'mean_IP', 'median_IP', 'std_IP');
fprintf('\nResults saved to: IPI_Skewness_Analysis.mat\n');

%% Print detailed rolling skewness values (first 20 and last 20)
fprintf('\n=== SAMPLE ROLLING SKEWNESS VALUES ===\n');
fprintf('First 20 values:\n');
for i = 1:min(20, length(valid_skew))
    fprintf('  %s: %.4f\n', datestr(valid_time(i)), valid_skew(i));
end

fprintf('\nLast 20 values:\n');
start_idx = max(1, length(valid_skew) - 19);
for i = start_idx:length(valid_skew)
    fprintf('  %s: %.4f\n', datestr(valid_time(i)), valid_skew(i));
end

fprintf('\n=== ANALYSIS COMPLETE ===\n');









