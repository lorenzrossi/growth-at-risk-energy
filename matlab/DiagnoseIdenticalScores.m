%% Diagnostic: Why are the two forecast scores identical?
% This script compares the quantile regressions and fitted distributions
% between the "IP and Gas Price" model and "IP only" model to understand
% why the predictive scores are nearly identical.

clear
clc
close all

%% Load the saved results
% Load results for horizon 1 (you can change this)
h = 1;
filename = ['ResOOS_H_IP', num2str(h), '.mat'];

if ~exist(filename, 'file')
    error('Results file not found. Please run OutOfSampleForecast.m first for h=%d', h);
end

load(filename)
load('DataIP_GaR.mat', 'X', 'Time', 'Mnem')

% Use 2004-2023 subsample
jtFirst = find(year(Time) == 2004 & month(Time) ==  1);
jtLast  = find(year(Time) == 2023 & month(Time) == 12);
Time = Time(jtFirst:jtLast);
X = X(jtFirst:jtLast, :);

jtFirstOOS = find(year(Time) == 2020 & month(Time) == 1);

% Extract OOS period indices
oos_idx = (jtFirstOOS + h):length(Time);
oos_time = Time(oos_idx);

%% Compare scores
fprintf('=== SCORE COMPARISON ===\n');
valid_scores = ~isnan(ScoreST_OOS) & ~isnan(ScoreSTIPonly_OOS);
diff_scores = abs(ScoreST_OOS - ScoreSTIPonly_OOS);

fprintf('Number of valid observations: %d\n', sum(valid_scores));
fprintf('Mean absolute difference: %.6f\n', mean(diff_scores(valid_scores)));
fprintf('Max absolute difference: %.6f\n', max(diff_scores(valid_scores)));
fprintf('Median absolute difference: %.6f\n', median(diff_scores(valid_scores)));
fprintf('Std of differences: %.6f\n', std(diff_scores(valid_scores)));

% Check if they're identical (within numerical precision)
identical_threshold = 1e-10;
num_identical = sum(diff_scores(valid_scores) < identical_threshold);
fprintf('Number of identical scores (diff < 1e-10): %d / %d (%.1f%%)\n', ...
    num_identical, sum(valid_scores), 100*num_identical/sum(valid_scores));

%% Compare quantiles
fprintf('\n=== QUANTILE COMPARISON (Out-of-Sample) ===\n');
% Compare quantiles at selected quantile levels
QQ = 0.05:0.05:0.95;
[~, jq05] = min(abs(QQ - 0.05));
[~, jq25] = min(abs(QQ - 0.25));
[~, jq50] = min(abs(QQ - 0.50));
[~, jq75] = min(abs(QQ - 0.75));
[~, jq95] = min(abs(QQ - 0.95));

for jq = [jq05, jq25, jq50, jq75, jq95]
    q_val = QQ(jq);
    valid_q = ~isnan(YQ_OOS(:, jq)) & ~isnan(YQIPonly_OOS(:, jq));
    diff_q = abs(YQ_OOS(:, jq) - YQIPonly_OOS(:, jq));
    
    fprintf('\nQuantile %.2f:\n', q_val);
    fprintf('  Mean absolute difference: %.6f\n', mean(diff_q(valid_q)));
    fprintf('  Max absolute difference: %.6f\n', max(diff_q(valid_q)));
    fprintf('  Relative difference (mean): %.4f%%\n', ...
        100 * mean(diff_q(valid_q)) / mean(abs(YQ_OOS(valid_q, jq))));
end

%% Compare distribution parameters (Out-of-Sample)
fprintf('\n=== DISTRIBUTION PARAMETERS COMPARISON ===\n');
valid_par = ~any(isnan(STpar_OOS), 2) & ~any(isnan(STparIPonly_OOS), 2);

par_names = {'Location (lc)', 'Scale (sc)', 'Shape (sh)', 'DF (df)'};
for i = 1:4
    diff_par = abs(STpar_OOS(valid_par, i) - STparIPonly_OOS(valid_par, i));
    fprintf('\n%s:\n', par_names{i});
    fprintf('  Mean absolute difference: %.6f\n', mean(diff_par));
    fprintf('  Max absolute difference: %.6f\n', max(diff_par));
    fprintf('  Mean value (Full model): %.6f\n', mean(STpar_OOS(valid_par, i)));
    fprintf('  Mean value (IP only): %.6f\n', mean(STparIPonly_OOS(valid_par, i)));
end

%% Check Gas Price variable
fprintf('\n=== GAS PRICE VARIABLE ANALYSIS ===\n');
Diff_GP = X(:, strcmp(Mnem, 'Diff_Gas_Price'));
fprintf('Gas Price (Diff_GP) statistics:\n');
fprintf('  Mean: %.6f\n', mean(Diff_GP, 'omitnan'));
fprintf('  Std: %.6f\n', std(Diff_GP, 'omitnan'));
fprintf('  Min: %.6f\n', min(Diff_GP, [], 'omitnan'));
fprintf('  Max: %.6f\n', max(Diff_GP, [], 'omitnan'));
fprintf('  Range: %.6f\n', range(Diff_GP, 'omitnan'));

% Check in OOS period
oos_gp = Diff_GP(oos_idx);
fprintf('\nIn Out-of-Sample period (from %s):\n', datestr(oos_time(1)));
fprintf('  Mean: %.6f\n', mean(oos_gp, 'omitnan'));
fprintf('  Std: %.6f\n', std(oos_gp, 'omitnan'));
fprintf('  Range: %.6f\n', range(oos_gp, 'omitnan'));

%% Check quantile regression coefficients
fprintf('\n=== QUANTILE REGRESSION COEFFICIENT ANALYSIS ===\n');
fprintf('Comparing coefficients for the median (50th quantile)...\n');

QQ = 0.05:0.05:0.95;
[~, jq50_idx] = min(abs(QQ - 0.50));

% Extract relevant data
y = X(:, strcmp(Mnem, 'Diff_IP'));
Diff_GP = X(:, strcmp(Mnem, 'Diff_Gas_Price'));
Z = [ones(size(y)), Diff_GP, y];
ZIPonly = [ones(size(y)), y];

% Look at a few out-of-sample periods
sample_periods = [jtFirstOOS, jtFirstOOS + 12, jtFirstOOS + 24, length(Time) - h];
sample_periods = sample_periods(sample_periods <= length(Time) - h);

fprintf('\nSample quantile regression coefficients:\n');
for jt = sample_periods
    % Construct yh for this horizon
    yh = filter(ones(h, 1) / h, 1, y);
    yh(1:(h - 1)) = NaN;
    
    % Estimate at median
    b_full = rq(Z(1:(jt - h), :), yh((h + 1):jt, :), 0.50);
    b_iponly = rq(ZIPonly(1:(jt - h), :), yh((h + 1):jt, :), 0.50);
    
    fprintf('\nAt time %s (jt=%d):\n', datestr(Time(jt)), jt);
    fprintf('  Full model: [Intercept=%.4f, GasPrice=%.4f, IP=%.4f]\n', b_full);
    fprintf('  IP only:    [Intercept=%.4f, IP=%.4f]\n', b_iponly);
    fprintf('  Gas Price coefficient: %.6f\n', b_full(2));
end

%% Create comparison plots
fprintf('\n=== GENERATING COMPARISON PLOTS ===\n');

% Plot 1: Score differences over time
figure('Position', [100, 100, 1200, 400]);
subplot(1, 2, 1);
plot(oos_time, diff_scores(oos_idx), 'b-', 'LineWidth', 1.5);
xlabel('Time');
ylabel('Absolute Score Difference');
title('Difference Between Two Models'' Scores');
grid on;
xtickformat('yyyy-MM');
fprintf('  Plot 1: Score differences - Max diff: %.6f\n', max(diff_scores(valid_scores)));

% Plot 2: Quantile differences (median)
subplot(1, 2, 2);
diff_q50 = abs(YQ_OOS(:, jq50) - YQIPonly_OOS(:, jq50));
plot(oos_time, diff_q50(oos_idx), 'r-', 'LineWidth', 1.5);
xlabel('Time');
ylabel('Absolute Quantile Difference (50th)');
title('Difference in Median Predictions');
grid on;
xtickformat('yyyy-MM');
fprintf('  Plot 2: Quantile differences (median) - Max diff: %.6f\n', max(diff_q50(~isnan(diff_q50))));

sgtitle(sprintf('Model Comparison for Horizon h=%d', h), 'FontSize', 14, 'FontWeight', 'bold');

% Save figure
if ~exist('FigDiagnostics', 'dir')
    mkdir('FigDiagnostics');
end
filename_fig = fullfile('FigDiagnostics', sprintf('ScoreComparison_H%d.pdf', h));
if exist('printpdf', 'file')
    printpdf(gcf, filename_fig);
    fprintf('  Figure saved to: %s\n', filename_fig);
end

%% Summary and interpretation
fprintf('\n=== INTERPRETATION ===\n');
fprintf('If scores are identical or very similar, possible reasons:\n');
fprintf('1. Gas Price coefficient is near zero in quantile regressions\n');
fprintf('2. Gas Price has very low variation in out-of-sample period\n');
fprintf('3. Quantile regressions produce similar quantiles\n');
fprintf('4. Fitted distributions end up being very similar\n');
fprintf('5. Scores are evaluated at realized values where both densities are similar\n');
fprintf('\nCheck the outputs above to identify which reason applies.\n');









