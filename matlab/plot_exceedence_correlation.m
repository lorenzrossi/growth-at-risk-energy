function [fig_combined, fig_separate, results] = plot_exceedence_correlation(X, Y, varargin)
%PLOT_EXCEEDENCE_CORRELATION Plot exceedence correlations between two variables
%
%   [fig_combined, fig_separate, results] = plot_exceedence_correlation(X, Y)
%   [fig_combined, fig_separate, results] = plot_exceedence_correlation(X, Y, Name, Value)
%
%   INPUTS:
%       X, Y:  Tx1 vectors of data
%       
%   OPTIONAL NAME-VALUE PAIRS:
%       'quantiles':     Quantiles to explore (default: [0.5:0.05:0.95]')
%       'var_names':     Cell array with variable names {X_name, Y_name} 
%                        (default: {'X', 'Y'})
%       'plot_folder':   Folder to save plots (default: '' = no saving)
%       'save_plots':    Logical, whether to save plots (default: false)
%       'verbose':       Logical, whether to print progress (default: true)
%       'indic':         Scalar, 1 for quantiles, 0 for std devs (default: 1)
%
%   OUTPUTS:
%       fig_combined:   Figure handle for combined plot
%       fig_separate:   Figure handle for separate subplots
%       results:        Structure with correlation results
%           - out1:         Raw correlation values
%           - qc1:          Quantiles used
%           - teststat:     Test statistic
%           - pval:         P-value
%           - lower_corr:   Lower tail correlations
%           - upper_corr:   Upper tail correlations
%           - lower_q:      Quantiles for lower tail
%           - upper_q:      Quantiles for upper tail
%
%   EXAMPLE:
%       [fig1, fig2, res] = plot_exceedence_correlation(Diff_IP, Diff_GP, ...
%           'quantiles', (0.5:0.05:0.95)', ...
%           'var_names', {'IP Growth', 'Gas Price Growth'}, ...
%           'plot_folder', 'FigCorrel', ...
%           'save_plots', true);
%
%   See also: exceedence_correl

%% Parse inputs
p = inputParser;
addRequired(p, 'X', @(x) isnumeric(x) && isvector(x));
addRequired(p, 'Y', @(x) isnumeric(x) && isvector(x));
addParameter(p, 'quantiles', (0.5:0.05:0.95)', @(x) isnumeric(x) && isvector(x));
addParameter(p, 'var_names', {'X', 'Y'}, @(x) iscell(x) && length(x) == 2);
addParameter(p, 'plot_folder', '', @ischar);
addParameter(p, 'save_plots', false, @islogical);
addParameter(p, 'verbose', true, @islogical);
addParameter(p, 'indic', 1, @(x) isnumeric(x) && isscalar(x));

parse(p, X, Y, varargin{:});

qc = p.Results.quantiles;
var_names = p.Results.var_names;
plot_folder = p.Results.plot_folder;
save_plots = p.Results.save_plots;
verbose = p.Results.verbose;
indic = p.Results.indic;

% Ensure X and Y are column vectors
X = X(:);
Y = Y(:);

% Check data length
if length(X) ~= length(Y)
    error('X and Y must have the same length');
end

%% Compute exceedence correlations
if verbose
    fprintf('\n[Exceedence Correlation] %s vs. %s across quantiles...\n', ...
        var_names{1}, var_names{2});
end

[out1, qc1, teststat, pval] = exceedence_correl(X, Y, qc, indic);

%% Process results
% Remove NaNs from correlation values
valid_idx = ~isnan(out1);
out1_clean = out1(valid_idx);

if verbose
    fprintf('Computed correlations for %d quantiles (after removing NaNs)\n', length(out1_clean));
    fprintf('Test statistic: %.4f, p-value: %.4f\n', teststat, pval);
end

% Find midpoint in the correlation array (after NaN removal)
midpoint = floor(length(out1_clean)/2);

% Create separate arrays for lower and upper tails from the filtered data
% Ensure we don't exceed array bounds
lower_corr = out1_clean(1:min(midpoint, length(out1_clean)));
upper_corr = out1_clean(min(midpoint+1, length(out1_clean)):end);

% FIXED: Flip arrays to correct reverse ordering as per exceedence_correl comment
% The function stores values in reverse order: lower tail from extreme (0.05) to median (0.5),
% and upper tail from median (0.5) to extreme (0.95). Flipping puts them in increasing order.
lower_corr = flipud(lower_corr);
upper_corr = flipud(upper_corr);

% Calculate the midpoint of the quantiles array (use original qc1)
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

if verbose
    fprintf('Lower tail: %d values, Upper tail: %d values\n', ...
        length(lower_corr), length(upper_corr));
end

%% Store results
results = struct();
results.out1 = out1;
results.qc1 = qc1;
results.teststat = teststat;
results.pval = pval;
results.lower_corr = lower_corr;
results.upper_corr = upper_corr;
results.lower_q = lower_q;
results.upper_q = upper_q;

%% Create plots
fig_combined = [];
fig_separate = [];

if isempty(lower_q) || isempty(upper_q)
    if verbose
        fprintf('Not enough data to create meaningful plots.\n');
    end
    return;
end

%% Plot 1: Combined plot
fig_combined = figure;
plot(lower_q, lower_corr, '-o', 'LineWidth', 2, 'DisplayName', 'Lower Tail Corr', ...
    'MarkerSize', 6);
hold on;
plot(upper_q, upper_corr, '-s', 'LineWidth', 2, 'DisplayName', 'Upper Tail Corr', ...
    'MarkerSize', 6);

% Add vertical line at median
central_q = 0.5;
line([central_q, central_q], ylim, 'LineStyle', '--', 'Color', 'k', ...
    'LineWidth', 1.5, 'DisplayName', 'Median');

xlabel('Quantile Threshold', 'FontSize', 12);
ylabel('Exceedence Correlation', 'FontSize', 12);
title(sprintf('Complete Exceedence Correlation Profile: %s vs. %s', ...
    var_names{1}, var_names{2}), 'FontSize', 14);
legend('Location', 'best');
grid on;
box on;

% Save combined plot if requested
if save_plots && ~isempty(plot_folder)
    if ~exist(plot_folder, 'dir')
        mkdir(plot_folder);
    end
    % Create descriptive filename from variable names
    filename_base = sprintf('Exceedence_%s_vs_%s', ...
        strrep(var_names{1}, ' ', '_'), strrep(var_names{2}, ' ', '_'));
    filename_base = regexprep(filename_base, '[^a-zA-Z0-9_]', '_'); % Remove special chars
    filename = fullfile(plot_folder, [filename_base, '_Complete.pdf']);
    if exist('printpdf', 'file') == 2
        printpdf(fig_combined, filename);
    else
        saveas(fig_combined, filename);
    end
    if verbose
        fprintf('Saved combined plot to: %s\n', filename);
    end
end

%% Plot 2: Separate subplots
fig_separate = figure;

% Lower tail plot
subplot(2, 1, 1);
plot(lower_q, lower_corr, '-o', 'LineWidth', 2, ...
    'Color', [0, 0.447, 0.741], 'MarkerSize', 6);
grid on;
box on;
title('Lower Tail Correlations (X \leq q, Y \leq q)', 'FontSize', 12);
xlabel('Quantile (q)', 'FontSize', 11);
ylabel('Correlation', 'FontSize', 11);
if ~isempty(lower_q)
    xlim([min(lower_q), max(lower_q)]);
end

% Upper tail plot
subplot(2, 1, 2);
plot(upper_q, upper_corr, '-s', 'LineWidth', 2, ...
    'Color', [0.85, 0.325, 0.098], 'MarkerSize', 6);
grid on;
box on;
title('Upper Tail Correlations (X \geq q, Y \geq q)', 'FontSize', 12);
xlabel('Quantile (q)', 'FontSize', 11);
ylabel('Correlation', 'FontSize', 11);
if ~isempty(upper_q)
    xlim([min(upper_q), max(upper_q)]);
end

% Add overall title (use sgtitle if available, otherwise skip)
try
    sgtitle(sprintf('Exceedence Correlations: %s vs. %s', ...
        var_names{1}, var_names{2}), 'FontSize', 14);
catch
    % sgtitle not available in older MATLAB versions, skip it
end

% Save separate plots if requested
if save_plots && ~isempty(plot_folder)
    % Create descriptive filename from variable names
    filename_base = sprintf('Exceedence_%s_vs_%s', ...
        strrep(var_names{1}, ' ', '_'), strrep(var_names{2}, ' ', '_'));
    filename_base = regexprep(filename_base, '[^a-zA-Z0-9_]', '_'); % Remove special chars
    filename = fullfile(plot_folder, [filename_base, '_Separate.pdf']);
    if exist('printpdf', 'file') == 2
        printpdf(fig_separate, filename);
    else
        saveas(fig_separate, filename);
    end
    if verbose
        fprintf('Saved separate plots to: %s\n', filename);
    end
end

if verbose
    fprintf('Plots created successfully.\n');
end

end

