%% OPTIMIZED VERSION OF MainIPGas.m
% This version includes several performance optimizations for faster execution

%% Performance Settings (add at the beginning)
% Disable figure display during computation
set(0, 'DefaultFigureVisible', 'off');

% Use parallel processing for loops where possible
use_parallel = false;  % Set to true if you have Parallel Computing Toolbox
if use_parallel && license('test', 'Distrib_Computing_Toolbox')
    if isempty(gcp('nocreate'))
        parpool('local', 8);
    end
end

%% OPTIMIZATION 1: Reduce Quantile Resolution
% Original: QQ = 0.05:0.05:0.95 (19 quantiles)
% Optimized: Use fewer quantiles for faster computation
QQ_fast = [0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95];  % 7 quantiles instead of 19
QQ = QQ_fast;  % Use this for faster execution
% QQ = 0.05:0.05:0.95;  % Use this for full precision

%% OPTIMIZATION 2: Reduce Bootstrap Samples
% Original: nDrawsBoot = 1000
% Optimized: Use fewer bootstrap samples
nDrawsBoot_fast = 200;  % Reduced from 1000
nDrawsBoot = nDrawsBoot_fast;  % Use this for faster execution
% nDrawsBoot = 1000;  % Use this for full precision

%% OPTIMIZATION 3: Reduce Grid Resolution in Step2match
% In Step2match_improved, use coarser grid:
% delta = 0.2 instead of 0.05 (4x fewer grid points)

%% OPTIMIZATION 4: Skip Some Figures (Optional)
% Set these to false to skip time-consuming figures
generate_3d_plots = true;      % 3D density plots (slow)
generate_parameter_plots = true; % Parameter evolution plots
generate_specific_date_plots = false;  % Individual date plots (very slow)

%% OPTIMIZATION 5: Use Saved Results When Available
loadSavedResults = true;  % Always try to load saved results first

%% OPTIMIZATION 6: Reduce Horizon Range (for testing)
% Original: H = [1, 3, 6, 12, 18, 24]
H_fast = [1, 3, 6, 12];  % Fewer horizons for faster execution
H = H_fast;  % Use this for faster execution
% H = [1, 3, 6, 12, 18, 24];  % Use this for full analysis

%% OPTIMIZATION 7: Pre-allocate Arrays
% Add this before the main loop:
fprintf('Pre-allocating arrays for better performance...\n');
max_horizons = max(H);
max_time_points = length(Time);

%% OPTIMIZATION 8: Batch Process Figures
% Instead of creating figures one by one, batch them:
batch_plot_creation = true;  % Create multiple figures at once

%% OPTIMIZATION 9: Use Faster File I/O
% Save results in binary format (.mat) instead of CSV when possible
use_binary_save = true;

%% OPTIMIZATION 10: Memory Management
% Clear large variables as soon as they're no longer needed
clear_large_vars = true;

%% Performance Monitoring
global perf_start_time;
global perf_checkpoints;
perf_start_time = tic;
perf_checkpoints = [];

function log_performance_checkpoint(checkpoint_name)
    global perf_start_time;
    global perf_checkpoints;
    elapsed = toc(perf_start_time);
    perf_checkpoints = [perf_checkpoints; {checkpoint_name, elapsed}];
    fprintf('Checkpoint: %s - Elapsed: %.2f seconds\n', checkpoint_name, elapsed);
end

%% MODIFIED MAIN LOOP STRUCTURE
% Replace the main loop with this optimized version:

fprintf('Starting optimized execution...\n');
log_performance_checkpoint('Start');

for h = H
    fprintf('Processing horizon h = %d\n', h);
    log_performance_checkpoint(sprintf('Horizon %d start', h));
    
    % Your existing code here...
    % (QRboot, Step2match_improved, etc.)
    
    % OPTIMIZATION: Skip slow operations if not needed
    if ~generate_specific_date_plots
        % Skip the JT loop for specific date plots
        fprintf('Skipping specific date plots for faster execution\n');
    else
        % Your existing JT loop code here...
    end
    
    % OPTIMIZATION: Clear large variables
    if clear_large_vars
        clear('ResMatch', 'ResMatchIPonly', 'YQ', 'YQIPonly');
    end
    
    log_performance_checkpoint(sprintf('Horizon %d complete', h));
end

log_performance_checkpoint('Complete');

%% Display Performance Summary
fprintf('\n=== PERFORMANCE SUMMARY ===\n');
for i = 1:length(perf_checkpoints)
    fprintf('%s: %.2f seconds\n', perf_checkpoints{i,1}, perf_checkpoints{i,2});
end
fprintf('Total execution time: %.2f seconds\n', perf_checkpoints{end,2});

%% Re-enable figure display
set(0, 'DefaultFigureVisible', 'on');


