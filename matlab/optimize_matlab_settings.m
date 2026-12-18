% MATLAB Performance Optimization for M4 Pro MacBook
% Run this script before running MainIPGas.m for maximum performance

%% 1. Memory and Threading Settings
% Set maximum number of computational threads (M4 Pro has 12 CPU cores)
maxNumCompThreads(12);  % Use all available cores

% Set memory preferences for large datasets
memory('showMemInfo');  % Check current memory usage

%% 2. Graphics and Display Optimizations
% Disable unnecessary graphics features for faster plotting
set(0, 'DefaultFigureVisible', 'off');  % Don't display figures during computation
set(0, 'DefaultFigurePaperPositionMode', 'auto');  % Faster figure positioning
set(0, 'DefaultFigureInvertHardcopy', 'off');  % Skip color inversion

% Optimize figure rendering
set(0, 'DefaultAxesLineStyleOrder', '-', 'DefaultLineLineWidth', 1);
set(0, 'DefaultAxesFontSize', 12);  % Smaller font for faster rendering

%% 3. Parallel Computing Setup (if available)
% Check if Parallel Computing Toolbox is available
if license('test', 'Distrib_Computing_Toolbox')
    try
        % Start parallel pool with optimal number of workers
        if isempty(gcp('nocreate'))
            parpool('local', 8);  % Use 8 workers (leave some cores for system)
            fprintf('Parallel pool started with %d workers\n', 8);
        else
            fprintf('Parallel pool already running with %d workers\n', gcp().NumWorkers);
        end
    catch
        fprintf('Parallel Computing Toolbox not available or error starting pool\n');
    end
else
    fprintf('Parallel Computing Toolbox not available\n');
end

%% 4. Optimization Settings
% Set optimization options for better performance
options = optimset('Display', 'off', 'MaxFunEvals', 50000, 'MaxIter', 50000);
optimset('Algorithm', 'interior-point');  % Use efficient algorithm

%% 5. File I/O Optimizations
% Set MATLAB to use faster file operations
matlab.io.datastore.FileSet.setDefaultMaxDatastoreSize(1000000000);  % 1GB

%% 6. JIT Compiler Settings
% Ensure JIT compiler is enabled (should be by default)
feature('jit', 'on');

%% 7. Memory Management
% Clear unnecessary variables and set garbage collection
if exist('ans', 'var'), clear('ans'); end
if exist('ans', 'var'), clear('ans'); end

%% 8. Display Settings
% Reduce console output for faster execution
format compact;
warning('off', 'MATLAB:rankDeficientMatrix');
warning('off', 'MATLAB:nearlySingularMatrix');

%% 9. Check System Resources
fprintf('\n=== SYSTEM PERFORMANCE CHECK ===\n');
fprintf('MATLAB Version: %s\n', version);
fprintf('Available Memory: %.2f GB\n', memory().MemAvailableAllArrays / 1024^3);
fprintf('Max Computational Threads: %d\n', maxNumCompThreads);
fprintf('Current Working Directory: %s\n', pwd);

%% 10. Performance Monitoring Setup
% Create performance monitoring variables
global perf_start_time;
global perf_checkpoints;
perf_start_time = tic;
perf_checkpoints = [];

fprintf('\n=== OPTIMIZATION COMPLETE ===\n');
fprintf('Ready to run MainIPGas.m with optimal settings\n');
fprintf('Use tic/toc or profiler to monitor performance\n\n');


