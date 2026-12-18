%% Quantile regressions and density matching
% This script estimates quantile regressions of future GDP on current
% values of GDP and the NFCI, and matches skewed t-distributions to the 
% estimated quantiles. It produces the charts presented in the following
% figures:
% - Figure 1. Distribution of IPI Change over time.
% - Figure 5. Predicted Distributions.
% - Figure 6. Median, Interquartile Range, and 5 Percent Quantile of the
%             Predicted Distribution.
% - Figure 7. The Conditional Quantiles and the Skewed t-Distribution.
% - Figure 8. Probability Densities.
% - Figure 9. Growth Entropy and Expected Shortfall over Time.
% - Figure 13. Mean, Q95-Q05 Range, and Entropy.
% - Figure 14. Median, Interquartile Range, and 5 Percent Quantile.
% - Figure A.1. Predictive Distribution of IPI Change: Location and Scale
%               Parameters over Time.
% - Figure A.2. Predictive Distribution of IPI Change: Shape and Degrees of
%               Freedom over Time.
% - Figures A.3 and A.4. Predictive Distribution of IPI Change: Moments
%                        over Time.
% 
% This script requires MATLAB's Optimization Toolbox.
% 
% From the replication files for:
% Tobias Adrian, Nina Boyarchenko, and Domenico Giannone (2018):
% "Vulnerable Growth," American Economic Review.
%% Clear workspace, set file paths and graphics/estimation settings
clear
close all
clc

% Performance optimizations - no impact on results
maxNumCompThreads(12);  % Use all M4 Pro cores
feature('jit', 'on');   % Enable JIT compilation
set(0, 'DefaultFigureVisible', 'off');  % Disable figure display during computation

fprintf('Performance optimizations enabled:\n');
fprintf('- Using all %d CPU cores\n', maxNumCompThreads);
fprintf('- Figure display disabled during computation\n');
fprintf('- JIT compilation enabled\n');

% Helper functions for dynamic axis limits
function setDynamicYLim(data, padding_factor)
    if nargin < 2
        padding_factor = 0.1; % 10% padding by default
    end
    
    % Handle complex values by taking real part
    if ~isreal(data)
        data = real(data);
        warning('Complex values detected in y-axis data. Using real part only.');
    end
    
    % Remove NaN and Inf values
    data = data(~isnan(data) & ~isinf(data));
    
    if ~isempty(data)
        y_min = min(data);
        y_max = max(data);
        y_range = y_max - y_min;
        y_padding = padding_factor * y_range;
        if ~(isfinite(y_padding) && y_padding > 0)
            % constant series (e.g. df at the bound of its grid): pad around it
            y_padding = max(0.1 * abs(y_max), 0.5);
        end
        ylim([y_min - y_padding, y_max + y_padding])
    else
        warning('No valid data for y-axis limits. Using default range.');
        ylim([-1, 1])
    end
end

function setDynamicXLim(data, padding_factor)
    if nargin < 2
        padding_factor = 0.1; % 10% padding by default
    end
    
    % Handle complex values by taking real part
    if ~isreal(data)
        data = real(data);
        warning('Complex values detected in x-axis data. Using real part only.');
    end
    
    % Remove NaN and Inf values
    data = data(~isnan(data) & ~isinf(data));
    
    if ~isempty(data)
        x_min = min(data);
        x_max = max(data);
        x_range = x_max - x_min;
        x_padding = padding_factor * x_range;
        if ~(isfinite(x_padding) && x_padding > 0)
            % constant series (e.g. df at the bound of its grid): pad around it
            x_padding = max(0.1 * abs(x_max), 0.5);
        end
        xlim([x_min - x_padding, x_max + x_padding])
    else
        warning('No valid data for x-axis limits. Using default range.');
        xlim([-1, 1])
    end
end

function setDynamicAxisLim(data_x, data_y, padding_factor)
    if nargin < 3
        padding_factor = 0.1; % 10% padding by default
    end
    
    % X-axis limits
    if ~isempty(data_x)
        % Handle complex values by taking real part
        if ~isreal(data_x)
            data_x = real(data_x);
            warning('Complex values detected in x-axis data. Using real part only.');
        end
        
        % Remove NaN and Inf values
        data_x = data_x(~isnan(data_x) & ~isinf(data_x));
        
        if ~isempty(data_x)
            x_min = min(data_x);
            x_max = max(data_x);
            x_range = x_max - x_min;
            x_padding = padding_factor * x_range;
            if ~(isfinite(x_padding) && x_padding > 0)
                % constant series (e.g. df at the bound of its grid): pad around it
                x_padding = max(0.1 * abs(x_max), 0.5);
            end
            xlim([x_min - x_padding, x_max + x_padding])
        end
    end
    
    % Y-axis limits
    if ~isempty(data_y)
        % Handle complex values by taking real part
        if ~isreal(data_y)
            data_y = real(data_y);
            warning('Complex values detected in y-axis data. Using real part only.');
        end
        
        % Remove NaN and Inf values
        data_y = data_y(~isnan(data_y) & ~isinf(data_y));
        
        if ~isempty(data_y)
            y_min = min(data_y);
            y_max = max(data_y);
            y_range = y_max - y_min;
            y_padding = padding_factor * y_range;
            if ~(isfinite(y_padding) && y_padding > 0)
                % constant series (e.g. df at the bound of its grid): pad around it
                y_padding = max(0.1 * abs(y_max), 0.5);
            end
            ylim([y_min - y_padding, y_max + y_padding])
        end
    end
end

function setDynamicScatterLim(data_x, data_y, padding_factor)
    if nargin < 3
        padding_factor = 0.1; % 10% padding by default
    end
    
    % Handle complex values by taking real part
    if ~isreal(data_x)
        data_x = real(data_x);
        warning('Complex values detected in x-axis data. Using real part only.');
    end
    if ~isreal(data_y)
        data_y = real(data_y);
        warning('Complex values detected in y-axis data. Using real part only.');
    end
    
    % Remove NaN and Inf values
    valid_idx = ~isnan(data_x) & ~isnan(data_y) & ~isinf(data_x) & ~isinf(data_y);
    data_x = data_x(valid_idx);
    data_y = data_y(valid_idx);
    
    if ~isempty(data_x) && ~isempty(data_y)
        % X-axis limits
        x_min = min(data_x);
        x_max = max(data_x);
        x_range = x_max - x_min;
        x_padding = padding_factor * x_range;
        if ~(isfinite(x_padding) && x_padding > 0)
            % constant series (e.g. df at the bound of its grid): pad around it
            x_padding = max(0.1 * abs(x_max), 0.5);
        end
        xlim([x_min - x_padding, x_max + x_padding])
        
        % Y-axis limits
        y_min = min(data_y);
        y_max = max(data_y);
        y_range = y_max - y_min;
        y_padding = padding_factor * y_range;
        if ~(isfinite(y_padding) && y_padding > 0)
            % constant series (e.g. df at the bound of its grid): pad around it
            y_padding = max(0.1 * abs(y_max), 0.5);
        end
        ylim([y_min - y_padding, y_max + y_padding])
    else
        warning('No valid data for scatter plot limits. Using default range.');
        xlim([-1, 1])
        ylim([-1, 1])
    end
end

addpath('azzalini')

set(0, 'defaultAxesFontName', 'Times');
set(0, 'DefaultAxesFontSize',15)
set(0, 'defaultAxesLineStyleOrder', '-|--|:', 'defaultLineLineWidth', 1.5)
setappdata(0, 'defaultAxesXTickFontSize', 1)
setappdata(0, 'defaultAxesYTickFontSize', 1)

% Specification (Dec 2026):
%   main       : IP lag + NOPI + COVID dummy (useCISS = false)
%   robustness : IP lag + NOPI + CISS + COVID dummy (useCISS = true)
% The dummy marks Mar-Jun 2020 (covidDummy.m) and enters each (t, t+h) pair
% on the target window (targetDummy.m, inside QRboot); fitted quantiles set
% it to 0. In the robustness spec the IP-only benchmark also includes CISS,
% so the comparison isolates the price variable. Cache files and folders
% carry specTag.
useCovidDummy = true;
useCISS       = false;
% RunAllSpecs.m overrides these through appdata (it survives the clear above)
if isappdata(0, 'GaR_useCovidDummy'), useCovidDummy = getappdata(0, 'GaR_useCovidDummy'); end
if isappdata(0, 'GaR_useCISS'),       useCISS       = getappdata(0, 'GaR_useCISS');       end
specTag = '';
if ~useCovidDummy, specTag = [specTag, '_noDUM']; end
if useCISS,        specTag = [specTag, '_CISS'];  end

% Folder to store figures
FigSubFolder = ['FigMainResults_NOPI', specTag];
if ~exist(FigSubFolder,'dir')
    mkdir(FigSubFolder);
end

% Should saved density matching results be loaded?
% Or should density matching be reperformed?
loadSavedResults = true;

% Brent data (this load was missing: the section relied on X left in memory)
load('DataOIL.mat', 'X', 'Time', 'Mnem')

% Use 2004-2023 subsample
jtFirst = find(year(Time) == 2004 & month(Time) ==  1);
jtLast  = find(year(Time) == 2023 & month(Time) == 12);
Time = Time(jtFirst:jtLast);
X = X(jtFirst:jtLast, :);
clear('jtFirst', 'jtLast')

% Extract relevant data
Diff_BP = X(:, strcmp(Mnem, 'Diff_BP')); % Industrial Production Index (First Differences)
BRENT_PRICE = X(:, strcmp(Mnem, 'BRENT_PRICE'));
logBP = 100*log(BRENT_PRICE);

% Hamilton (1996) 12-month net price increase on p = 100*log(P), computed
% by netIncrease.m (single definition for the whole project). The first 12
% months have no full look-back window and are NaN, so they are excluded
% from estimation instead of entering as artificial zeros.
NOPI = netIncrease(BRENT_PRICE, 12);
TimeNOPI = Time;   % NOPI is aligned to IP by date below

% Load data and fix forecast settings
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
assert(isequal(Time(:), TimeNOPI(:)), 'NOPI and IP dates do not match: align by date.');

% Extract relevant data
Diff_IP = X(:, strcmp(Mnem, 'Diff_IP')); % Industrial Production Index (First Differences)
IP = X(:, strcmp(Mnem, 'IP'));

% Forecast settings
H = [1:12];          % Horizons to forecast (# of months ahead)
QQ = 0.05:0.05:0.95; % Quantiles to estimate in quantile regressions (from 5th to 95th by 5)
% Indices for selected quantiles
[~, jq05] = min(abs(QQ - 0.05));
[~, jq25] = min(abs(QQ - 0.25));
[~, jq50] = min(abs(QQ - 0.50));
[~, jq75] = min(abs(QQ - 0.75));
[~, jq95] = min(abs(QQ - 0.95));

% Construct average growth rates
y = X(:, strcmp(Mnem, 'Diff_IP'));
for h = 1:12
    %Yh(:, h) = y;
    Yh(:, h) = filter(ones(1, h) / h, 1, y);
    Yh(1:(h - 1), h) = NaN;
end

%Dates for which you want to plot the density (these are arbitrary, I chose
%the periods of GFC, COVID, and Russian invasion)
JT = [
    %find(year(Time) == 2008 & month(Time) == 10);
    find(year(Time) == 2020 & month(Time) == 4);
    find(year(Time) == 2022 & month(Time) ==  3);
    ];

% Dynamic axis limits for various plots (these are horizon-dependent)
% Calculate limits based on actual data range with padding
ylimsPredictedDistribution = zeros(12, 2);
for h = 1:12
    % Get the data for this horizon (remove NaN values)
    yh_data = Yh(:, h);
    yh_data = yh_data(~isnan(yh_data));
    
    if ~isempty(yh_data)
        y_min = min(yh_data);
        y_max = max(yh_data);
        y_range = y_max - y_min;
        y_padding = 0.15 * y_range; % 15% padding for better visualization
        ylimsPredictedDistribution(h, :) = [y_min - y_padding, y_max + y_padding];
    else
        % Fallback to reasonable defaults if no data
        ylimsPredictedDistribution(h, :) = [-25, 25];
    end
end

%% Main results
% Estimate quantile regressions (for all quantiles and forecast horizons)
covD = [];
if useCovidDummy, covD = covidDummy(Time); end
CISSx = [];
if useCISS, CISSx = loadCISS(Time, 'EA'); end
ResMain    = QRboot([NOPI, CISSx], y, H, 1, QQ, 0, 4, 'target_dummy', covD);
ResIPonly  = QRboot(CISSx, y, H, 1, QQ, 0, 4, 'target_dummy', covD);
ResUnc     = QRboot([], y, H, 0, QQ, 0, 4, 'target_dummy', covD);

% Alternative: Recalculate ylimsPredictedDistribution based on quantile regression results
% Uncomment the following lines if you want limits based on QR results instead of raw data
% ylimsPredictedDistribution = zeros(12, 2);
% for h = 1:12
%     YQ_h = ResMain.YQ(:, :, h);
%     YQ_h = YQ_h(~isnan(YQ_h(:)));
%     
%     if ~isempty(YQ_h)
%         y_min = min(YQ_h);
%         y_max = max(YQ_h);
%         y_range = y_max - y_min;
%         y_padding = 0.1 * y_range;
%         ylimsPredictedDistribution(h, :) = [y_min - y_padding, y_max + y_padding];
%     else
%         ylimsPredictedDistribution(h, :) = [-25, 25];
%     end
% end

%% Loop over forecast horizons
for h = H
    % Get quantiles of predictive distribution
    YQunc     = ResUnc.YQ(end, :, h);
    YQ        = ResMain.YQ(:, :, h);
    Y2        = ResMain.Y2(:, h);
    YQIPonly = ResIPonly.YQ(:, :, h);
    QQ        = ResMain.QQ;
    
    %% Figure 5: Predicted Distributions
    filename = fullfile(FigSubFolder, ['IP_M', num2str(h), '_TS.pdf']);
    %if h == 1
    legendLocation = 'NorthWest';
    %elseif h == 3
    %    legendLocation = 'SouthEast';
    %end
    PlotPredictiveTS(YQ, QQ, Time, Yh(:, h),...
                     'ylims', ylimsPredictedDistribution(h, :),...
                     'filename', filename,...
                     'legendLocation', legendLocation);
    clear('filename', 'legendLocation')
    
    %% Figure 6: Median, Interquartile Range, and 5 Percent Quantile
    % (a)/(b) Median and Interquartile Range
    f = figure;
    scatter(YQ(:, jq75) - YQ(:, jq25), YQ(:, jq50), 75, [20, 91, 142] / 255)
    % Dynamic axis limits based on data range with 10% padding
    setDynamicScatterLim(YQ(:, jq75) - YQ(:, jq25), YQ(:, jq50))
    box on;
    xlabel('Interquartile range')
    ylabel('Median')
    filename = fullfile(FigSubFolder, ['IQRvM_M', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')
    
    % (c)/(d) Q5 and Interquartile Range
    f = figure;
    scatter(YQ(:, jq75) - YQ(:, jq25), YQ(:, jq05), 75, [20, 91, 142] / 255)
    box on;
    xlabel('Interquartile range')
    ylabel('5th quantile')
    % Dynamic axis limits based on data range with 10% padding
    setDynamicScatterLim(YQ(:, jq75) - YQ(:, jq25), YQ(:, jq05))
    filename = fullfile(FigSubFolder, ['IQRvQ5_M', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')

    %% Fit skewed-t densities to estimated quantiles OR load saved results
    if loadSavedResults && exist(['ResMatch_NOPI_AGG', specTag, '_H', num2str(h), '.mat'], 'file')
        filename = ['ResMatch_NOPI_AGG', specTag, '_H', num2str(h), '.mat'];   % unique per spec/dataset/horizon
        disp(['Loading saved density matching results from file ', filename])
        load(filename)
        if ~isfield(ResMatch, 'KelleyST')
            error('%s was saved before the quantile-based measures were added: set loadSavedResults = false and rerun.', filename);
        end
        clear('filename')
    else
        disp('Matching densities for quantile regression using IPI and NOPI Change')
        % Use improved fitting with expanded bounds and better optimization
        ResMatch = Step2match_improved(YQ, YQunc, QQ, ...
            'Qmatch', QQ, ...
            'YY_range', [-30, 30], ...
            'delta', 0.02, ...
            'use_improved_interpolation', true, ...
            'display_progress', true);
        disp('Matching densities for quantile regression using IPI only.')
        ResMatchIPonly = Step2match_improved(YQIPonly, YQunc, QQ, ...
            'Qmatch', QQ, ...
            'YY_range', [-30, 30], ...
            'delta', 0.02, ...
            'use_improved_interpolation', true, ...
            'display_progress', true);

        % Save results to .mat file
        filename = ['ResMatch_NOPI_AGG', specTag, '_H', num2str(h), '.mat'];   % unique per spec/dataset/horizon
        disp(['Saving results to file ', filename])
        save(filename, 'ResMatch', 'ResMatchIPonly')
        clear('filename')
    end
    
    %% Figure 1: 3D density plot
    f = figure;
    Time = datenum(Time);
    disp('Checking variable types:')
    disp(['Time: ', class(Time)])
    disp(['ResMatch.YY: ', class(ResMatch.YY)])
    disp(['ResMatch.PST: ', class(ResMatch.PST)])

   if iscell(ResMatch.YY)
       ResMatch.YY = cell2mat(ResMatch.YY);
   end
   if iscell(ResMatch.PST)
       ResMatch.PST = cell2mat(ResMatch.PST);
   end
   ResMatch.YY(isnan(ResMatch.YY) | isinf(ResMatch.YY)) = 0;
   ResMatch.PST(isnan(ResMatch.PST) | isinf(ResMatch.PST)) = 0;

    meshc(Time, ResMatch.YY', ResMatch.PST')
    datetick('x', 'yyyy')
    view(85, 50)
    % Dynamic axis limits based on data range
    set(gca, 'XLim', [Time(1), Time(end)])
    setDynamicYLim(ResMatch.YY)
    xlabel('Time')
    filename = fullfile(FigSubFolder, ['Dens3D_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')
    
    %% Figure A.1: Location and Scale Parameters over Time
    % (a)/(b) Location
    f = figure;
    plot(Time, ResMatch.STpar(:, 1))
    ylabel('Location')
    datetick('x', 'yyyy')
    xlim([Time(1), Time(end)])
    % Dynamic y-axis limits based on data range with 10% padding
    setDynamicYLim(ResMatch.STpar(:, 1))
    filename = fullfile(FigSubFolder, ['Location_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')
    
    % (b)/(c) Scale
    f = figure;
    plot(Time, ResMatch.STpar(:, 2))
    ylabel('Scale')
    datetick('x', 'yyyy')
    xlim([Time(1), Time(end)])
    % Dynamic y-axis limits based on data range with 10% padding
    setDynamicYLim(ResMatch.STpar(:, 2))
    filename = fullfile(FigSubFolder, ['Scale_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename');
    
    %% Figure A.2: Shape and Degrees of Freedom over Time
    % (a)/(b) Shape
    f = figure;
    plot(Time, ResMatch.STpar(:, 3))
    ylabel('Shape')
    datetick('x', 'yyyy')
    xlim([Time(1), Time(end)])
    % Dynamic y-axis limits based on data range with 10% padding
    setDynamicYLim(ResMatch.STpar(:, 3))
    filename = fullfile(FigSubFolder, ['Shape_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')
    
    % (c)/(d) Degrees of Freedom
    f = figure;
    plot(Time, ResMatch.STpar(:, 4))
    ylabel('Degrees of Freedom')
    datetick('x', 'yyyy')
    xlim([Time(1), Time(end)])
    % Dynamic y-axis limits based on data range with 10% padding
    setDynamicYLim(ResMatch.STpar(:, 4))
    filename = fullfile(FigSubFolder, ['DF_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')
    
    %% Figure A.3: Mean and Q95-Q05 range over Time
    % (the variance does not exist for df <= 2, which most fits select)
    % (a)/(b) Mean
    f = figure;
    plot(Time, ResMatch.MeanST)
    ylabel('Mean')
    datetick('x', 'yyyy')
    xlim([Time(1), Time(end)])
    % Dynamic y-axis limits based on data range with 10% padding
    setDynamicYLim(ResMatch.MeanST)
    filename = fullfile(FigSubFolder, ['Mean_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')
    
    % (c)/(d) Q95 - Q05 range (dispersion)
    f = figure;
    plot(Time, ResMatch.RangeST)
    ylabel('Q95 - Q05 range')
    datetick('x', 'yyyy')
    xlim([Time(1), Time(end)])
    % Dynamic y-axis limits based on data range with 10% padding
    setDynamicYLim(ResMatch.RangeST)
    filename = fullfile(FigSubFolder, ['Range_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')
    
    %% Figure A.4: Kelley Skewness and Tail Weight over Time (quantile-based;
    % moment skewness/kurtosis do not exist for df <= 3 / df <= 4)
    % (a)/(b) Kelley skewness (Q95 + Q05 - 2*Q50)/(Q95 - Q05)
    f = figure;
    plot(Time, ResMatch.KelleyST)
    ylabel('Kelley skewness')
    datetick('x', 'yyyy')
    xlim([Time(1), Time(end)])
    % Dynamic y-axis limits based on data range with 10% padding
    setDynamicYLim(ResMatch.KelleyST)
    hline = refline(0, 0);
    hline.Color = ones(1,3) * 0.25;
    hline.LineWidth = 0.5;
    uistack(hline, 'bottom')
    filename = fullfile(FigSubFolder, ['KelleySkewness_H', num2str(h),'.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')
    
    % (c)/(d) Tail weight (Q95 - Q05)/(Q75 - Q25); 2.44 for a normal
    f = figure;
    plot(Time, ResMatch.TailWeightST)
    ylabel('Tail weight (Q95-Q05)/(Q75-Q25)')
    datetick('x', 'yyyy')
    xlim([Time(1), Time(end)])
    % Dynamic y-axis limits based on data range with 10% padding
    setDynamicYLim(ResMatch.TailWeightST)
    hline = refline(0, 2*norminv(0.95)/(2*norminv(0.75)));   % normal = 2.44
    hline.Color = ones(1, 3) * 0.25;
    hline.LineWidth = 0.5;
    uistack(hline, 'bottom')
    filename = fullfile(FigSubFolder, ['TailWeight_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')
    
    % Plot densities for specific dates (Figures 7 and 8)
    for jt = JT'
        % Figure 8: Probability Densities
        f = figure;
        plot(ResMatch.YY, ResMatch.PST(jt + h, :),...
             ResMatch.YY, ResMatchIPonly.PST(jt + h, :), '--');
        % Dynamic axis limits based on data range
        setDynamicAxisLim(ResMatch.YY, [ResMatch.PST(jt + h, :), ResMatchIPonly.PST(jt + h, :)])
        ylabel('PDF')
        legend('IP and NOPIChange', 'IP only', 'Location', 'NorthWest')
        grid on
        filename = fullfile(FigSubFolder, ['PDF_H', num2str(h), '_', num2str(year(Time(jt))), 'M', num2str(month(Time(jt))), '.pdf']);
        printpdf(f, filename);
        clear('f', 'filename');
        
        % Figure 9: Conditional Quantiles and the Skewed t-Distribution
        f = figure;
        plot(QQ, ResMatch.QST(jt + h, :),...
             QQ, ResMatchIPonly.QST(jt + h, :), '--',...
             QQ, YQ(jt + h, :), '-*');
        xlabel('\tau')
        ylabel('IPI growth')
        % Dynamic y-axis limits based on data range
        setDynamicYLim([ResMatch.QST(jt + h, :), ResMatchIPonly.QST(jt + h, :), YQ(jt + h, :)])
        grid on
        legend('IP and NOPI Change', 'IP only', 'Raw', 'Location', 'NorthWest')
        grid on
        filename = fullfile(FigSubFolder, ['InverseCDF_H', num2str(h), '_', num2str(year(Time(jt))), 'M', num2str(month(Time(jt))), '.pdf']);
        printpdf(f, filename);
        clear('f', 'filename')
    end

    %% Figure 9: Growth Entropy and Expected Shortfall over Time
    % (a)/(b) Entropy
    f = figure;
    hold on
    plot(Time, ResMatch.LeftEntropyST, '-');
    plot(Time, ResMatch.RightEntropyST, '--');
    hold off
    legend('Downside', 'Upside')
    ylabel('Relative Entropy')
    datetick('x', 'yyyy')
    xlim([Time(1), Time(end)])
    % Dynamic y-axis limits based on data range
    setDynamicYLim([ResMatch.LeftEntropyST; ResMatch.RightEntropyST])
    box on
    filename = fullfile(FigSubFolder, ['Entropy_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')

    % (c)/(d) Expected Shortfall and Longrise
    f = figure;
    hold on
    plot(Time, ResMatch.EsfST, '-')
    plot(Time, ResMatch.EljST, '--')
    hold off
    legend('Shortfall', 'Longrise')
    datetick('x', 'yyyy')
    xlim([Time(1), Time(end)])
    % Dynamic y-axis limits based on data range
    setDynamicYLim([ResMatch.EsfST; ResMatch.EljST])
    box on
    filename = fullfile(FigSubFolder, ['ExpectedShortfall_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')
    
    %% Figure 13: Mean, Q95-Q05 Range, and Entropy
    % (a)/(b) Mean and Q95 - Q05 range
    f=figure;
    scatter(ResMatch.MeanST, ResMatch.RangeST, 75, [20, 91, 142] / 255)
    box on;
    ylabel('Q95 - Q05 range')
    xlabel('Mean')
    % Dynamic axis limits based on data range with 10% padding
    setDynamicScatterLim(ResMatch.MeanST, ResMatch.RangeST)
    filename = fullfile(FigSubFolder, ['MEANvRANGE_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')

    % (c)/(d) Mean and Entropy
    f = figure;
    scatter(ResMatch.MeanST, ResMatch.LeftEntropyST, 75, [20, 91, 142] / 255)
    box on;
    ylabel('Downside Entropy')
    xlabel('Mean')
    % Dynamic axis limits based on data range with 10% padding
    setDynamicScatterLim(ResMatch.MeanST, ResMatch.LeftEntropyST)
    filename = fullfile(FigSubFolder, ['MEANvENT_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')

    %% Figure 14: Median, Interquartile Range, and 5 Percent Quantile
    % (a)/(b) Cross-Correlogram Mean and Q95 - Q05 range
    nLags = 24;
    % crosscorr returns NaN for every lag if any value is NaN (e.g. the
    % NGPI/NOPI burn-in), so use the rows where both series are finite
    [xA, xB] = finiteSpan(ResMatch.MeanST((h + 1):end), ResMatch.RangeST((h + 1):end));
    [XFC, Lags, Bounds] = crosscorr(xA, xB, 'NumLags', nLags);
    % Determine significant/insignificant correlations
    ix = ((-nLags):nLags) + nLags + 1;
    ix_sig = ix((XFC >= Bounds(1)) | (XFC <= Bounds(2))); % Correlations outside of significance bounds
    ix_ins = ix((Bounds(1) > XFC) & (Bounds(2) < XFC));
    
    f = figure;
    hold on
    stem(Lags(ix_sig), XFC(ix_sig), 'filled', 'Color', [20, 91, 142] / 255, 'LineWidth', 2, 'MarkerSize', 10)
    stem(Lags(ix_ins), XFC(ix_ins), 'Color',[20,91,142]/255, 'LineWidth',2, 'MarkerSize',10)
    hold off
    box on
    xlim([-nLags, nLags])
    xticks(-nLags:4:nLags)
    % Dynamic y-axis limits based on data range
    setDynamicYLim(XFC)
    xlabel('Q95 - Q05 Range Lag')
    filename = fullfile(FigSubFolder, ['MeanStdxcorr_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')

    % (c)/(d) Cross-Correlogram Mean and Entropy
    nLags=24;
    % crosscorr returns NaN for every lag if any value is NaN (e.g. the
    % NGPI/NOPI burn-in), so use the rows where both series are finite
    [xA, xB] = finiteSpan(ResMatch.MeanST((h + 1):end), ResMatch.LeftEntropyST((h + 1):end));
    [XFC, Lags, Bounds] = crosscorr(xA, xB, 'NumLags', nLags);
    % Determine significant/insignificant correlations
    ix = ((-nLags):nLags) + nLags + 1;
    ix_sig = ix((XFC >= Bounds(1)) | (XFC <= Bounds(2)));
    ix_ins = ix((Bounds(1) > XFC) & (Bounds(2) < XFC));
    
    f = figure;
    hold on
    stem(Lags(ix_sig), XFC(ix_sig), 'filled', 'Color', [20, 91, 142] / 255, 'LineWidth', 2, 'MarkerSize', 10)
    stem(Lags(ix_ins), XFC(ix_ins), 'Color', [20, 91, 142] / 255, 'LineWidth', 2, 'MarkerSize', 10)
    hold off
    box on
    xlim([-nLags, nLags])
    xticks(-nLags:4:nLags)
    % Dynamic y-axis limits based on data range
    setDynamicYLim(XFC)
    xlabel('Entropy Lag')
    filename = fullfile(FigSubFolder, ['MeanEntrxcorr_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')

    clear('YQ', 'YQIPonly', 'YQunc');
    fprintf('Cleared large variables for horizon h = %d\n', h);
end
    
set(0, 'DefaultFigureVisible', 'on');
fprintf('\nFigure display re-enabled\n');
fprintf('Analysis complete with full statistical precision maintained!\n');


%% ENERGY %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Folder to store figures
FigSubFolder = ['FigMainResults_NOPI_Energy', specTag];   % was shared with MainIPGas.m
if ~exist(FigSubFolder,'dir')
    mkdir(FigSubFolder);
end

% Should saved density matching results be loaded?
% Or should density matching be reperformed?
loadSavedResults = true;

% Load data and fix forecast settings
% Energy-sector IP (previously the aggregate file was loaded here by mistake)
load('DataIP_GaR_MIG_-_energy_(except_section_E).mat', 'X', 'Time', 'Mnem')
% Use 2004-2023 subsample
jtFirst = find(year(Time) == 2004 & month(Time) ==  1);
jtLast  = find(year(Time) == 2023 & month(Time) == 12);
Time = Time(jtFirst:jtLast);
X = X(jtFirst:jtLast, :);
clear('jtFirst', 'jtLast')
assert(isequal(Time(:), TimeNOPI(:)), 'NOPI and IP dates do not match: align by date.');
[T, n] = size(X);

% Construct average growth rates
y = X(:, strcmp(Mnem, 'Diff_IP'));
for h = 1:12
    %Yh(:, h) = y;
    Yh(:, h) = filter(ones(1, h) / h, 1, y);
    Yh(1:(h - 1), h) = NaN;
end

% Dynamic axis limits for various plots (these are horizon-dependent)
% Calculate limits based on actual data range with padding
ylimsPredictedDistribution = zeros(12, 2);
for h = 1:12
    % Get the data for this horizon (remove NaN values)
    yh_data = Yh(:, h);
    yh_data = yh_data(~isnan(yh_data));
    
    if ~isempty(yh_data)
        y_min = min(yh_data);
        y_max = max(yh_data);
        y_range = y_max - y_min;
        y_padding = 0.15 * y_range; % 15% padding for better visualization
        ylimsPredictedDistribution(h, :) = [y_min - y_padding, y_max + y_padding];
    else
        % Fallback to reasonable defaults if no data
        ylimsPredictedDistribution(h, :) = [-25, 25];
    end
end

%% Main results
% Estimate quantile regressions (for all quantiles and forecast horizons)
% (this section previously regressed on Diff_GP, which is not defined in this script)
covD = [];
if useCovidDummy, covD = covidDummy(Time); end
CISSx = [];
if useCISS, CISSx = loadCISS(Time, 'EA'); end
ResMain    = QRboot([NOPI, CISSx], y, H, 1, QQ, 0, 4, 'target_dummy', covD);
ResIPonly  = QRboot(CISSx, y, H, 1, QQ, 0, 4, 'target_dummy', covD);
ResUnc     = QRboot([], y, H, 0, QQ, 0, 4, 'target_dummy', covD);


%% Loop over forecast horizons
for h = H
    % Get quantiles of predictive distribution
    YQunc     = ResUnc.YQ(end, :, h);
    YQ        = ResMain.YQ(:, :, h);
    Y2        = ResMain.Y2(:, h);
    YQIPonly = ResIPonly.YQ(:, :, h);
    QQ        = ResMain.QQ;
    
    %% Figure 5: Predicted Distributions
    filename = fullfile(FigSubFolder, ['IP_M', num2str(h), '_TS.pdf']);
    %if h == 1
    legendLocation = 'NorthWest';
    %elseif h == 3
    %    legendLocation = 'SouthEast';
    %end
    PlotPredictiveTS(YQ, QQ, Time, Yh(:, h),...
                     'ylims', ylimsPredictedDistribution(h, :),...
                     'filename', filename,...
                     'legendLocation', legendLocation);
    clear('filename', 'legendLocation')
    
    %% Figure 6: Median, Interquartile Range, and 5 Percent Quantile
    % (a)/(b) Median and Interquartile Range
    f = figure;
    scatter(YQ(:, jq75) - YQ(:, jq25), YQ(:, jq50), 75, [20, 91, 142] / 255)
    % Dynamic axis limits based on data range with 10% padding
    setDynamicScatterLim(YQ(:, jq75) - YQ(:, jq25), YQ(:, jq50))
    box on;
    xlabel('Interquartile range')
    ylabel('Median')
    filename = fullfile(FigSubFolder, ['IQRvM_M', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')
    
    % (c)/(d) Q5 and Interquartile Range
    f = figure;
    scatter(YQ(:, jq75) - YQ(:, jq25), YQ(:, jq05), 75, [20, 91, 142] / 255)
    box on;
    xlabel('Interquartile range')
    ylabel('5th quantile')
    % Dynamic axis limits based on data range with 10% padding
    setDynamicScatterLim(YQ(:, jq75) - YQ(:, jq25), YQ(:, jq05))
    filename = fullfile(FigSubFolder, ['IQRvQ5_M', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')

    %% Fit skewed-t densities to estimated quantiles OR load saved results
    if loadSavedResults && exist(['ResMatch_NOPI_ENERGY', specTag, '_H', num2str(h), '.mat'], 'file')
        filename = ['ResMatch_NOPI_ENERGY', specTag, '_H', num2str(h), '.mat'];   % unique per spec/dataset/horizon
        disp(['Loading saved density matching results from file ', filename])
        load(filename)
        if ~isfield(ResMatch, 'KelleyST')
            error('%s was saved before the quantile-based measures were added: set loadSavedResults = false and rerun.', filename);
        end
        clear('filename')
    else
        disp('Matching densities for quantile regression using IPI and NOPI Change.')
        % Use improved fitting with expanded bounds and better optimization
        ResMatch = Step2match_improved(YQ, YQunc, QQ, ...
            'Qmatch', QQ, ...
            'YY_range', [-30, 30], ...
            'delta', 0.02, ...
            'use_improved_interpolation', true, ...
            'display_progress', true);
        disp('Matching densities for quantile regression using IPI only.')
        ResMatchIPonly = Step2match_improved(YQIPonly, YQunc, QQ, ...
            'Qmatch', QQ, ...
            'YY_range', [-30, 30], ...
            'delta', 0.02, ...
            'use_improved_interpolation', true, ...
            'display_progress', true);

        % Save results to .mat file
        filename = ['ResMatch_NOPI_ENERGY', specTag, '_H', num2str(h), '.mat'];   % unique per spec/dataset/horizon
        disp(['Saving results to file ', filename])
        save(filename, 'ResMatch', 'ResMatchIPonly')
        clear('filename')
    end
    
    %% Figure 1: 3D density plot
    f = figure;
    Time = datenum(Time);
    disp('Checking variable types:')
    disp(['Time: ', class(Time)])
    disp(['ResMatch.YY: ', class(ResMatch.YY)])
    disp(['ResMatch.PST: ', class(ResMatch.PST)])

   if iscell(ResMatch.YY)
       ResMatch.YY = cell2mat(ResMatch.YY);
   end
   if iscell(ResMatch.PST)
       ResMatch.PST = cell2mat(ResMatch.PST);
   end
   ResMatch.YY(isnan(ResMatch.YY) | isinf(ResMatch.YY)) = 0;
   ResMatch.PST(isnan(ResMatch.PST) | isinf(ResMatch.PST)) = 0;

    meshc(Time, ResMatch.YY', ResMatch.PST')
    datetick('x', 'yyyy')
    view(85, 50)
    % Dynamic axis limits based on data range
    set(gca, 'XLim', [Time(1), Time(end)])
    setDynamicYLim(ResMatch.YY)
    xlabel('Time')
    filename = fullfile(FigSubFolder, ['Dens3D_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')
    
    %% Figure A.1: Location and Scale Parameters over Time
    % (a)/(b) Location
    f = figure;
    plot(Time, ResMatch.STpar(:, 1))
    ylabel('Location')
    datetick('x', 'yyyy')
    xlim([Time(1), Time(end)])
    % Dynamic y-axis limits based on data range with 10% padding
    setDynamicYLim(ResMatch.STpar(:, 1))
    filename = fullfile(FigSubFolder, ['Location_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')
    
    % (b)/(c) Scale
    f = figure;
    plot(Time, ResMatch.STpar(:, 2))
    ylabel('Scale')
    datetick('x', 'yyyy')
    xlim([Time(1), Time(end)])
    % Dynamic y-axis limits based on data range with 10% padding
    setDynamicYLim(ResMatch.STpar(:, 2))
    filename = fullfile(FigSubFolder, ['Scale_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename');
    
    %% Figure A.2: Shape and Degrees of Freedom over Time
    % (a)/(b) Shape
    f = figure;
    plot(Time, ResMatch.STpar(:, 3))
    ylabel('Shape')
    datetick('x', 'yyyy')
    xlim([Time(1), Time(end)])
    % Dynamic y-axis limits based on data range with 10% padding
    setDynamicYLim(ResMatch.STpar(:, 3))
    filename = fullfile(FigSubFolder, ['Shape_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')
    
    % (c)/(d) Degrees of Freedom
    f = figure;
    plot(Time, ResMatch.STpar(:, 4))
    ylabel('Degrees of Freedom')
    datetick('x', 'yyyy')
    xlim([Time(1), Time(end)])
    % Dynamic y-axis limits based on data range with 10% padding
    setDynamicYLim(ResMatch.STpar(:, 4))
    filename = fullfile(FigSubFolder, ['DF_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')
    
    %% Figure A.3: Mean and Q95-Q05 range over Time
    % (the variance does not exist for df <= 2, which most fits select)
    % (a)/(b) Mean
    f = figure;
    plot(Time, ResMatch.MeanST)
    ylabel('Mean')
    datetick('x', 'yyyy')
    xlim([Time(1), Time(end)])
    % Dynamic y-axis limits based on data range with 10% padding
    setDynamicYLim(ResMatch.MeanST)
    filename = fullfile(FigSubFolder, ['Mean_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')
    
    % (c)/(d) Q95 - Q05 range (dispersion)
    f = figure;
    plot(Time, ResMatch.RangeST)
    ylabel('Q95 - Q05 range')
    datetick('x', 'yyyy')
    xlim([Time(1), Time(end)])
    % Dynamic y-axis limits based on data range with 10% padding
    setDynamicYLim(ResMatch.RangeST)
    filename = fullfile(FigSubFolder, ['Range_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')
    
    %% Figure A.4: Kelley Skewness and Tail Weight over Time (quantile-based;
    % moment skewness/kurtosis do not exist for df <= 3 / df <= 4)
    % (a)/(b) Kelley skewness (Q95 + Q05 - 2*Q50)/(Q95 - Q05)
    f = figure;
    plot(Time, ResMatch.KelleyST)
    ylabel('Kelley skewness')
    datetick('x', 'yyyy')
    xlim([Time(1), Time(end)])
    % Dynamic y-axis limits based on data range with 10% padding
    setDynamicYLim(ResMatch.KelleyST)
    hline = refline(0, 0);
    hline.Color = ones(1,3) * 0.25;
    hline.LineWidth = 0.5;
    uistack(hline, 'bottom')
    filename = fullfile(FigSubFolder, ['KelleySkewness_H', num2str(h),'.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')
    
    % (c)/(d) Tail weight (Q95 - Q05)/(Q75 - Q25); 2.44 for a normal
    f = figure;
    plot(Time, ResMatch.TailWeightST)
    ylabel('Tail weight (Q95-Q05)/(Q75-Q25)')
    datetick('x', 'yyyy')
    xlim([Time(1), Time(end)])
    % Dynamic y-axis limits based on data range with 10% padding
    setDynamicYLim(ResMatch.TailWeightST)
    hline = refline(0, 2*norminv(0.95)/(2*norminv(0.75)));   % normal = 2.44
    hline.Color = ones(1, 3) * 0.25;
    hline.LineWidth = 0.5;
    uistack(hline, 'bottom')
    filename = fullfile(FigSubFolder, ['TailWeight_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')
    
    % Plot densities for specific dates (Figures 7 and 8)
    for jt = JT'
        % Figure 8: Probability Densities
        f = figure;
        plot(ResMatch.YY, ResMatch.PST(jt + h, :),...
             ResMatch.YY, ResMatchIPonly.PST(jt + h, :), '--');
        % Dynamic axis limits based on data range
        setDynamicAxisLim(ResMatch.YY, [ResMatch.PST(jt + h, :), ResMatchIPonly.PST(jt + h, :)])
        ylabel('PDF')
        legend('IP and NOPI Change', 'IP only', 'Location', 'NorthWest')
        grid on
        filename = fullfile(FigSubFolder, ['PDF_H', num2str(h), '_', num2str(year(Time(jt))), 'M', num2str(month(Time(jt))), '.pdf']);
        printpdf(f, filename);
        clear('f', 'filename');
        
        % Figure 9: Conditional Quantiles and the Skewed t-Distribution
        f = figure;
        plot(QQ, ResMatch.QST(jt + h, :),...
             QQ, ResMatchIPonly.QST(jt + h, :), '--',...
             QQ, YQ(jt + h, :), '-*');
        xlabel('\tau')
        ylabel('IPI growth')
        % Dynamic y-axis limits based on data range
        setDynamicYLim([ResMatch.QST(jt + h, :), ResMatchIPonly.QST(jt + h, :), YQ(jt + h, :)])
        grid on
        legend('IP and NOPI Change', 'IP only', 'Raw', 'Location', 'NorthWest')
        grid on
        filename = fullfile(FigSubFolder, ['InverseCDF_H', num2str(h), '_', num2str(year(Time(jt))), 'M', num2str(month(Time(jt))), '.pdf']);
        printpdf(f, filename);
        clear('f', 'filename')
    end

    %% Figure 9: Growth Entropy and Expected Shortfall over Time
    % (a)/(b) Entropy
    f = figure;
    hold on
    plot(Time, ResMatch.LeftEntropyST, '-');
    plot(Time, ResMatch.RightEntropyST, '--');
    hold off
    legend('Downside', 'Upside')
    ylabel('Relative Entropy')
    datetick('x', 'yyyy')
    xlim([Time(1), Time(end)])
    % Dynamic y-axis limits based on data range
    setDynamicYLim([ResMatch.LeftEntropyST; ResMatch.RightEntropyST])
    box on
    filename = fullfile(FigSubFolder, ['Entropy_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')

    % (c)/(d) Expected Shortfall and Longrise
    f = figure;
    hold on
    plot(Time, ResMatch.EsfST, '-')
    plot(Time, ResMatch.EljST, '--')
    hold off
    legend('Shortfall', 'Longrise')
    datetick('x', 'yyyy')
    xlim([Time(1), Time(end)])
    % Dynamic y-axis limits based on data range
    setDynamicYLim([ResMatch.EsfST; ResMatch.EljST])
    box on
    filename = fullfile(FigSubFolder, ['ExpectedShortfall_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')
    
    %% Figure 13: Mean, Q95-Q05 Range, and Entropy
    % (a)/(b) Mean and Q95 - Q05 range
    f=figure;
    scatter(ResMatch.MeanST, ResMatch.RangeST, 75, [20, 91, 142] / 255)
    box on;
    ylabel('Q95 - Q05 range')
    xlabel('Mean')
    % Dynamic axis limits based on data range with 10% padding
    setDynamicScatterLim(ResMatch.MeanST, ResMatch.RangeST)
    filename = fullfile(FigSubFolder, ['MEANvRANGE_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')

    % (c)/(d) Mean and Entropy
    f = figure;
    scatter(ResMatch.MeanST, ResMatch.LeftEntropyST, 75, [20, 91, 142] / 255)
    box on;
    ylabel('Downside Entropy')
    xlabel('Mean')
    % Dynamic axis limits based on data range with 10% padding
    setDynamicScatterLim(ResMatch.MeanST, ResMatch.LeftEntropyST)
    filename = fullfile(FigSubFolder, ['MEANvENT_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')

    %% Figure 14: Median, Interquartile Range, and 5 Percent Quantile
    % (a)/(b) Cross-Correlogram Mean and Q95 - Q05 range
    nLags = 24;
    % crosscorr returns NaN for every lag if any value is NaN (e.g. the
    % NGPI/NOPI burn-in), so use the rows where both series are finite
    [xA, xB] = finiteSpan(ResMatch.MeanST((h + 1):end), ResMatch.RangeST((h + 1):end));
    [XFC, Lags, Bounds] = crosscorr(xA, xB, 'NumLags', nLags);
    % Determine significant/insignificant correlations
    ix = ((-nLags):nLags) + nLags + 1;
    ix_sig = ix((XFC >= Bounds(1)) | (XFC <= Bounds(2))); % Correlations outside of significance bounds
    ix_ins = ix((Bounds(1) > XFC) & (Bounds(2) < XFC));
    
    f = figure;
    hold on
    stem(Lags(ix_sig), XFC(ix_sig), 'filled', 'Color', [20, 91, 142] / 255, 'LineWidth', 2, 'MarkerSize', 10)
    stem(Lags(ix_ins), XFC(ix_ins), 'Color',[20,91,142]/255, 'LineWidth',2, 'MarkerSize',10)
    hold off
    box on
    xlim([-nLags, nLags])
    xticks(-nLags:4:nLags)
    % Dynamic y-axis limits based on data range
    setDynamicYLim(XFC)
    xlabel('Q95 - Q05 Range Lag')
    filename = fullfile(FigSubFolder, ['MeanStdxcorr_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')

    % (c)/(d) Cross-Correlogram Mean and Entropy
    nLags=24;
    % crosscorr returns NaN for every lag if any value is NaN (e.g. the
    % NGPI/NOPI burn-in), so use the rows where both series are finite
    [xA, xB] = finiteSpan(ResMatch.MeanST((h + 1):end), ResMatch.LeftEntropyST((h + 1):end));
    [XFC, Lags, Bounds] = crosscorr(xA, xB, 'NumLags', nLags);
    % Determine significant/insignificant correlations
    ix = ((-nLags):nLags) + nLags + 1;
    ix_sig = ix((XFC >= Bounds(1)) | (XFC <= Bounds(2)));
    ix_ins = ix((Bounds(1) > XFC) & (Bounds(2) < XFC));
    
    f = figure;
    hold on
    stem(Lags(ix_sig), XFC(ix_sig), 'filled', 'Color', [20, 91, 142] / 255, 'LineWidth', 2, 'MarkerSize', 10)
    stem(Lags(ix_ins), XFC(ix_ins), 'Color', [20, 91, 142] / 255, 'LineWidth', 2, 'MarkerSize', 10)
    hold off
    box on
    xlim([-nLags, nLags])
    xticks(-nLags:4:nLags)
    % Dynamic y-axis limits based on data range
    setDynamicYLim(XFC)
    xlabel('Entropy Lag')
    filename = fullfile(FigSubFolder, ['MeanEntrxcorr_H', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')

    clear('YQ', 'YQIPonly', 'YQunc');
    fprintf('Cleared large variables for horizon h = %d\n', h);
end
    
set(0, 'DefaultFigureVisible', 'on');
fprintf('\nFigure display re-enabled\n');
fprintf('Analysis complete with full statistical precision maintained!\n');
