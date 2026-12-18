%% Out-of-sample forecasting exercise using Brent Prices
% This script estimates the models presented in the paper in psuedo
% real-time, and compares out-of-sample forecasting performance using
% Brent prices instead of gas prices. It produces the charts presented
% in the following figures:
% - Figure 10. Out-of-Sample Predictions.
% - Figure 11. Out-of-Sample Accuracy.
% 
% This script now runs for multiple horizons automatically.
% 
% This script requires MATLAB's Optimization Toolbox.
% 
% From the replication files for:
% Tobias Adrian, Nina Boyarchenko, and Domenico Giannone (2018):
% "Vulnerable Growth," American Economic Review.
%% Clear workspace; 
clear
close all
clc

%% Set forecast horizons (run for multiple horizons automatically)
H = [1, 3, 6, 12];  % Horizons to forecast (# of months ahead)

%% Set file paths and graphics/estimation settings
addpath('azzalini')
addpath('Tatevik')

set(0, 'defaultAxesFontName', 'Times');
set(0, 'DefaultAxesFontSize',15)
set(0, 'defaultAxesLineStyleOrder', '-|--|:', 'defaultLineLineWidth', 1.5)
setappdata(0, 'defaultAxesXTickFontSize', 1)
setappdata(0, 'defaultAxesYTickFontSize', 1)

% Folder to store figures
FigSubFolder = 'FigOOS_Brent';
if ~exist(FigSubFolder,'dir')
    mkdir(FigSubFolder);
end

% Should saved recursive estimation results and out-of-sample forecasts be
% loaded?
% Or should estimation and out-of-sample forecasting be reperformed?
loadSavedResults = false;   % regenerate: the Brent data loading below was fixed

%% Load data and fix forecast settings
% Load IP data
load('DataIP_GaR.mat', 'X', 'Time', 'Mnem')
% Use 2004-2023 subsample
jtFirst = find(year(Time) == 2004 & month(Time) ==  1);
jtLast  = find(year(Time) == 2023 & month(Time) == 12);
Time = Time(jtFirst:jtLast);
X = X(jtFirst:jtLast, :);
clear('jtFirst', 'jtLast')
[T, n] = size(X);

% Load Brent price data
% DataOIL.mat (ReadData_OIL.m) stores the variables as X, Time, Mnem; the
% previous call asked for X_OIL, Time_OIL, Mnem_OIL, which do not exist.
OIL = load('DataOIL.mat', 'X', 'Time', 'Mnem');
X_OIL = OIL.X; Time_OIL = OIL.Time; Mnem_OIL = OIL.Mnem;
clear('OIL')
% Align Brent price data with IP data by date (always, not only when the
% lengths differ)
[~, idx_IP, idx_OIL] = intersect(Time, Time_OIL);
if length(idx_IP) < length(Time)
    warning('Some time periods in IP data do not have matching Brent price data. Using intersection only.');
end
Time = Time(idx_IP);
X = X(idx_IP, :);
X_OIL = X_OIL(idx_OIL, :);
[T, n] = size(X);

% Forecast settings
QQ = 0.05:0.05:0.95;   % Quantiles to estimate in quantile regressions
deltaYY = 0.1;         % Step size and grid to use for computing CDFs/PDFs
YY = (-30):deltaYY:30;   % was -20:20, which cut off April 2020 (-22.6%) in densities/entropy
% Rolling window settings
windowSize = 180;      % 15 years = 180 months for rolling window
% Index of start date for out-of-sample forecasting
jtFirstOOS = find(year(Time) == 2020 & month(Time) == 1); 
% Indices for selected quantiles
[~, jq05] = min(abs(QQ - 0.05));
[~, jq25] = min(abs(QQ - 0.25));
[~, jq50] = min(abs(QQ - 0.50));
[~, jq75] = min(abs(QQ - 0.75));
[~, jq95] = min(abs(QQ - 0.95));

% Construct matrices of regressors
y = X(:, strcmp(Mnem, 'Diff_IP'));

% Extract Brent prices in first differences
Diff_BP = X_OIL(:, strcmp(Mnem_OIL, 'Diff_BP'));

% Create 12-month lagged Diff_BP (Diff_BP at t-12)
% Diff_BP_lag12(t) = Diff_BP(t-12) for t >= 13
Diff_BP_lag12 = NaN(size(Diff_BP));
Diff_BP_lag12(13:end) = Diff_BP(1:end-12);  % Diff_BP_lag12(t) = Diff_BP(t-12) for t >= 13

% Fill missing values with linear interpolation
nan_idx = isnan(Diff_BP_lag12);
if any(nan_idx)
    % Find valid (non-NaN) indices
    valid_idx = find(~nan_idx);
    valid_values = Diff_BP_lag12(valid_idx);
    
    % Create indices for interpolation (all positions)
    all_idx = (1:length(Diff_BP_lag12))';
    
    % Use linear interpolation to fill missing values
    Diff_BP_lag12(nan_idx) = interp1(valid_idx, valid_values, all_idx(nan_idx), 'linear', 'extrap');
    
    % If extrapolation fails (e.g., at the beginning), use nearest neighbor
    remaining_nan = isnan(Diff_BP_lag12);
    if any(remaining_nan)
        Diff_BP_lag12(remaining_nan) = interp1(valid_idx, valid_values, all_idx(remaining_nan), 'nearest', 'extrap');
    end
end

% Construct regressor matrices using Diff_BP_lag12 (12-month lagged, interpolated)
% Z contains: [Intercept, Diff_BP_lag12, IP_growth]
% This will be used in quantile regressions: y(t+h) ~ f(Intercept, Diff_BP_lag12(t), IP_growth(t))
Z = [ones(size(y)), Diff_BP_lag12, y];
ZIPonly = [ones(size(y)), y];  % Comparison model: IP only (no Brent prices)

%% Loop over horizons
for h_idx = 1:length(H)
    h = H(h_idx);
    fprintf('\n========================================\n');
    fprintf('Processing Horizon h = %d\n', h);
    fprintf('========================================\n');
    
    % Construct average growth rate for this horizon
    yh = filter(ones(h, 1) / h, 1, y);
    yh(1:(h - 1)) = NaN;

    %% In-sample and out-of-sample estimation/forecasting OR load saved results
    if loadSavedResults
        filename = ['ResOOS_H_Brent', num2str(h), '.mat'];
        if exist(filename, 'file')
            disp(['Loading saved estimation and forecasting results from file ', filename])
            load(filename)
            clear('filename')
        else
            disp(['Saved results file ', filename, ' not found. Running estimation...'])
            loadSavedResults = false;
        end
    end
    
    if ~loadSavedResults
        %% Initialize matrices to store forecasts
    % Raw quantiles
    YQ_NaNs = NaN(length(Time),length(QQ));
    YQ_IS         = YQ_NaNs;
    YQ_OOS        = YQ_NaNs;
    YQIPonly_IS  = YQ_NaNs;
    YQIPonly_OOS = YQ_NaNs;
    YQunc_IS      = YQ_NaNs;
    YQunc_OOS     = YQ_NaNs;
    clear('YQ_NaNs')
    
    % PDFs (evaluated over grid)
    P_NaNs         = NaN(length(Time),length(YY));
    PST_IS         = P_NaNs;
    PST_OOS        = P_NaNs;
    PSTIPonly_IS  = P_NaNs;
    PSTIPonly_OOS = P_NaNs;
    PSTunc_IS      = P_NaNs;
    PSTunc_OOS     = P_NaNs;
    clear('P_NaNs')
    
    % Smoothed quantiles
    Q_NaNs = NaN(length(Time),length(QQ));
    QST_IS         = Q_NaNs;
    QST_OOS        = Q_NaNs;
    QSTIPonly_IS  = Q_NaNs;
    QSTIPonly_OOS = Q_NaNs;
    QSTunc_IS      = Q_NaNs;
    QSTunc_OOS     = Q_NaNs;
    clear('QST_NaNs')
    
    % CDFs (evaluated over grid)
    C_NaNs = NaN(length(Time),length(YY));
    CST_IS          = C_NaNs;
    CST_OOS         = C_NaNs;
    CSTIPonly_IS   = C_NaNs;
    CSTIPonly_OOS  = C_NaNs;
    CSTunc_IS       = C_NaNs;
    CSTunc_OOS      = C_NaNs;
    clear('C_NaNs')
    
    % Skewed t-distribution parameters
    STpar_NaNs = NaN(length(Time),4);
    STpar_IS         = STpar_NaNs;
    STpar_OOS        = STpar_NaNs;
    STparIPonly_IS  = STpar_NaNs;
    STparIPonly_OOS = STpar_NaNs;
    STparunc_IS      = STpar_NaNs;
    STparunc_OOS     = STpar_NaNs;
    clear('STpar_NaNs')
    
    % Predictive scores
    Score_NaNs = NaN(length(Time),1);
    ScoreST_IS         = Score_NaNs;
    ScoreST_OOS        = Score_NaNs;
    ScoreSTIPonly_IS  = Score_NaNs;
    ScoreSTIPonly_OOS = Score_NaNs;
    ScoreSTunc_IS      = Score_NaNs;
    ScoreSTunc_OOS     = Score_NaNs;
    clear('Score_NaNs')
    
    % Probability integral transforms
    Pit_NaNs = NaN(length(Time),1);
    PitST_IS         = Pit_NaNs;
    PitST_OOS        = Pit_NaNs;
    PitSTIPonly_IS  = Pit_NaNs;
    PitSTIPonly_OOS = Pit_NaNs;
    PitSTunc_IS      = Pit_NaNs;
    PitSTunc_OOS     = Pit_NaNs;
    clear('Pit_NaNs')
    
    % Left entropy
    Entropy_NaNs = NaN(length(Time),1);
    LeftEntropy_IS  = Entropy_NaNs;
    LeftEntropy_OOS = Entropy_NaNs;
    clear('Entropy_NaNs')
    
    %% In-sample estimation of conditional quantiles (using rolling window)
    for jt = (h + 1):length(Time)
        % Determine rolling window start: use last windowSize months, but ensure at least h+1 observations
        window_start = max(1, jt - windowSize - h + 1);
        window_end = jt - h;
        
        if window_end >= window_start && window_end > 0
            for jq = 1:length(QQ)
                % Quantile regression with Brent prices (12-month lag) and IP, using rolling window
                b = rq(Z(window_start:window_end, :), yh((window_start + h):jt), QQ(jq));
                YQ_IS(jt, jq) = Z(jt - h, :) * b;
                % Quantile regression with IP only, using rolling window
                bIPonly = rq(ZIPonly(window_start:window_end, :), yh((window_start + h):jt), QQ(jq));
                YQIPonly_IS(jt, jq) = ZIPonly(jt - h, :) * bIPonly;
                % Unconditional quantiles (quantile regression on constant), using rolling window
                bunc = rq(ones(size(yh((window_start + h):jt))), yh((window_start + h):jt), QQ(jq));
                YQunc_IS(jt, jq) = bunc;
            end
        end
    end
    
    %% Fit skewed-t distribution for in-sample unconditional quantiles
    qqTarg = YQunc_IS(end, :);
    [lc, sc, sh, df] = QuantilesInterpolation_improved(qqTarg, QQ);
    PSTunc_IS((h + 1):end, :)     = repmat(dskt(YY, lc, sc, sh, df), length(Time) - h, 1);
    QSTunc_IS((h + 1):end, :)     = repmat(qskt(QQ, lc, sc, sh, df), length(Time) - h, 1);
    CSTunc_IS((h + 1):end, :)     = repmat(pskt(YY, lc, sc, sh, df), length(Time) - h, 1);
    STparunc_IS((h + 1):end, :)   = repmat([lc, sc, sh, df], length(Time)-h, 1);
    ScoreSTunc_IS((h + 1):end, :) = dskt(yh((h + 1):end), lc, sc, sh, df);
    PitSTunc_IS((h + 1):end, :)   = pskt(yh((h + 1):end), lc, sc, sh, df);
    
    %% Fit t-densities for in-sample and out-of-sample estimation
    % With rolling window, compute scores for all periods with sufficient data
    % Minimum required: windowSize + h months of data
    jtMinForScoring = windowSize + h;
    
    for jt = 1:(length(Time) - h)
        % Check if we have enough data for rolling window scoring
        hasEnoughData = (jt >= jtMinForScoring);
        isOOSPeriod = (jt >= jtFirstOOS);
        
        if (month(Time(jt)) == 1) && hasEnoughData
            if isOOSPeriod
                disp(['Computing in-sample and out-of-sample predictive densities in ', num2str(year(Time(jt)))])
            else
                disp(['Computing rolling window predictive densities in ', num2str(year(Time(jt)))])
            end
        end

        yhRealized = yh(jt + h, :); % realized value for average IP growth
        
        % Fit skewed-t density for quantile regression with Brent prices (12-month lag) and IP, in-sample
        qqTarg = YQ_IS(jt + h,:);
        [lc,sc,sh,df] = QuantilesInterpolation_improved(qqTarg, QQ);
        PST_IS(jt + h, :)     = dskt(YY, lc, sc, sh, df);
        QST_IS(jt + h, :)     = qskt(QQ, lc, sc, sh, df);
        CST_IS(jt + h, :)     = pskt(YY, lc, sc, sh, df);
        STpar_IS(jt + h, :)   = [lc, sc, sh, df];
        ScoreST_IS(jt + h, :) = dskt(yhRealized, lc, sc, sh, df);
        PitST_IS(jt + h, :)   = pskt(yhRealized, lc, sc, sh, df);
        
        Temp = PST_IS(jt + h, :) .* (YY < QST_IS(jt + h, jq50));
        LeftEntropy_IS(jt + h, :) = -sum((log(PSTunc_IS(jt + h, :)) - log(PST_IS(jt + h, :))) .* Temp * deltaYY);
        
        % Fit skewed-t density for quantile regression with IP only, in-sample
        qqTarg_IPonly = YQIPonly_IS(jt+h,:);
        [lc,sc,sh,df] = QuantilesInterpolation_improved(qqTarg_IPonly,QQ);
        PSTIPonly_IS(jt+h,:)     = dskt(YY,lc,sc,sh,df);
        QSTIPonly_IS(jt+h,:)     = qskt(QQ,lc,sc,sh,df);
        CSTIPonly_IS(jt+h,:)     = pskt(YY,lc,sc,sh,df);
        STparIPonly_IS(jt+h,:)   = [lc sc sh df];
        ScoreSTIPonly_IS(jt+h,:) = dskt(yhRealized,lc,sc,sh,df);
        PitSTIPonly_IS(jt+h,:)   = pskt(yhRealized,lc,sc,sh,df);
        
        % With rolling window, compute OOS scores for all periods with sufficient data
        if hasEnoughData
            if month(Time(jt))==1 && isOOSPeriod
                disp(['Now computing the real-time predictive densities in ', num2str(year(Time(jt)))])
            end
            
            % Determine rolling window start: use last windowSize months
            window_start = max(1, jt - windowSize - h + 1);
            window_end = jt - h;
            
            if window_end >= window_start && window_end > 0
                for jq = 1:length(QQ)
                    % Quantile regression with Brent prices (12-month lag) and IP, out-of-sample (rolling window)
                    b = rq(Z(window_start:window_end, :), yh((window_start + h):jt, :), QQ(jq));
                    YQ_OOS(jt + h, jq) = Z(jt, :) * b;
                    % Quantile regression with IP only, out-of-sample (rolling window)
                    bIPonly = rq(ZIPonly(window_start:window_end, :), yh((window_start + h):jt, :), QQ(jq));
                    YQIPonly_OOS(jt + h, jq) = ZIPonly(jt, :) * bIPonly;
                    % Unconditional quantiles, out-of-sample (rolling window)
                    bunc = rq(ones(size(yh((window_start + h):jt))), yh((window_start + h):jt), QQ(jq));
                    YQunc_OOS((jt + h), jq) = bunc;
                end
            end
            
            % Fit skewed-t distribution for quantile regression with Brent prices (12-month lag) and
            % IP, out-of-sample
            qqTarg = YQ_OOS(jt + h, :);
            [lc, sc, sh, df] = QuantilesInterpolation_improved(qqTarg, QQ);
            PST_OOS(jt + h, :)     = dskt(YY, lc, sc, sh, df);
            QST_OOS(jt + h, :)     = qskt(QQ, lc, sc, sh, df);
            CST_OOS(jt + h, :)     = pskt(YY, lc, sc, sh, df);
            STpar_OOS(jt + h, :)   = [lc, sc, sh, df];
            ScoreST_OOS(jt + h, :) = dskt(yhRealized, lc, sc, sh, df);
            PitST_OOS(jt + h, :)   = pskt(yhRealized, lc, sc, sh, df);
            
            % Fit skewed-t distribution for quantile regression with IP only,
            % out-of-sample
            qqTarg = YQIPonly_OOS(jt + h, :);
            [lc, sc, sh, df] = QuantilesInterpolation_improved(qqTarg, QQ);
            PSTIPonly_OOS(jt + h, :)     = dskt(YY, lc, sc, sh, df);
            QSTIPonly_OOS(jt + h, :)     = qskt(QQ, lc, sc, sh, df);
            CSTIPonly_OOS(jt + h, :)     = pskt(YY, lc, sc, sh, df);
            STparIPonly_OOS(jt + h, :)   = [lc, sc, sh, df];
            ScoreSTIPonly_OOS(jt + h, :) = dskt(yhRealized, lc, sc, sh, df);
            PitSTIPonly_OOS(jt + h, :)   = pskt(yhRealized, lc, sc, sh, df);
            
            % Fit skewed t-distribution for unconditional quantiles,
            % out-of-sample
            qqTarg = YQunc_OOS(jt + h, :);
            [lc, sc, sh, df]  = QuantilesInterpolation_improved(qqTarg, QQ);
            PSTunc_OOS(jt + h, :)     = dskt(YY, lc, sc, sh, df);
            QSTunc_OOS(jt + h, :)     = qskt(QQ, lc, sc, sh, df);
            CSTunc_OOS(jt + h, :)     = pskt(YY, lc, sc, sh, df);
            STparunc_OOS(jt + h, :)   = [lc, sc, sh, df];
            ScoreSTunc_OOS(jt + h, :) = dskt(yhRealized, lc, sc, sh, df);
            PitSTunc_OOS(jt + h, :)   = pskt(yhRealized, lc, sc, sh, df);
            
            % Compute entropy for skewed t-distribution from quantile
            % regression with IP and Brent prices (12-month lag), out-of-sample
            Temp = PST_OOS(jt + h, :) .* (YY < QST_OOS(jt + h, jq50));
            LeftEntropy_OOS(jt + h, :) = -sum((log(PSTunc_OOS(jt + h, :)) - log(PST_OOS(jt + h, :))) .* Temp * deltaYY);
        end
    end
    
    % Save results for quick generation of figures
    filename = ['ResOOS_H_Brent', num2str(h), '.mat'];
    disp(['Saving results to file ', filename])
    save(filename,...
        'YQ_IS',      'YQ_OOS',      'YQIPonly_IS',      'YQIPonly_OOS',      'YQunc_IS',      'YQunc_OOS',...
        'PST_IS',     'PST_OOS',     'PSTIPonly_IS',     'PSTIPonly_OOS',     'PSTunc_IS',     'PSTunc_OOS',...
        'QST_IS',     'QST_OOS',     'QSTIPonly_IS',     'QSTIPonly_OOS',     'QSTunc_IS',     'QSTunc_OOS',...
        'CST_IS',     'CST_OOS',     'CSTIPonly_IS',     'CSTIPonly_OOS',     'CSTunc_IS',     'CSTunc_OOS',...
        'STpar_IS',   'STpar_OOS',   'STparIPonly_IS',   'STparIPonly_OOS',   'STparunc_IS',   'STparunc_OOS',...
        'ScoreST_IS', 'ScoreST_OOS', 'ScoreSTIPonly_IS', 'ScoreSTIPonly_OOS', 'ScoreSTunc_IS', 'ScoreSTunc_OOS',...
        'PitST_IS',   'PitST_OOS',   'PitSTIPonly_IS',   'PitSTIPonly_OOS',   'PitSTunc_IS',   'PitSTunc_OOS',...
        'LeftEntropy_IS', 'LeftEntropy_OOS')
        clear('filename')
    end

    %% Figure 10. Out-of-sample Predictions.
    % (a)/(b) Quantiles
    f = figure;
    plot(Time, YQ_OOS(:, [jq05, jq50, jq95]), '-b',...
         Time, YQ_IS(:, [jq05, jq50, jq95]), '-.k');

    xtickformat('yyyy-MM'); % Enforce uniform date format
    xlabel('Time');
    ylabel('Quantiles');
    xlim([Time(1), Time(end)]); % Use datetime values directly
    % Set y-axis range adaptively based on data
    quantile_data = [YQ_OOS(:, [jq05, jq50, jq95]); YQ_IS(:, [jq05, jq50, jq95])];
    quantile_data = quantile_data(~isnan(quantile_data(:)));
    if ~isempty(quantile_data)
        y_min = min(quantile_data);
        y_max = max(quantile_data);
        y_range = y_max - y_min;
        y_padding = 0.1 * y_range; % 10% padding
        ylim([y_min - y_padding, y_max + y_padding]);
    end

    filename = fullfile(FigSubFolder, ['QuantOOS_H_Brent', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')

    % (c)/(d) Downside Entropy
    f = figure;
    plot(Time, LeftEntropy_OOS, '-b', Time, LeftEntropy_IS, ':k')
    
    xtickformat('yyyy-MM'); % Apply uniform date format
    xlabel('Time');
    ylabel('Left Entropy');
    legend('out of sample', 'in sample');
    xlim([Time(1), Time(end)]); % Use datetime values directly
    % Set y-axis range adaptively based on data
    entropy_data = [LeftEntropy_OOS; LeftEntropy_IS];
    entropy_data = entropy_data(~isnan(entropy_data(:)));
    if ~isempty(entropy_data)
        y_min = min(entropy_data);
        y_max = max(entropy_data);
        y_range = y_max - y_min;
        y_padding = 0.1 * y_range; % 10% padding
        ylim([y_min - y_padding, y_max + y_padding]);
    end

    filename = fullfile(FigSubFolder, ['EntropyOOS_H_Brent', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')

    %% Figure 11. Out-of-sample Accuracy.
    % (a)/(b) Predictive scores
    f = figure;
    plot(Time, ScoreST_OOS, Time, ScoreSTIPonly_OOS, '--');

    xtickformat('yyyy-MM'); % Ensure consistent x-axis date format
    xlabel('Time');
    ylabel('Scores');

    xlim([Time(1), Time(end)]); % Set x-axis limits using datetime values
    % Set y-axis range adaptively based on data
    score_data = [ScoreST_OOS; ScoreSTIPonly_OOS];
    score_data = score_data(~isnan(score_data(:)) & ~isinf(score_data(:)));
    if ~isempty(score_data)
        y_min = min(score_data);
        y_max = max(score_data);
        y_range = y_max - y_min;
        y_padding = 0.1 * y_range; % 10% padding
        ylim([max(0, y_min - y_padding), y_max + y_padding]); % Ensure non-negative lower bound
    end

    legend('IP and Brent Prices (lag 12)', 'IP only', 'Location', 'NorthWest')
    filename = fullfile(FigSubFolder, ['ScoresOOS_H_Brent', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')

    % (c)/(d): PITs
    % The code below was modified from files provided by Barbara Rossi and
    % Tatevik Sekhposyan implementing the specification tests for predictive
    % densities described in Rossi and Sekhposyan (2017).
    rvec = 0:0.001:1;
    zST_ecdf = PITtest(PitST_OOS, rvec);
    zSTIPonly_ecdf = PITtest(PitSTIPonly_OOS, rvec);
    if h == 1
        % Use asymptotic 5% critical value from Rossi and Sekhposyan (2017): 1.34
        kappa        = 1.34;
        kappaIPonly = 1.34;
    else
        % Compute bootstrapped 5% critical values for h > 1
        PITs = [PitST_OOS, PitSTIPonly_OOS];
        PITs = PITs((jtFirstOOS + h):end, :); % remove NaNs
        for i = 1:size(PITs, 2)
            [~, critvalues] = rstestboot(PITs(:, i));
            testcritvalues(:, :, i) = round(critvalues .* 100) ./ 100;
        end
        kappa        = testcritvalues(1, 2, 1);
        kappaIPonly = testcritvalues(1, 2, 2);
    end

    % Plot PIT for full quantile regression vs. quantile regression with IP only
    f = figure;
    plot(rvec, zST_ecdf, '-b', rvec, zSTIPonly_ecdf, '--r')
    hold on
    P = sum(isnan(PitST_OOS) == 0);
    plot(rvec, [rvec', rvec' - (kappa / sqrt(P)), rvec' + (kappa / sqrt(P))], '-b');
    plot(rvec, [rvec', rvec' - (kappaIPonly / sqrt(P)), rvec' + (kappaIPonly / sqrt(P))], '--r');
    hold off
    xlim([0, 1])
    ylim([0, 1])
    xlabel('\tau')
    ylabel('Empirical CDF')
    grid on
    legend('IP and Brent Prices (lag 12)', 'IP only', 'Theoretical and 5% Critical Values',...
           'Location', 'SouthEast');
    filename = fullfile(FigSubFolder, ['PITS_H_Brent', num2str(h), '.pdf']);
    printpdf(f, filename);
    clear('f', 'filename')

    % Clear horizon-specific variables before next iteration
    clear('YQ_IS', 'YQ_OOS', 'YQIPonly_IS', 'YQIPonly_OOS', 'YQunc_IS', 'YQunc_OOS',...
          'PST_IS', 'PST_OOS', 'PSTIPonly_IS', 'PSTIPonly_OOS', 'PSTunc_IS', 'PSTunc_OOS',...
          'QST_IS', 'QST_OOS', 'QSTIPonly_IS', 'QSTIPonly_OOS', 'QSTunc_IS', 'QSTunc_OOS',...
          'CST_IS', 'CST_OOS', 'CSTIPonly_IS', 'CSTIPonly_OOS', 'CSTunc_IS', 'CSTunc_OOS',...
          'STpar_IS', 'STpar_OOS', 'STparIPonly_IS', 'STparIPonly_OOS', 'STparunc_IS', 'STparunc_OOS',...
          'ScoreST_IS', 'ScoreST_OOS', 'ScoreSTIPonly_IS', 'ScoreSTIPonly_OOS', 'ScoreSTunc_IS', 'ScoreSTunc_OOS',...
          'PitST_IS', 'PitST_OOS', 'PitSTIPonly_IS', 'PitSTIPonly_OOS', 'PitSTunc_IS', 'PitSTunc_OOS',...
          'LeftEntropy_IS', 'LeftEntropy_OOS', 'yh', 'kappa', 'kappaIPonly', 'zST_ecdf', 'zSTIPonly_ecdf', 'P', 'testcritvalues');
    
    fprintf('Completed horizon h = %d\n', h);
end

fprintf('\n========================================\n');
fprintf('All horizons completed!\n');
fprintf('========================================\n');

