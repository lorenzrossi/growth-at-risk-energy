%function [coef_by_quantile, predictions_q, predictions_ols, BQ_final_store] = run_rolling_forecast2(Yh, Diff_GP, Diff_IP, Time, H, QQ, plot_qs, window_size, nBoot, var_label, FigSubFolder, TabFolder)
%%RUN_ROLLING_FORECAST Perform rolling-window quantile and OLS regressions
%
%[~, jq05] = min(abs(QQ - 0.05));
%[~, jq50] = min(abs(QQ - 0.50));
%[~, jq95] = min(abs(QQ - 0.95));
%
%coef_by_quantile = struct();
%predictions_q = struct();
%predictions_ols = struct();
%BQ_final_store = struct();
%
%for h = H
%    disp(['Rolling-window regressions for Horizon ', num2str(h)]);
%
%    y = Yh(:, h);
%    Z = [ones(length(y), 1), Diff_GP, Diff_IP];
%    n_obs = length(y);
%
%    predictions_ols_h = NaN(n_obs, 1);
%    predictions_q_h = NaN(n_obs, length(QQ));
%    resultsTable = table([], [], [], [], [], [], [], 'VariableNames', ...
%        {'Horizon','Quantile','Variable','Coefficient','SE','Pval','CI'});
%
%    BQ_store = NaN(size(Z,2), length(QQ), n_obs);
%    SE_store = NaN(size(Z,2), length(QQ), n_obs);
%    PVAL_store = NaN(size(Z,2), length(QQ), n_obs);
%
%    for t = window_size:(n_obs - h)
%        idx_est = (t - window_size + 1):t;
%        idx_forecast = t + h;  % CORRECTED: Store forecast at actual future time
%
%        Zh_window = Z(idx_est, :);
%        yh_window = y(idx_est);
%        
%        % Remove NaN observations if any
%        valid_idx = ~isnan(yh_window);
%        if sum(valid_idx) < size(Zh_window, 2) + 1
%            continue;
%        end
%        Zh_window = Zh_window(valid_idx, :);
%        yh_window = yh_window(valid_idx);
%
%        B2 = Zh_window \ yh_window;
%        predictions_ols_h(idx_forecast) = Z(t,:) * B2;  % CORRECTED: Use regressors at time t
%
%        res = yh_window - Zh_window * B2;
%        n = length(idx_est);
%        k = size(Zh_window, 2);
%        s2 = sum(res.^2)/(n - k);
%        covB = s2 * ((Zh_window' * Zh_window) \ eye(k));
%        se_ols = sqrt(diag(covB));
%
%        if t == (n_obs - h)
%            for i = 1:length(var_label)
%                ci_low = B2(i) - 1.96 * se_ols(i);
%                ci_high = B2(i) + 1.96 * se_ols(i);
%                ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
%                t_stat = abs(B2(i)/se_ols(i));
%                pval = 2*(1-tcdf(t_stat,n-k));
%                row = {h,'OLS',var_label{i},B2(i),se_ols(i),pval,ci_str};
%                resultsTable = [resultsTable; row];
%            end
%        end
%
%        for jq = 1:length(QQ)
%            q = QQ(jq);
%            
%            bq = rq(Zh_window, yh_window, q);
%            predictions_q_h(idx_forecast, jq) = Z(t,:) * bq;  % CORRECTED: Use regressors at time t
%
%            boot_samples = zeros(nBoot, size(Zh_window, 2));
%            for b = 1:nBoot
%                idx = randi(n, n, 1);
%                boot_Z = Zh_window(idx,:);
%                boot_y = yh_window(idx);
%                boot_samples(b,:) = rq(boot_Z, boot_y, q)';
%            end
%            se_boot = std(boot_samples);
%            pvals_boot = 2 * (1 - normcdf(abs(bq' ./ se_boot)));
%
%            BQ_store(:, jq, idx_forecast) = bq;
%            SE_store(:, jq, idx_forecast) = se_boot';
%            PVAL_store(:, jq, idx_forecast) = pvals_boot';
%        end
%    end
%
%    coef_by_quantile(h).QQ = QQ;
%    coef_by_quantile(h).time = Time;
%    coef_by_quantile(h).coef_all = squeeze(BQ_store(2,:,:));
%    coef_by_quantile(h).coef_ip_all = squeeze(BQ_store(3,:,:));
%    coef_by_quantile(h).se_all = squeeze(SE_store(2,:,:));
%    coef_by_quantile(h).ci_low_95 = coef_by_quantile(h).coef_all - 1.96 .* coef_by_quantile(h).se_all;
%    coef_by_quantile(h).ci_high_95 = coef_by_quantile(h).coef_all + 1.96 .* coef_by_quantile(h).se_all;
%    coef_by_quantile(h).ci_low_68 = coef_by_quantile(h).coef_all - 1.00 .* coef_by_quantile(h).se_all;
%    coef_by_quantile(h).ci_high_68 = coef_by_quantile(h).coef_all + 1.00 .* coef_by_quantile(h).se_all;
%
%    BQ_final = BQ_store(:,:,n_obs - h);
%    SE_final = SE_store(:,:,n_obs - h);
%    PVAL_final = PVAL_store(:,:,n_obs - h);
%    for jq = 1:length(QQ)
%        q = QQ(jq);
%        if ismember(round(q,4), round(plot_qs,4))
%            bq = BQ_final(:,jq);
%            se_boot = SE_final(:,jq);
%            pvals = PVAL_final(:,jq);
%            %pvals = 2*(1-normcdf(abs(bq'./se_boot)));
%            for i = 1:length(var_label)
%                ci_low = bq(i) - 1.96 * se_boot(i);
%                ci_high = bq(i) + 1.96 * se_boot(i);
%                ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
%                row = {h, q, var_label{i}, bq(i), se_boot(i), pvals(i), ci_str};
%                resultsTable = [resultsTable; row];
%            end
%        end
%    end
%
%    disp(['Regression Results for Horizon ', num2str(h)]);
%    disp(resultsTable);
%
%    filename = fullfile(TabFolder, sprintf('QuantReg_Roll_H%d.csv', h));
%    writetable(resultsTable, filename);
%
%    predictions_q(h).values = predictions_q_h;
%    predictions_ols(h).values = predictions_ols_h;
%    BQ_final_store(h).BQ = BQ_store(:,:,n_obs - h);
%    last_idx = n_obs - h;
%
%    % CORRECTED: In-sample fitted values for last window only
%    BQ_final = BQ_final_store(h).BQ;
%    last_window_start = last_idx - window_size + 1;
%    
%    % Forecast lines using only the last estimation window
%    yhat_q05 = Z(last_window_start:last_idx,:) * BQ_final(:,jq05);
%    yhat_q50 = Z(last_window_start:last_idx,:) * BQ_final(:,jq50);
%    yhat_q95 = Z(last_window_start:last_idx,:) * BQ_final(:,jq95);
%    yhat_ols = Z(last_window_start:last_idx,:) * (Z(last_window_start:last_idx,:)\y(last_window_start:last_idx));
%    
%    % CORRECTED: Scatter plot with proper data alignment
%    yh = y((h+1):end);
%    Zh = Z(1:(end-h), :);
%    
%    % Add dimension check
%    if length(yh) ~= size(Zh,1)
%        error('Dimension mismatch between yh and Zh');
%    end
%    
%    [x_sorted, sortIdx] = sort(Zh(:, 2));
%    x_range = [x_sorted(1); x_sorted(end)];
%    
%    % CORRECTED: Use corresponding indices for the last window
%    window_sortIdx = sortIdx - (last_window_start - 1);
%    window_sortIdx = window_sortIdx(window_sortIdx >= 1 & window_sortIdx <= window_size);
%    
%    if length(window_sortIdx) >= 2
%        line_q05 = [yhat_q05(window_sortIdx(1)); yhat_q05(window_sortIdx(end))];
%        line_q50 = [yhat_q50(window_sortIdx(1)); yhat_q50(window_sortIdx(end))];
%        line_q95 = [yhat_q95(window_sortIdx(1)); yhat_q95(window_sortIdx(end))];
%        line_ols = [yhat_ols(window_sortIdx(1)); yhat_ols(window_sortIdx(end))];
%    else
%        % Fallback if sorting doesn't work properly
%        line_q05 = [yhat_q05(1); yhat_q05(end)];
%        line_q50 = [yhat_q50(1); yhat_q50(end)];
%        line_q95 = [yhat_q95(1); yhat_q95(end)];
%        line_ols = [yhat_ols(1); yhat_ols(end)];
%    end
%    
%    f = figure;
%    scatter(Zh(:, 2), yh, 50);
%    box on; hold on;
%    plot(x_range,line_q05,'-k',x_range,line_q50,'-r',x_range,line_q95,'-g',x_range,line_ols,'-b');
%    hold off; axis tight;
%    legend('Q5','Q50','Q95','OLS','Location','SouthEast');
%    ylabel(['IP Index change ',num2str(h),' months ahead']);
%    xlabel('Gas Price Change');
%    filename = fullfile(FigSubFolder,['IPIvGasPrice_Roll_M',num2str(h),'.pdf']);
%    printpdf(f,filename);
%end
%
%end

function [coef_by_quantile, predictions_q, predictions_ols, BQ_final_store, coef_time_series] = run_rolling_forecast2(Yh, Diff_GP, Diff_IP, Time, H, QQ, plot_qs, window_size, nBoot, var_label, FigSubFolder, TabFolder)
%RUN_ROLLING_FORECAST Perform rolling-window quantile and OLS regressions

[~, jq05] = min(abs(QQ - 0.05));
[~, jq50] = min(abs(QQ - 0.50));
[~, jq95] = min(abs(QQ - 0.95));

coef_by_quantile = struct();
predictions_q = struct();
predictions_ols = struct();
BQ_final_store = struct();
coef_time_series = struct(); % NEW: Store coefficient time series

for h = H
    disp(['Rolling-window regressions for Horizon ', num2str(h)]);

    y = Yh(:, h);
    Z = [ones(length(y), 1), Diff_GP, Diff_IP];
    n_obs = length(y);

    predictions_ols_h = NaN(n_obs, 1);
    predictions_q_h = NaN(n_obs, length(QQ));
    resultsTable = table([], [], [], [], [], [], [], 'VariableNames', ...
        {'Horizon','Quantile','Variable','Coefficient','SE','Pval','CI'});

    BQ_store = NaN(size(Z,2), length(QQ), n_obs);
    SE_store = NaN(size(Z,2), length(QQ), n_obs);
    PVAL_store = NaN(size(Z,2), length(QQ), n_obs);

    % NEW: Initialize coefficient time series storage
    n_forecasts = n_obs - h - window_size + 1;
    coef_time_series(h).time = NaT(n_forecasts, 1);  % Use NaT for d
    coef_time_series(h).coef_gp_q05 = NaN(n_forecasts, 1);
    coef_time_series(h).coef_gp_q50 = NaN(n_forecasts, 1);
    coef_time_series(h).coef_gp_q95 = NaN(n_forecasts, 1);
    coef_time_series(h).coef_ip_q05 = NaN(n_forecasts, 1);
    coef_time_series(h).coef_ip_q50 = NaN(n_forecasts, 1);
    coef_time_series(h).coef_ip_q95 = NaN(n_forecasts, 1);
    coef_time_series(h).se_gp_q05 = NaN(n_forecasts, 1);
    coef_time_series(h).se_gp_q50 = NaN(n_forecasts, 1);
    coef_time_series(h).se_gp_q95 = NaN(n_forecasts, 1);
    coef_time_series(h).se_ip_q05 = NaN(n_forecasts, 1);
    coef_time_series(h).se_ip_q50 = NaN(n_forecasts, 1);
    coef_time_series(h).se_ip_q95 = NaN(n_forecasts, 1);
    coef_time_series(h).pval_gp_q05 = NaN(n_forecasts, 1);
    coef_time_series(h).pval_gp_q50 = NaN(n_forecasts, 1);
    coef_time_series(h).pval_gp_q95 = NaN(n_forecasts, 1);
    coef_time_series(h).pval_ip_q05 = NaN(n_forecasts, 1);
    coef_time_series(h).pval_ip_q50 = NaN(n_forecasts, 1);
    coef_time_series(h).pval_ip_q95 = NaN(n_forecasts, 1);

    forecast_idx = 1; % Counter for coefficient time series

    for t = window_size:(n_obs - h)
        idx_est = (t - window_size + 1):t;
        idx_forecast = t + h;

        Zh_window = Z(idx_est, :);
        yh_window = y(idx_est);
        
        % Remove NaN observations if any (in y or in the regressors, e.g. the
        % first 12 months of NGPI/NOPI)
        valid_idx = all(isfinite([yh_window(:), Zh_window]), 2);
        if sum(valid_idx) < size(Zh_window, 2) + 1
            continue;
        end
        Zh_window = Zh_window(valid_idx, :);
        yh_window = yh_window(valid_idx);

        B2 = Zh_window \ yh_window;
        predictions_ols_h(idx_forecast) = Z(t,:) * B2;

        res = yh_window - Zh_window * B2;
        n = numel(yh_window);   % observations actually used
        k = size(Zh_window, 2);
        s2 = sum(res.^2)/(n - k);
        covB = s2 * ((Zh_window' * Zh_window) \ eye(k));
        se_ols = sqrt(diag(covB));

        if t == (n_obs - h)
            for i = 1:length(var_label)
                ci_low = B2(i) - 1.96 * se_ols(i);
                ci_high = B2(i) + 1.96 * se_ols(i);
                ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
                t_stat = abs(B2(i)/se_ols(i));
                pval = 2*(1-tcdf(t_stat,n-k));
                row = {h,'OLS',var_label{i},B2(i),se_ols(i),pval,ci_str};
                resultsTable = [resultsTable; row];
            end
        end

        for jq = 1:length(QQ)
            q = QQ(jq);
            
            bq = rq(Zh_window, yh_window, q);
            predictions_q_h(idx_forecast, jq) = Z(t,:) * bq;

            boot_samples = zeros(nBoot, size(Zh_window, 2));
            for b = 1:nBoot
                % Moving-block bootstrap (Kunsch 1989), block = max(12, h): h-step targets
                % are serially dependent, so iid resampling understates uncertainty.
                % Rows with NaN (e.g. the NGPI/NOPI burn-in) are excluded.
                idx = blockBootIdx(n, max(12, h), all(isfinite([yh_window(:), Zh_window]), 2));
                boot_Z = Zh_window(idx,:);
                boot_y = yh_window(idx);
                boot_samples(b,:) = rq(boot_Z, boot_y, q)';
            end
            se_boot = std(boot_samples);
            pvals_boot = 2 * (1 - normcdf(abs(bq' ./ se_boot)));

            BQ_store(:, jq, idx_forecast) = bq;
            SE_store(:, jq, idx_forecast) = se_boot';
            PVAL_store(:, jq, idx_forecast) = pvals_boot';
        end

        % NEW: Store coefficient time series data
        coef_time_series(h).time(forecast_idx) = Time(t);  % Keep as datetime
        coef_time_series(h).coef_gp_q05(forecast_idx) = BQ_store(2, jq05, idx_forecast);
        coef_time_series(h).coef_gp_q50(forecast_idx) = BQ_store(2, jq50, idx_forecast);
        coef_time_series(h).coef_gp_q95(forecast_idx) = BQ_store(2, jq95, idx_forecast);
        coef_time_series(h).coef_ip_q05(forecast_idx) = BQ_store(3, jq05, idx_forecast);
        coef_time_series(h).coef_ip_q50(forecast_idx) = BQ_store(3, jq50, idx_forecast);
        coef_time_series(h).coef_ip_q95(forecast_idx) = BQ_store(3, jq95, idx_forecast);
        coef_time_series(h).se_gp_q05(forecast_idx) = SE_store(2, jq05, idx_forecast);
        coef_time_series(h).se_gp_q50(forecast_idx) = SE_store(2, jq50, idx_forecast);
        coef_time_series(h).se_gp_q95(forecast_idx) = SE_store(2, jq95, idx_forecast);
        coef_time_series(h).se_ip_q05(forecast_idx) = SE_store(3, jq05, idx_forecast);
        coef_time_series(h).se_ip_q50(forecast_idx) = SE_store(3, jq50, idx_forecast);
        coef_time_series(h).se_ip_q95(forecast_idx) = SE_store(3, jq95, idx_forecast);
        coef_time_series(h).pval_gp_q05(forecast_idx) = PVAL_store(2, jq05, idx_forecast);
        coef_time_series(h).pval_gp_q50(forecast_idx) = PVAL_store(2, jq50, idx_forecast);
        coef_time_series(h).pval_gp_q95(forecast_idx) = PVAL_store(2, jq95, idx_forecast);
        coef_time_series(h).pval_ip_q05(forecast_idx) = PVAL_store(3, jq05, idx_forecast);
        coef_time_series(h).pval_ip_q50(forecast_idx) = PVAL_store(3, jq50, idx_forecast);
        coef_time_series(h).pval_ip_q95(forecast_idx) = PVAL_store(3, jq95, idx_forecast);

        forecast_idx = forecast_idx + 1;
    end

    % Rest of the function remains the same...
    coef_by_quantile(h).QQ = QQ;
    coef_by_quantile(h).time = Time;
    coef_by_quantile(h).coef_all = squeeze(BQ_store(2,:,:));
    coef_by_quantile(h).coef_ip_all = squeeze(BQ_store(3,:,:));
    coef_by_quantile(h).se_all = squeeze(SE_store(2,:,:));
    coef_by_quantile(h).ci_low_95 = coef_by_quantile(h).coef_all - 1.96 .* coef_by_quantile(h).se_all;
    coef_by_quantile(h).ci_high_95 = coef_by_quantile(h).coef_all + 1.96 .* coef_by_quantile(h).se_all;
    coef_by_quantile(h).ci_low_68 = coef_by_quantile(h).coef_all - 1.00 .* coef_by_quantile(h).se_all;
    coef_by_quantile(h).ci_high_68 = coef_by_quantile(h).coef_all + 1.00 .* coef_by_quantile(h).se_all;

    BQ_final = BQ_store(:,:,n_obs - h);
    SE_final = SE_store(:,:,n_obs - h);
    PVAL_final = PVAL_store(:,:,n_obs - h);
    for jq = 1:length(QQ)
        q = QQ(jq);
        if ismember(round(q,4), round(plot_qs,4))
            bq = BQ_final(:,jq);
            se_boot = SE_final(:,jq);
            pvals = PVAL_final(:,jq);
            for i = 1:length(var_label)
                ci_low = bq(i) - 1.96 * se_boot(i);
                ci_high = bq(i) + 1.96 * se_boot(i);
                ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
                row = {h, q, var_label{i}, bq(i), se_boot(i), pvals(i), ci_str};
                resultsTable = [resultsTable; row];
            end
        end
    end

    disp(['Regression Results for Horizon ', num2str(h)]);
    disp(resultsTable);

    filename = fullfile(TabFolder, sprintf('QuantReg_Roll_H%d.csv', h));
    writetable(resultsTable, filename);

    predictions_q(h).values = predictions_q_h;
    predictions_ols(h).values = predictions_ols_h;
    BQ_final_store(h).BQ = BQ_store(:,:,n_obs - h);
    last_idx = n_obs - h;

    % In-sample fitted values for last window
    BQ_final = BQ_final_store(h).BQ;
    last_window_start = last_idx - window_size + 1;
    
    % Forecast lines using only the last estimation window
    yhat_q05 = Z(last_window_start:last_idx,:) * BQ_final(:,jq05);
    yhat_q50 = Z(last_window_start:last_idx,:) * BQ_final(:,jq50);
    yhat_q95 = Z(last_window_start:last_idx,:) * BQ_final(:,jq95);
    yhat_ols = Z(last_window_start:last_idx,:) * (Z(last_window_start:last_idx,:)\y(last_window_start:last_idx));
    
    % Scatter plot with proper data alignment
    yh = y((h+1):end);
    Zh = Z(1:(end-h), :);
    
    % Add dimension check
    if length(yh) ~= size(Zh,1)
        error('Dimension mismatch between yh and Zh');
    end
    
    [x_sorted, sortIdx] = sort(Zh(:, 2));
    x_range = [x_sorted(1); x_sorted(end)];
    
    % Use corresponding indices for the last window
    window_sortIdx = sortIdx - (last_window_start - 1);
    window_sortIdx = window_sortIdx(window_sortIdx >= 1 & window_sortIdx <= window_size);
    
    if length(window_sortIdx) >= 2
        line_q05 = [yhat_q05(window_sortIdx(1)); yhat_q05(window_sortIdx(end))];
        line_q50 = [yhat_q50(window_sortIdx(1)); yhat_q50(window_sortIdx(end))];
        line_q95 = [yhat_q95(window_sortIdx(1)); yhat_q95(window_sortIdx(end))];
        line_ols = [yhat_ols(window_sortIdx(1)); yhat_ols(window_sortIdx(end))];
    else
        % Fallback if sorting doesn't work properly
        line_q05 = [yhat_q05(1); yhat_q05(end)];
        line_q50 = [yhat_q50(1); yhat_q50(end)];
        line_q95 = [yhat_q95(1); yhat_q95(end)];
        line_ols = [yhat_ols(1); yhat_ols(end)];
    end
    
    f = figure;
    scatter(Zh(:, 2), yh, 50);
    box on; hold on;
    plot(x_range,line_q05,'-k',x_range,line_q50,'-r',x_range,line_q95,'-g',x_range,line_ols,'-b');
    hold off; axis tight;
    legend('Q5','Q50','Q95','OLS','Location','SouthEast');
    ylabel(['IP Index change ',num2str(h),' months ahead']);
    xlabel('Gas Price Change');
    filename = fullfile(FigSubFolder,['IPIvGasPrice_Roll_M',num2str(h),'.pdf']);
    printpdf(f,filename);
end

end