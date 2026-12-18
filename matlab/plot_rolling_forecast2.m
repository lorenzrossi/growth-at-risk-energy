%function plot_rolling_forecast2(Time, y, Z, predictions_q_h, predictions_ols_h, h, QQ, plot_qs, var_label, window_size, FigSubFolder, BQ)
%%PLOT_ROLLING_FORECAST Generate forecast and scatter plots for rolling regression
%
%[~, jq05] = min(abs(QQ - 0.05));
%[~, jq50] = min(abs(QQ - 0.50));
%[~, jq95] = min(abs(QQ - 0.95));
%
%n_obs = length(y);
%last_idx = n_obs - h;
%
%% CORRECTED: In-sample fitted values for last window only
%BQ_final = BQ;
%last_window_start = last_idx - window_size + 1;
%
%% CORRECTED: Forecast lines using only the last estimation window
%yhat_q05 = Z(last_window_start:last_idx,:) * BQ_final(:,jq05);
%yhat_q50 = Z(last_window_start:last_idx,:) * BQ_final(:,jq50);
%yhat_q95 = Z(last_window_start:last_idx,:) * BQ_final(:,jq95);
%yhat_ols = Z(last_window_start:last_idx,:) * (Z(last_window_start:last_idx,:)\y(last_window_start:last_idx));
%
%% CORRECTED: Scatter plot with proper data alignment
%yh = y((h+1):end);
%Zh = Z(1:(end-h), :);
%
%% Add dimension check
%if length(yh) ~= size(Zh,1)
%    error('Dimension mismatch between yh and Zh');
%end
%
%[x_sorted, sortIdx] = sort(Zh(:, 2));
%x_range = [x_sorted(1); x_sorted(end)];
%
%% CORRECTED: Use corresponding indices for the last window
%window_sortIdx = sortIdx - (last_window_start - 1);
%window_sortIdx = window_sortIdx(window_sortIdx >= 1 & window_sortIdx <= window_size);
%
%if length(window_sortIdx) >= 2
%    line_q05 = [yhat_q05(window_sortIdx(1)); yhat_q05(window_sortIdx(end))];
%    line_q50 = [yhat_q50(window_sortIdx(1)); yhat_q50(window_sortIdx(end))];
%    line_q95 = [yhat_q95(window_sortIdx(1)); yhat_q95(window_sortIdx(end))];
%    line_ols = [yhat_ols(window_sortIdx(1)); yhat_ols(window_sortIdx(end))];
%else
%    % Fallback if sorting doesn't work properly
%    line_q05 = [yhat_q05(1); yhat_q05(end)];
%    line_q50 = [yhat_q50(1); yhat_q50(end)];
%    line_q95 = [yhat_q95(1); yhat_q95(end)];
%    line_ols = [yhat_ols(1); yhat_ols(end)];
%end
%
%% Scatter plot (uncommented if you want to use it)
%f = figure;
%scatter(Zh(:, 2), yh, 50);
%box on; hold on;
%plot(x_range,line_q05,'-k',x_range,line_q50,'-r',x_range,line_q95,'-g',x_range,line_ols,'-b');
%hold off; axis tight;
%egend('Q5','Q50','Q95','OLS','Location','SouthEast');
%ylabel(['IP Index change ',num2str(h),' months ahead']);
%xlabel('Gas Price Change');
%filename = fullfile(FigSubFolder,['IPIvGasPrice_Roll_M',num2str(h),'.pdf']);
%printpdf(f,filename);
%
%% CORRECTED: Predictive time series plots
%f = figure;
%box on; hold on;
%
%% CORRECTED: Get valid forecast indices (where forecasts were actually made)
%valid_idx = window_size:(n_obs - h);
%forecast_times = valid_idx + h;  % Times when forecasts were made
%
%% CORRECTED: Extract forecasts and realized values
%q05_forecast = predictions_q_h(forecast_times, jq05);
%q50_forecast = predictions_q_h(forecast_times, jq50);
%q95_forecast = predictions_q_h(forecast_times, jq95);
%ols_forecast = predictions_ols_h(forecast_times);
%realized_y = y(forecast_times);
%
%% Mask only where everything is valid
%valid_mask = ~isnan(realized_y) & ~isnan(q50_forecast) & ~isnan(ols_forecast);
%t = Time(forecast_times(valid_mask));
%o = q05_forecast(valid_mask);
%hi = q95_forecast(valid_mask);
%med = q50_forecast(valid_mask);
%ols = ols_forecast(valid_mask);
%real = realized_y(valid_mask);
%
%fill([t' fliplr(t')], [lo' fliplr(hi')], [0.5 0.5 0.5], ...
%    'FaceAlpha', 0.3, 'EdgeColor', 'none', 'DisplayName', '5–95th quantile interval');
%plot(t, real, '--b', 'DisplayName', 'Realized');
%plot(t, med, '-r', 'DisplayName', 'Median');
%plot(t, ols, '-g', 'DisplayName', 'OLS');
%
%egend('Location', 'SouthWest');
%title(sprintf('Rolling Window Forecast (%d months ahead)', h));
%xlabel('Time');
%ylabel(sprintf('IP Index change %d months ahead', h));
%filename = fullfile(FigSubFolder, ['ModelFit_Roll_M', num2str(h), '_TS.pdf']);
%printpdf(f, filename);
%end

function plot_rolling_forecast2(coef_time_series, H, var_label, FigSubFolder)
%PLOT_COEFFICIENT_TIME_SERIES Plot rolling coefficient time series with significance highlighting

for h = H
    %if ~isfield(coef_time_series, h) || isempty(coef_time_series(h).time)
    %    continue;
    %end
    
    % Extract data
    time = coef_time_series(h).time;
    valid_idx = ~isnat(time);
    time = time(valid_idx);
    
    % Gas Price coefficients only
    coef_gp_q05 = coef_time_series(h).coef_gp_q05(valid_idx);
    coef_gp_q50 = coef_time_series(h).coef_gp_q50(valid_idx);
    coef_gp_q95 = coef_time_series(h).coef_gp_q95(valid_idx);
    se_gp_q05 = coef_time_series(h).se_gp_q05(valid_idx);
    se_gp_q50 = coef_time_series(h).se_gp_q50(valid_idx);
    se_gp_q95 = coef_time_series(h).se_gp_q95(valid_idx);
    pval_gp_q05 = coef_time_series(h).pval_gp_q05(valid_idx);
    pval_gp_q50 = coef_time_series(h).pval_gp_q50(valid_idx);
    pval_gp_q95 = coef_time_series(h).pval_gp_q95(valid_idx);
    
    % Check if we have any valid data
    if isempty(time)
        disp(['No valid data for horizon ', num2str(h)]);
        continue;
    end
    
    % Significance thresholds
    sig_05 = 0.05;
    sig_01 = 0.01;
    
    % Plot Gas Price coefficients only
    f = figure('Position', [100, 100, 1200, 600]); % Reduced height since only one subplot
    
    hold on; box on;
    
    % Plot coefficient lines with DisplayName for legend
    h1 = plot(time, coef_gp_q05, '-k', 'LineWidth', 1.5, 'DisplayName', 'Q5');
    h2 = plot(time, coef_gp_q50, '-r', 'LineWidth', 1.5, 'DisplayName', 'Q50');
    h3 = plot(time, coef_gp_q95, '-g', 'LineWidth', 1.5, 'DisplayName', 'Q95');
    
    % Highlight significant coefficients
    sig_05_idx_q05 = pval_gp_q05 < sig_05;
    sig_01_idx_q05 = pval_gp_q05 < sig_01;
    sig_05_idx_q50 = pval_gp_q50 < sig_05;
    sig_01_idx_q50 = pval_gp_q50 < sig_01;
    sig_05_idx_q95 = pval_gp_q95 < sig_05;
    sig_01_idx_q95 = pval_gp_q95 < sig_01;
    
    % Plot significant points without DisplayName (excluded from legend)
    scatter(time(sig_05_idx_q05), coef_gp_q05(sig_05_idx_q05), 30, 'k', 'filled', 'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');
    scatter(time(sig_01_idx_q05), coef_gp_q05(sig_01_idx_q05), 50, 'k', 'filled', 'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');
    scatter(time(sig_05_idx_q50), coef_gp_q50(sig_05_idx_q50), 30, 'r', 'filled', 'MarkerEdgeColor', 'r', 'HandleVisibility', 'off');
    scatter(time(sig_01_idx_q50), coef_gp_q50(sig_01_idx_q50), 50, 'r', 'filled', 'MarkerEdgeColor', 'r', 'HandleVisibility', 'off');
    scatter(time(sig_05_idx_q95), coef_gp_q95(sig_05_idx_q95), 30, 'g', 'filled', 'MarkerEdgeColor', 'g', 'HandleVisibility', 'off');
    scatter(time(sig_01_idx_q95), coef_gp_q95(sig_01_idx_q95), 50, 'g', 'filled', 'MarkerEdgeColor', 'g', 'HandleVisibility', 'off');
    
    % Add zero line
    yline(0, '--k', 'LineWidth', 1, 'HandleVisibility', 'off');
    
    title(sprintf('Rolling Gas Price Coefficients (Horizon %d months)', h));
    xlabel('Time');
    ylabel('Coefficient Value');
    legend([h1, h2, h3], {'Q5', 'Q50', 'Q95'}, 'Location', 'northeast');
    grid on;
    
    % Save figure
    filename = fullfile(FigSubFolder, sprintf('RollingCoefficients_GasPrice_H%d.pdf', h));
    printpdf(f, filename);
    
    disp(['Saved gas price coefficient plot for horizon ', num2str(h)]);
end
end