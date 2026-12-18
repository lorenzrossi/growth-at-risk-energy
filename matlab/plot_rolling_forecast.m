function plot_rolling_forecast(Time, y, Z, predictions_q_h, predictions_ols_h, h, QQ, plot_qs, var_label, window_size, FigSubFolder, BQ)
%PLOT_ROLLING_FORECAST Generate forecast and scatter plots for rolling regression

[~, jq05] = min(abs(QQ - 0.05));
[~, jq50] = min(abs(QQ - 0.50));
[~, jq95] = min(abs(QQ - 0.95));

n_obs = length(y);
last_idx = n_obs - h;

% In-sample fitted values for last window
%BQ_final = NaN(size(Z,2), length(QQ));
BQ_final = BQ;


% Forecast lines
yhat_q05 = Z(1:last_idx,:) * BQ_final(:,jq05);
yhat_q50 = Z(1:last_idx,:) * BQ_final(:,jq50);
yhat_q95 = Z(1:last_idx,:) * BQ_final(:,jq95);
yhat_ols = Z(1:last_idx,:) * (Z(last_idx-window_size+1:last_idx,:)\y(last_idx-window_size+1:last_idx));

% Scatter plot
yh = y((h+1):end);
Zh = Z(1:(end-h), :);
[x_sorted, sortIdx] = sort(Zh(:, 2));
x_range = [x_sorted(1); x_sorted(end)];

line_q05 = [yhat_q05(sortIdx(1)); yhat_q05(sortIdx(end))];
line_q50 = [yhat_q50(sortIdx(1)); yhat_q50(sortIdx(end))];
line_q95 = [yhat_q95(sortIdx(1)); yhat_q95(sortIdx(end))];
line_ols = [yhat_ols(sortIdx(1)); yhat_ols(sortIdx(end))];

%f = figure;
%scatter(Zh(:, 2), yh, 50);
%box on; hold on;
%plot(x_range,line_q05,'-k',x_range,line_q50,'-r',x_range,line_q95,'-g',x_range,line_ols,'-b');
%hold off; axis tight;
%legend('Q5','Q50','Q95','OLS','Location','SouthEast');
%ylabel(['IP Index change ',num2str(h),' months ahead']);
%xlabel('Gas Price Change');
%filename = fullfile(FigSubFolder,['IPIvGasPrice_Roll_M',num2str(h),'.pdf']);
%printpdf(f,filename);

% Predictive time series plots
f = figure;
box on; hold on;
valid_idx = window_size:(length(y) - h);
plot_time = Time(valid_idx + h);        % forecast target date
realized_y = y(valid_idx + h);          % actual y(t+h)

q05_forecast = predictions_q_h(valid_idx, jq05);
q50_forecast = predictions_q_h(valid_idx, jq50);
q95_forecast = predictions_q_h(valid_idx, jq95);
%ols_forecast = predictions_ols_h(valid_idx);

% Mask only where everything is valid
valid_mask = ~isnan(realized_y) & ~isnan(q50_forecast);
t = plot_time(valid_mask);
lo = q05_forecast(valid_mask);
hi = q95_forecast(valid_mask);
med = q50_forecast(valid_mask);
%ols = ols_forecast(valid_mask);
real = realized_y(valid_mask);


fill([t' fliplr(t')], [lo' fliplr(hi')], [0.7 0.7 0.7], ...
    'FaceAlpha', 0.3, 'EdgeColor', 'none', 'DisplayName', '5–95th quantile interval');
plot(t, real, '--b', 'DisplayName', 'Realized');
plot(t, med, '-r', 'DisplayName', 'Median');
%plot(t, ols, '-r', 'DisplayName', 'OLS');

legend('Location', 'SouthWest');
title(sprintf('Rolling Window Forecast (%d months ahead)', h));
xlabel('Time');
ylabel(sprintf('IP Index change %d months ahead', h));
filename = fullfile(FigSubFolder, ['ModelFit_Roll_M', num2str(h), '_TS.pdf']);
printpdf(f, filename);
end