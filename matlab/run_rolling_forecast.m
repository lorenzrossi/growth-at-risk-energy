function [coef_by_quantile, predictions_q, predictions_ols, BQ_final_store] = run_rolling_forecast(Yh, Diff_GP, Diff_IP, Time, H, QQ, plot_qs, window_size, nBoot, var_label, FigSubFolder, TabFolder)
%RUN_ROLLING_FORECAST Perform rolling-window quantile and OLS regressions

[~, jq05] = min(abs(QQ - 0.05));
[~, jq50] = min(abs(QQ - 0.50));
[~, jq95] = min(abs(QQ - 0.95));

coef_by_quantile = struct();
predictions_q = struct();
predictions_ols = struct();
BQ_final_store = struct();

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

    for t = window_size:(n_obs - h)
        idx_est = (t - window_size + 1):t;
        idx_forecast = t;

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
        predictions_ols_h(idx_forecast) = Z(idx_forecast,:) * B2;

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
            predictions_q_h(idx_forecast, jq) = Z(idx_forecast,:) * bq;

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
    end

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
            %pvals = 2*(1-normcdf(abs(bq'./se_boot)));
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
    %for jq = 1:length(QQ)
    %    idx_valid = ~isnan(predictions_q_h(:, jq));
    %    if any(idx_valid)
    %        idx_last = find(idx_valid, 1, 'last');
    %        BQ_final(:, jq) = Z(idx_last - h, :) \ y((idx_last - h) + h);
    %    end
    %end
    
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
