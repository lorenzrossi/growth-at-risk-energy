function run_static_qr_extended(y, Diff_GP, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder)
%RUN_STATIC_QR_EXTENDED Perform static quantile and OLS regressions over full sample + plots
% Extended version with additional quantiles (10th, 25th, 75th, 90th)

selectedH = H;
coef_by_quantile = struct();
coef_matrix = [];

% Define colors and styles for each quantile
quantile_styles = struct();
quantile_styles.q05 = {'-k', 'Q5'};
quantile_styles.q10 = {'-m', 'Q10'};
quantile_styles.q25 = {'-c', 'Q25'};
quantile_styles.q50 = {'-r', 'Q50'};
quantile_styles.q75 = {'-b', 'Q75'};
quantile_styles.q90 = {'-g', 'Q90'};
quantile_styles.q95 = {'-y', 'Q95'};

for h = H
    varNames = {'Horizon', 'Quantile', 'Variable', 'Coefficient', 'SE', 'Pval', 'CI'};
    resultsTable = table([], [], [], [], [], [], [], 'VariableNames', varNames);

    yh = y((h + 1):end);
    Z = [ones(length(y), 1), Diff_GP, Diff_IP];
    Zh = Z(1:(end - h), :);

    % OLS Regression
    okOLS = all(isfinite([yh(:), Zh]), 2);   % skip rows with NaN (NGPI/NOPI burn-in)
    B2 = Zh(okOLS, :) \ yh(okOLS);
    Y2 = [NaN(h, 1); Zh * B2];

    % OLS Std Errors
    n = sum(okOLS);
    k = size(Zh, 2);
    residuals = yh(okOLS) - Zh(okOLS, :) * B2;
    s2 = sum(residuals .^ 2) / (n - k);
    covB = s2 * inv(Zh(okOLS, :)' * Zh(okOLS, :));
    se_ols = sqrt(diag(covB));

    for i = 1:length(var_label)
        ci_low = B2(i) - 1.96 * se_ols(i);
        ci_high = B2(i) + 1.96 * se_ols(i);
        ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
        t_stat = abs(B2(i) / se_ols(i));
        pval = 2 * (1 - tcdf(t_stat, n - k));
        row = {h, 'OLS', var_label{i}, B2(i), se_ols(i), pval, ci_str};
        resultsTable = [resultsTable; row];
    end

    % Quantile Regression + Bootstrap
    BQ = zeros(k, length(QQ));
    SE_boot = zeros(k, length(QQ));

    for jq = 1:length(QQ)
        q = QQ(jq);
        BQ(:, jq) = rq(Zh, yh, q);

        boot_samples = zeros(nBoot, k);
        for b = 1:nBoot
            % Moving-block bootstrap (Kunsch 1989), block = max(12, h): h-step targets
            % are serially dependent, so iid resampling understates uncertainty.
            % Rows with NaN (e.g. the NGPI/NOPI burn-in) are excluded.
            idx = blockBootIdx(n, max(12, h), all(isfinite([yh(:), Zh]), 2));
            Zh_boot = Zh(idx, :);
            yh_boot = yh(idx);
            bq_boot = rq(Zh_boot, yh_boot, q);
            boot_samples(b, :) = bq_boot';
        end

        se_boot = std(boot_samples);
        pvals = 2 * (1 - normcdf(abs(BQ(:, jq)' ./ se_boot)));
        SE_boot(:, jq) = se_boot';

        if ismember(round(q, 4), round(plot_qs, 4))
            for i = 1:length(var_label)
                ci_low = BQ(i, jq) - 1.96 * se_boot(i);
                ci_high = BQ(i, jq) + 1.96 * se_boot(i);
                ci_str = sprintf('[%.4f, %.4f]', ci_low, ci_high);
                row = {h, q, var_label{i}, BQ(i, jq), se_boot(i), pvals(i), ci_str};
                resultsTable = [resultsTable; row];
            end
        end
    end

    filename = fullfile(TabFolder, sprintf('QuantReg_H%d.csv', h));
    writetable(resultsTable, filename);

    % Store coefficients for plotting
    if ismember(h, selectedH)
        coef_by_quantile(h).QQ = QQ;
        coef_by_quantile(h).coef = BQ(2, :);
        coef_by_quantile(h).coef_ip = BQ(3, :);
        coef_by_quantile(h).se = SE_boot(2, :);
        coef_by_quantile(h).ci_low_95 = BQ(2, :) - 1.96 * SE_boot(2, :);
        coef_by_quantile(h).ci_high_95 = BQ(2, :) + 1.96 * SE_boot(2, :);
        coef_by_quantile(h).ci_low_68 = BQ(2, :) - 1.00 * SE_boot(2, :);
        coef_by_quantile(h).ci_high_68 = BQ(2, :) + 1.00 * SE_boot(2, :);
        coef_by_quantile(h).se_ip = SE_boot(3, :);
        coef_by_quantile(h).ci_low_ip = BQ(3, :) - 1.96 * SE_boot(3, :);
        coef_by_quantile(h).ci_high_ip = BQ(3, :) + 1.96 * SE_boot(3, :);
    end

    % Store for horizon-vs-coefficient plots
    for q = plot_qs
        [~, jq] = min(abs(QQ - q));
        coef_val = BQ(2, jq);
        se_val = SE_boot(2, jq);
        ci_low_95 = coef_val - 1.96 * se_val;
        ci_high_95 = coef_val + 1.96 * se_val;
        ci_low_68 = coef_val - 1.00 * se_val;
        ci_high_68 = coef_val + 1.00 * se_val;
        coef_matrix = [coef_matrix; h, q, coef_val, se_val, ci_low_95, ci_high_95, ci_low_68, ci_high_68];
    end

    % Scatter plots: Diff_GP vs yhat_q (three separate plots)
    [x_sorted, sortIdx] = sort(Zh(:, 2));
    x_range = [x_sorted(1); x_sorted(end)];
    yhat_ols = Zh * B2;
    line_ols = [yhat_ols(sortIdx(1)); yhat_ols(sortIdx(end))];

    % Plot 1: 5th and 95th quantiles
    [~, jq05] = min(abs(QQ - 0.05));
    [~, jq95] = min(abs(QQ - 0.95));
    yhat_q05 = Zh * BQ(:, jq05);
    yhat_q95 = Zh * BQ(:, jq95);
    line_q05 = [yhat_q05(sortIdx(1)); yhat_q05(sortIdx(end))];
    line_q95 = [yhat_q95(sortIdx(1)); yhat_q95(sortIdx(end))];

    f = figure;
    scatter(Zh(:, 2), yh, 50, 'MarkerFaceAlpha', 0.6);
    box on; hold on;
    h1 = plot(x_range, line_q05, '-k', 'LineWidth', 2);
    h2 = plot(x_range, line_q95, '-r', 'LineWidth', 2);
    h3 = plot(x_range, line_ols, '--b', 'LineWidth', 1.5);
    axis tight;
    legend([h1, h2, h3], {'Q5','Q95','OLS'}, 'Location','SouthEast');
    ylabel(['IP Index change ',num2str(h),' months ahead']);
    xlabel('X1 Change');
    title(sprintf('5th-95th Quantiles (H = %d)', h));
    filename = fullfile(FigSubFolder,['IPIvX1_Static_Extreme_M',num2str(h),'.pdf']);
    printpdf(f, filename);

    % Plot 2: 10th and 90th quantiles
    [~, jq10] = min(abs(QQ - 0.10));
    [~, jq90] = min(abs(QQ - 0.90));
    yhat_q10 = Zh * BQ(:, jq10);
    yhat_q90 = Zh * BQ(:, jq90);
    line_q10 = [yhat_q10(sortIdx(1)); yhat_q10(sortIdx(end))];
    line_q90 = [yhat_q90(sortIdx(1)); yhat_q90(sortIdx(end))];

    f = figure;
    scatter(Zh(:, 2), yh, 50, 'MarkerFaceAlpha', 0.6);
    box on; hold on;
    h1 = plot(x_range, line_q10, '-m', 'LineWidth', 2);
    h2 = plot(x_range, line_q90, '-g', 'LineWidth', 2);
    h3 = plot(x_range, line_ols, '--b', 'LineWidth', 1.5);
    axis tight;
    legend([h1, h2, h3], {'Q10','Q90','OLS'}, 'Location','SouthEast');
    ylabel(['IP Index change ',num2str(h),' months ahead']);
    xlabel('X1 Change');
    title(sprintf('10th-90th Quantiles (H = %d)', h));
    filename = fullfile(FigSubFolder,['IPIvX1_Static_High_M',num2str(h),'.pdf']);
    printpdf(f, filename);

    % Plot 3: 25th and 75th quantiles
    [~, jq25] = min(abs(QQ - 0.25));
    [~, jq75] = min(abs(QQ - 0.75));
    yhat_q25 = Zh * BQ(:, jq25);
    yhat_q75 = Zh * BQ(:, jq75);
    line_q25 = [yhat_q25(sortIdx(1)); yhat_q25(sortIdx(end))];
    line_q75 = [yhat_q75(sortIdx(1)); yhat_q75(sortIdx(end))];

    f = figure;
    scatter(Zh(:, 2), yh, 50, 'MarkerFaceAlpha', 0.6);
    box on; hold on;
    h1 = plot(x_range, line_q25, '-c', 'LineWidth', 2);
    h2 = plot(x_range, line_q75, '-b', 'LineWidth', 2);
    h3 = plot(x_range, line_ols, '--k', 'LineWidth', 1.5);
    axis tight;
    legend([h1, h2, h3], {'Q25','Q75','OLS'}, 'Location','SouthEast');
    ylabel(['IP Index change ',num2str(h),' months ahead']);
    xlabel('X1 Change');
    title(sprintf('25th-75th Quantiles (H = %d)', h));
    filename = fullfile(FigSubFolder,['IPIvX1_Static_Quartiles_M',num2str(h),'.pdf']);
    printpdf(f, filename);

    % Plot: Quantile x Coeff (unchanged)
    f = figure; hold on; box on;
    fill([QQ, fliplr(QQ)], [coef_by_quantile(h).ci_low_95, fliplr(coef_by_quantile(h).ci_high_95)], ...
        [0.7 0.7 0.7], 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    fill([QQ, fliplr(QQ)], [coef_by_quantile(h).ci_low_68, fliplr(coef_by_quantile(h).ci_high_68)], ...
        [0.5 0.5 0.5], 'FaceAlpha', 0.4, 'EdgeColor', 'none');
    plot(QQ, coef_by_quantile(h).coef, '-r', 'LineWidth', 2);
    
    % Add vertical lines for the plot quantiles
    %for q = plot_qs
    %    xline(q, '--', 'Alpha', 0.7, 'LineWidth', 1);
    %end
    
    yline(0, '--k');
    xlabel('Quantile'); ylabel('X1 Coefficient');
    title(sprintf('X1 Coefficients at Quantile (H = %d)', h));
    
    % Fix x-axis to show quantiles from 0 to 1
    xlim([0, 1]);
    xticks(0:0.1:1);
    xticklabels({'0', '0.1', '0.2', '0.3', '0.4', '0.5', '0.6', '0.7', '0.8', '0.9', '1.0'});
    
    filename = fullfile(FigSubFolder, sprintf('CoeffQuantile_Extended_H%d.pdf', h));
    printpdf(f, filename);
end

% Plot: Horizon x Coeff for each quantile

for i = 1:length(plot_qs)
    q = plot_qs(i);
    
    mask = abs(coef_matrix(:,2) - q) < 1e-6;
    h_vec = coef_matrix(mask, 1);
    coef = coef_matrix(mask, 3);
    ci_low_95 = coef_matrix(mask, 5);
    ci_high_95 = coef_matrix(mask, 6);
    ci_low_68 = coef_matrix(mask, 7);
    ci_high_68 = coef_matrix(mask, 8);

    % Check if we have data for this quantile
    if isempty(h_vec)
        fprintf('Warning: No data found for quantile %.3f\n', q);
        continue;
    end

    f = figure; hold on; box on;
    fill([h_vec' fliplr(h_vec')], [ci_low_95' fliplr(ci_high_95')], ...
        [0.7 0.7 0.7], 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    fill([h_vec' fliplr(h_vec')], [ci_low_68' fliplr(ci_high_68')], ...
        [0.5 0.5 0.5], 'FaceAlpha', 0.4, 'EdgeColor', 'none');
    plot(h_vec, coef, '-r', 'LineWidth', 2);
    yline(0, '--k');
    xlabel('Horizon'); ylabel('X1 Coefficient');
    title(sprintf('X1 Coefficients (Q %.2f)', q));
    
    % Create better filename format
    q_percent = round(q * 100);
    filename = fullfile(FigSubFolder, sprintf('X1Coeff_Q%02d_vs_Horizon.pdf', q_percent));
    printpdf(f, filename);
    %close(f); % Close figure to free memory
end
end

