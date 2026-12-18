function run_static_qr(y, Diff_GP, Diff_IP, H, QQ, plot_qs, var_label, nBoot, TabFolder, FigSubFolder, varargin)
%RUN_STATIC_QR Perform static quantile and OLS regressions over full sample + plots

% Parse optional input arguments for variable names
p = inputParser;
addParameter(p, 'independent_var_names', {'X1'}, @iscell);
addParameter(p, 'dependent_var_name', 'Y', @ischar);
% Extra conditioning variables at date t (e.g. CISS in the robustness spec),
% appended AFTER Diff_IP so that columns 2 (energy variable) and 3 (IP lag)
% keep their meaning in the tables and plots.
addParameter(p, 'extra_regressors', [], @isnumeric);
addParameter(p, 'extra_names', {}, @iscell);
% Logical T-by-1 indicator of calendar months to absorb with a dummy (e.g.
% covidDummy(Time) for Mar-Jun 2020). It enters on the TARGET date t+h
% (targetDummy.m); fitted values and plotted lines set it to 0.
addParameter(p, 'target_dummy', [], @(x) isempty(x) || islogical(x) || isnumeric(x));
parse(p, varargin{:});
extraX = p.Results.extra_regressors;
extra_names = p.Results.extra_names;
covD = p.Results.target_dummy;
useDummy = ~isempty(covD);
var_label = [var_label(:)', extra_names(:)'];
if useDummy
    var_label{end + 1} = 'COVID_dummy';
end

independent_var_names = p.Results.independent_var_names;
dependent_var_name = p.Results.dependent_var_name;

selectedH = H;
coef_by_quantile = struct();
coef_matrix = [];

for h = H
    varNames = {'Horizon', 'Quantile', 'Variable', 'Coefficient', 'SE', 'Pval', 'CI'};
    resultsTable = table([], [], [], [], [], [], [], 'VariableNames', varNames);

    yh = y((h + 1):end);
    Z = [ones(length(y), 1), Diff_GP, Diff_IP, extraX];
    Zh = Z(1:(end - h), :);
    ZhFit = Zh;                      % regressors for fitted values / plots
    if useDummy
        Zh = [Zh, targetDummy(covD, h, false)];   % point target y(t+h)
        ZhFit = [ZhFit, zeros(size(ZhFit, 1), 1)];
    end

    % OLS Regression
    okOLS = all(isfinite([yh(:), Zh]), 2);   % skip rows with NaN (NGPI/NOPI burn-in)
    B2 = Zh(okOLS, :) \ yh(okOLS);
    Y2 = [NaN(h, 1); ZhFit * B2];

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
            bq_boot = rqSafe(Zh_boot, yh_boot, q);   % dummy may be absent in a resample
            boot_samples(b, :) = bq_boot';
        end

        se_boot = stdOmitNaN(boot_samples);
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
    yhat_ols = ZhFit * B2;
    line_ols = [yhat_ols(sortIdx(1)); yhat_ols(sortIdx(end))];

    % Plot 1: 5th and 95th quantiles
    [~, jq05] = min(abs(QQ - 0.05));
    [~, jq95] = min(abs(QQ - 0.95));
    [~, jq50] = min(abs(QQ - 0.50));  % Add median
    yhat_q05 = ZhFit * BQ(:, jq05);
    yhat_q95 = ZhFit * BQ(:, jq95);
    yhat_q50 = ZhFit * BQ(:, jq50);  % Add median
    line_q05 = [yhat_q05(sortIdx(1)); yhat_q05(sortIdx(end))];
    line_q95 = [yhat_q95(sortIdx(1)); yhat_q95(sortIdx(end))];
    line_q50 = [yhat_q50(sortIdx(1)); yhat_q50(sortIdx(end))];  % Add median

    f = figure;
    scatter(Zh(:, 2), yh, 50, 'MarkerFaceAlpha', 0.6);
    box on; hold on;
    h1 = plot(x_range, line_q05, '-k', 'LineWidth', 2);
    h2 = plot(x_range, line_q95, '-r', 'LineWidth', 2);
    h3 = plot(x_range, line_q50, '-g', 'LineWidth', 2);  % Add median
    h4 = plot(x_range, line_ols, '--b', 'LineWidth', 1.5);
    axis tight;
    legend([h1, h2, h3, h4], {'Q5','Q95','Median','OLS'}, 'Location','SouthEast');
    ylabel([dependent_var_name, ' change ',num2str(h),' months ahead']);
    if length(independent_var_names) >= 1
        xlabel([independent_var_names{1}, ' Change']);
    else
        xlabel('X1 Change');
    end
    title(sprintf('5th-95th Quantiles (H = %d)', h));
    if length(independent_var_names) >= 1
        filename = fullfile(FigSubFolder,[dependent_var_name,'vs',independent_var_names{1},'_Static_5th-95th_M',num2str(h),'.pdf']);
    else
        filename = fullfile(FigSubFolder,['IPIvX1_Static_5th-95th_M',num2str(h),'.pdf']);
    end
    printpdf(f, filename);

    % Plot 2: 10th and 90th quantiles
    [~, jq10] = min(abs(QQ - 0.10));
    [~, jq90] = min(abs(QQ - 0.90));
    [~, jq50] = min(abs(QQ - 0.50));  % Add median
    yhat_q10 = ZhFit * BQ(:, jq10);
    yhat_q90 = ZhFit * BQ(:, jq90);
    yhat_q50 = ZhFit * BQ(:, jq50);  % Add median
    line_q10 = [yhat_q10(sortIdx(1)); yhat_q10(sortIdx(end))];
    line_q90 = [yhat_q90(sortIdx(1)); yhat_q90(sortIdx(end))];
    line_q50 = [yhat_q50(sortIdx(1)); yhat_q50(sortIdx(end))];  % Add median

    f = figure;
    scatter(Zh(:, 2), yh, 50, 'MarkerFaceAlpha', 0.6);
    box on; hold on;
    h1 = plot(x_range, line_q10, '-m', 'LineWidth', 2);
    h2 = plot(x_range, line_q90, '-g', 'LineWidth', 2);
    h3 = plot(x_range, line_q50, '-k', 'LineWidth', 2);  % Add median
    h4 = plot(x_range, line_ols, '--b', 'LineWidth', 1.5);
    axis tight;
    legend([h1, h2, h3, h4], {'Q10','Q90','Median','OLS'}, 'Location','SouthEast');
    ylabel([dependent_var_name, ' change ',num2str(h),' months ahead']);
    if length(independent_var_names) >= 1
        xlabel([independent_var_names{1}, ' Change']);
    else
        xlabel('X1 Change');
    end
    title(sprintf('10th-90th Quantiles (H = %d)', h));
    if length(independent_var_names) >= 1
        filename = fullfile(FigSubFolder,[dependent_var_name,'vs',independent_var_names{1},'_Static_10th-90th_M',num2str(h),'.pdf']);
    else
        filename = fullfile(FigSubFolder,['IPIvX1_Static_10th-90th_M',num2str(h),'.pdf']);
    end
    printpdf(f, filename);

    % Plot 3: 25th and 75th quantiles
    [~, jq25] = min(abs(QQ - 0.25));
    [~, jq75] = min(abs(QQ - 0.75));
    [~, jq50] = min(abs(QQ - 0.50));  % Add median
    yhat_q25 = ZhFit * BQ(:, jq25);
    yhat_q75 = ZhFit * BQ(:, jq75);
    yhat_q50 = ZhFit * BQ(:, jq50);  % Add median
    line_q25 = [yhat_q25(sortIdx(1)); yhat_q25(sortIdx(end))];
    line_q75 = [yhat_q75(sortIdx(1)); yhat_q75(sortIdx(end))];
    line_q50 = [yhat_q50(sortIdx(1)); yhat_q50(sortIdx(end))];  % Add median

    f = figure;
    scatter(Zh(:, 2), yh, 50, 'MarkerFaceAlpha', 0.6);
    box on; hold on;
    h1 = plot(x_range, line_q25, '-c', 'LineWidth', 2);
    h2 = plot(x_range, line_q75, '-b', 'LineWidth', 2);
    h3 = plot(x_range, line_q50, '-k', 'LineWidth', 2);  % Add median
    h4 = plot(x_range, line_ols, '--r', 'LineWidth', 1.5);
    axis tight;
    legend([h1, h2, h3, h4], {'Q25','Q75','Median','OLS'}, 'Location','SouthEast');
    ylabel([dependent_var_name, ' change ',num2str(h),' months ahead']);
    if length(independent_var_names) >= 1
        xlabel([independent_var_names{1}, ' Change']);
    else
        xlabel('X1 Change');
    end
    title(sprintf('25th-75th Quantiles (H = %d)', h));
    if length(independent_var_names) >= 1
        filename = fullfile(FigSubFolder,[dependent_var_name,'vs',independent_var_names{1},'_Static_25th-75th_M',num2str(h),'.pdf']);
    else
        filename = fullfile(FigSubFolder,['IPIvX1_Static_25th-75th_M',num2str(h),'.pdf']);
    end
    printpdf(f, filename);

    % Plot: Quantile x Coeff
    f = figure; hold on; box on;
    fill([QQ, fliplr(QQ)], [coef_by_quantile(h).ci_low_95, fliplr(coef_by_quantile(h).ci_high_95)], ...
        [0.7 0.7 0.7], 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    fill([QQ, fliplr(QQ)], [coef_by_quantile(h).ci_low_68, fliplr(coef_by_quantile(h).ci_high_68)], ...
        [0.5 0.5 0.5], 'FaceAlpha', 0.4, 'EdgeColor', 'none');
    plot(QQ, coef_by_quantile(h).coef, '-r', 'LineWidth', 2);
    yline(0, '--k');
    xlabel('Quantile'); 
    if length(independent_var_names) >= 1
        ylabel([independent_var_names{1}, ' Coefficient']);
    else
        ylabel('X1 Coefficient');
    end
    if length(independent_var_names) >= 1
        title(sprintf('%s Coefficients at Quantile (H = %d)', independent_var_names{1}, h));
    else
        title(sprintf('X1 Coefficients at Quantile (H = %d)', h));
    end
    
    % Fix x-axis to show quantiles from 0 to 1
    xlim([0, 1]);
    xticks(0:0.1:1);
    xticklabels({'0', '0.1', '0.2', '0.3', '0.4', '0.5', '0.6', '0.7', '0.8', '0.9', '1.0'});
    
    filename = fullfile(FigSubFolder, sprintf('CoeffQuantile_H%d.pdf', h));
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
    xlabel('Horizon'); 
    if length(independent_var_names) >= 1
        ylabel([independent_var_names{1}, ' Coefficient']);
    else
        ylabel('X1 Coefficient');
    end
    if length(independent_var_names) >= 1
        title(sprintf('%s Coefficients (Q %.2f)', independent_var_names{1}, q));
    else
        title(sprintf('X1 Coefficients (Q %.2f)', q));
    end
    
    % Create better filename format
    q_percent = round(q * 100);
    if length(independent_var_names) >= 1
        filename = fullfile(FigSubFolder, sprintf('%sCoeff_Q%02d_vs_Horizon.pdf', independent_var_names{1}, q_percent));
    else
        filename = fullfile(FigSubFolder, sprintf('X1Coeff_Q%02d_vs_Horizon.pdf', q_percent));
    end
    printpdf(f, filename);
end
end
