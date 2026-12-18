% File: process_country_sector_data.m

clear; clc;

%% Load the full dataset
data = readtable('df_final_all.csv');

% Ensure date is in proper datetime format
data.Time = datetime(data.Time, 'InputFormat', 'yyyy/MM/dd');

% Extract unique countries and sectors
countries = unique(data.geo);

%% Loop over countries and sectors
for i = 1:length(countries)
    country = countries{i};
    country_data = data(strcmp(data.geo, country), :);

    % Create folder for the country
    if ~exist(country, 'dir')
        mkdir(country);
    end

    sectors = unique(country_data.nace_r2);

    for j = 1:length(sectors)
        sector = sectors{j};
        subset = country_data(strcmp(country_data.nace_r2, sector), :);

        % Skip if too few observations
        if height(subset) < 13
            continue;
        end

        % Extract Time
        Time = subset.Time;

        %% Log transforms
        logIP = 100 * log(subset.IP);
        logGP = 100 * log(subset.GAS_PRICE);
        logIP_t1 = 100 * log(subset.IP_t1);
        logGP_t1 = 100 * log(subset.GAS_PRICE_t1);
        logBrent = 100 * log(subset.BRENT_PRICE);
        logBrent_t1 = 100 * log(subset.BRENT_PRICE_t1);

        %% Differences
        Diff_IP = logIP - logIP_t1;
        Diff_GP = logGP - logGP_t1;
        Diff_Brent = logBrent - logBrent_t1;

        %% NGPI / NOPI: Hamilton (1996) 12-month net increase of the gas and
        % Brent price LEVELS on p = 100*log(P) (netIncrease.m). The previous
        % version used IP growth for NGPI and Brent changes for NOPI.
        % First 12 months = NaN.
        NGPI = netIncrease(subset.GAS_PRICE, 12);
        NOPI = netIncrease(subset.BRENT_PRICE, 12);

        %% Growth rates
        Growth_IP = 100 * ((subset.IP - subset.IP_t1) ./ subset.IP_t1);
        Growth_GP = 100 * ((subset.GAS_PRICE - subset.GAS_PRICE_t1) ./ subset.GAS_PRICE_t1);
        logGrowth_IP = 100 * (Diff_IP ./ logIP_t1);
        logGrowth_GP = 100 * (Diff_GP ./ logGP_t1);

        %% Oil shock variables (assume already present)
        OilNewsShock = subset.OilNewsShock;
        OilSurprise = subset.OilSurprise;

        %% Combine all into matrix
        X = [ ...
                subset.IP(:), subset.IP_t1(:), ...
                subset.GAS_PRICE(:), subset.GAS_PRICE_t1(:), ...
                Diff_IP(:), Diff_GP(:), ...
                Growth_IP(:), Growth_GP(:), ...
                logGrowth_IP(:), logGrowth_GP(:), ...
                NGPI(:), ...
                subset.BRENT_PRICE(:), subset.BRENT_PRICE_t1(:), ...
                Diff_Brent(:), NOPI(:), ...
                OilNewsShock(:), OilSurprise(:) ...
            ];

        Mnem = {'IP', 'IP_t1', 'GAS_PRICE', 'GAS_PRICE_t1', ...
            'Diff_IP', 'Diff_GP', 'Growth_IP', 'Growth_GP','logGrowth_IP', 'logGrowth_GP', ...
            'NGPI', 'BRENT_PRICE', 'BRENT_PRICE_t1', 'Diff_Brent', 'NOPI', ...
                'OilNewsShock', 'OilSurprise'};

        assert(length(Time) == size(X, 1));

        %% Save .mat file
        filename = fullfile(country, sprintf('%s_DataIP_GaR.mat', sector));
        save(filename, 'X', 'Time', 'Mnem');
        fprintf('Saved: %s\n', filename);
    end
end
