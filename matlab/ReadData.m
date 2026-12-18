%% Clear workspace
clear
clc

%% Read CSV file and extract required columns
csvfilename = 'ue27_df.csv';
opts = detectImportOptions(csvfilename);
opts.SelectedVariableNames = {'Time', 'IP', 'IP_t1', 'GAS_PRICE', 'GAS_PRICE_t1'};

% Specify the date format explicitly to avoid ambiguity
%opts = setvaropts(opts, 'Time', 'InputFormat', 'yyyyMM/dd'); % Change to 'MM/dd/yyyy' if needed 

% Read the selected columns from CSV
DATA = readtable(csvfilename, opts);

% Convert date column to MATLAB datetime format
Time = datetime(DATA.Time, 'InputFormat', 'yyyy/MM/dd'); 

%% Log
logIP = 100*log(DATA.IP);
logGP = 100*log(DATA.GAS_PRICE);
logIP_t1 = 100*log(DATA.IP_t1);
logGP_t1 = 100*log(DATA.GAS_PRICE_t1);

%% Compute differences between current and previous time step values
Diff_IP = logIP - logIP_t1;
Diff_GP = logGP - logGP_t1;

%% Net Gas Price Increase (NGPI)
% Hamilton (1996) 12-month net increase of the GAS PRICE on p = 100*log(P)
% (netIncrease.m). The previous version applied the transformation to IP
% growth (Diff_IP), which is not a gas-price measure. First 12 months = NaN.
NGPI = netIncrease(DATA.GAS_PRICE, 12);


%% Growth rate

Growth_IP = 100*((DATA.IP -DATA.IP_t1)./DATA.IP_t1);
Growth_GP = 100*((DATA.GAS_PRICE -DATA.GAS_PRICE_t1)./DATA.GAS_PRICE_t1);

logGrowth_IP = 100*(Diff_IP./logIP_t1);
logGrowth_GP = 100*(Diff_GP./logGP_t1);

%

% Extract numerical data
X = [DATA.IP, DATA.IP_t1, DATA.GAS_PRICE, DATA.GAS_PRICE_t1, Diff_IP, Diff_GP, Growth_IP, Growth_GP, logGrowth_IP, logGrowth_GP, NGPI];

% Define variable names
Mnem = {'IP', 'IP_t1', 'GAS_PRICE', 'GAS_PRICE_t1', 'Diff_IP', 'Diff_GP', 'Growth_IP', 'Growth_GP', 'logGrowth_IP', 'logGrowth_GP', 'NGPI'};

% Check data validity
assert(length(Time) == size(X, 1));

% Save data as .mat
save('DataIP_GaR.mat', 'X', 'Time', 'Mnem');
disp('Saved IP_GaR.mat');

%% Save data as CSV
% Combine data into a table
T = table(Time, X(:,1), X(:,2), X(:,3), X(:,4), X(:,5), X(:,6), X(:,7), X(:,8), X(:,9), X(:,10), X(:,11), ...
    'VariableNames', ['Time', Mnem]);
writetable(T, 'DataIP_GaR.csv');
disp('Saved DataIP_GaR.csv');

%%


clear
