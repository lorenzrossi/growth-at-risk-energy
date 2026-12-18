%%

clear
clc 

oil_csv = 'oil_only.csv';

opts = detectImportOptions(oil_csv);
opts.SelectedVariableNames = {'Date', 'BRENT_PRICE', 'BRENT_PRICE_t1', 'OilNewsShock', 'OilSurprise'};

% Specify the date format explicitly to avoid ambiguity
%opts = setvaropts(opts, 'Time', 'InputFormat', 'yyyyMM/dd'); % Change to 'MM/dd/yyyy' if needed 

% Read the selected columns from CSV
OIL_DATA = readtable(oil_csv, opts);

% Convert date column to MATLAB datetime format
Time = datetime(OIL_DATA.Date, 'InputFormat', 'yyyy/MM/dd'); 

logBP = 100*log(OIL_DATA.BRENT_PRICE);
logBP_t1 = 100*log(OIL_DATA.BRENT_PRICE_t1);

Diff_BP = logBP - logBP_t1;

%% Extract numerical data
X = [OIL_DATA.BRENT_PRICE, OIL_DATA.BRENT_PRICE_t1, logBP, logBP_t1, Diff_BP, OIL_DATA.OilNewsShock, OIL_DATA.OilSurprise];

% Define variable names
Mnem = {'BRENT_PRICE', 'BRENT_PRICE_t1', 'logBP', 'logBP_t1', 'Diff_BP', 'OilNewsShock', 'OilSurprise'};

% Check data validity
assert(length(Time) == size(X, 1));

% Save data as .mat
save('DataOIL.mat', 'X', 'Time', 'Mnem');
disp('Saved OIL.mat');

%% Save data as CSV
% Combine data into a table
T = table(Time, X(:,1), X(:,2), X(:,3), X(:,4), X(:,5), X(:,6), X(:,7),  ...
    'VariableNames', ['Time', Mnem]);
writetable(T, 'DataOIL.csv');
disp('Saved DataOIL.csv');

%%


clear

