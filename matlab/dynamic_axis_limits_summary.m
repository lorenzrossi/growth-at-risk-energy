%% Dynamic Axis Limits Implementation Summary
% This document summarizes all the changes made to MainIPGas.m to implement
% dynamic axis limits for all plots.

%% Helper Functions Added
% Four new helper functions were added to the beginning of MainIPGas.m:

% 1. setDynamicYLim(data, padding_factor)
%    - Sets dynamic y-axis limits based on data range
%    - Default padding: 10%

% 2. setDynamicXLim(data, padding_factor)
%    - Sets dynamic x-axis limits based on data range
%    - Default padding: 10%

% 3. setDynamicAxisLim(data_x, data_y, padding_factor)
%    - Sets both x and y axis limits dynamically
%    - Default padding: 10%

% 4. setDynamicScatterLim(data_x, data_y, padding_factor)
%    - Specialized for scatter plots
%    - Handles NaN values automatically
%    - Default padding: 10%

%% Plots Updated with Dynamic Limits

% 1. Figure 6: Median and Interquartile Range
%    OLD: xlim([1, 8]), ylim([-10, 10])
%    NEW: setDynamicScatterLim(YQ(:, jq75) - YQ(:, jq25), YQ(:, jq50))

% 2. Figure 6: Q5 and Interquartile Range
%    OLD: xlim([1, 15]), ylim([-20, 10])
%    NEW: setDynamicScatterLim(YQ(:, jq75) - YQ(:, jq25), YQ(:, jq05))

% 3. Figure 1: 3D Density Plot
%    OLD: set(gca, 'YLim', [-10, 10])
%    NEW: setDynamicYLim(ResMatch.YY)

% 4. Figure A.1: Location Parameters
%    OLD: ylim([-10, 10])
%    NEW: setDynamicYLim(ResMatch.STpar(:, 1))

% 5. Figure A.1: Scale Parameters
%    OLD: ylim([1, 15])
%    NEW: setDynamicYLim(ResMatch.STpar(:, 2))

% 6. Figure A.2: Shape Parameters
%    OLD: ylim([-20, 20])
%    NEW: setDynamicYLim(ResMatch.STpar(:, 3))

% 7. Figure A.2: Degrees of Freedom
%    OLD: ylim([0, 30])
%    NEW: setDynamicYLim(ResMatch.STpar(:, 4))

% 8. Figure A.3: Mean
%    OLD: ylim([-15, 15])
%    NEW: setDynamicYLim(ResMatch.MeanST)

% 9. Figure A.3: Variance
%    OLD: ylim([0, 50])
%    NEW: setDynamicYLim(ResMatch.VarianceST)

% 10. Figure A.4: Skewness
%     OLD: ylim([-10, 10])
%     NEW: setDynamicYLim(ResMatch.SkewnessST)

% 11. Figure A.4: Kurtosis
%     OLD: ylim([1, 20])
%     NEW: setDynamicYLim(ResMatch.KurtosisST)

% 12. Figure 8: Probability Densities
%     OLD: axis([-15, 15, 0, 0.4])
%     NEW: setDynamicAxisLim(ResMatch.YY, [ResMatch.PST(jt + h, :), ResMatchIPonly.PST(jt + h, :)])

% 13. Figure 9: Conditional Quantiles
%     OLD: ylim([-20, 20])
%     NEW: setDynamicYLim([ResMatch.QST(jt + h, :), ResMatchIPonly.QST(jt + h, :), YQ(jt + h, :)])

% 14. Figure 9: Entropy
%     OLD: ylim([-5, 5])
%     NEW: setDynamicYLim([ResMatch.LeftEntropyST; ResMatch.RightEntropyST])

% 15. Figure 9: Expected Shortfall
%     OLD: ylim([-30, 30])
%     NEW: setDynamicYLim([ResMatch.EsfST; ResMatch.EljST])

% 16. Figure 13: Mean vs Volatility
%     OLD: ylim([1, 10]), xlim([-10, 10])
%     NEW: setDynamicScatterLim(ResMatch.MeanST, sqrt(ResMatch.VarianceST))

% 17. Figure 13: Mean vs Entropy
%     OLD: ylim([-5, 10]), xlim([-10, 10])
%     NEW: setDynamicScatterLim(ResMatch.MeanST, ResMatch.LeftEntropyST)

% 18. Figure 14: Cross-Correlogram Mean vs Volatility
%     OLD: ylim([-5, 10])
%     NEW: setDynamicYLim(XFC)

% 19. Figure 14: Cross-Correlogram Mean vs Entropy
%     OLD: ylim([-5, 10])
%     NEW: setDynamicYLim(XFC)


%% Customization Options

% You can adjust the padding factor for any plot:
% setDynamicYLim(data, 0.05)  % 5% padding (tighter)
% setDynamicYLim(data, 0.20)  % 20% padding (looser)

% You can also modify the helper functions to:
% - Use different padding for different plot types
% - Add minimum/maximum range constraints
% - Use percentile-based limits instead of min/max
% - Add special handling for specific data types

fprintf('Dynamic axis limits successfully implemented for all plots!\n');
fprintf('All hardcoded axis limits have been replaced with dynamic ones.\n');
fprintf('Your plots will now automatically adjust to show all data clearly.\n');



