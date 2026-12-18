% DIAGNOSTIC CODE FOR "CUT" DISTRIBUTIONS
% Add this code after your Step2match_improved calls

%% Check if parameters hit bounds (causes "cut" distributions)
fprintf('\n=== DIAGNOSTIC: Checking for "cut" distribution causes ===\n');

% Check ResMatch parameters
fprintf('ResMatch (IP and Gas Price) parameters:\n');
fprintf('  Location: %.3f (bounds: [-50, 50])', ResMatch.STpar(1));
if abs(ResMatch.STpar(1)) > 45
    fprintf(' ⚠️  NEAR BOUNDS!');
end
fprintf('\n');

fprintf('  Scale: %.3f (bounds: [0, 100])', ResMatch.STpar(2));
if ResMatch.STpar(2) > 90
    fprintf(' ⚠️  NEAR BOUNDS!');
end
fprintf('\n');

fprintf('  Shape: %.3f (bounds: [-50, 50])', ResMatch.STpar(3));
if abs(ResMatch.STpar(3)) > 45
    fprintf(' ⚠️  NEAR BOUNDS!');
end
fprintf('\n');

fprintf('  Degrees of freedom: %.0f\n', ResMatch.STpar(4));

% Check ResMatchIPonly parameters
fprintf('\nResMatchIPonly (IP only) parameters:\n');
fprintf('  Location: %.3f (bounds: [-50, 50])', ResMatchIPonly.STpar(1));
if abs(ResMatchIPonly.STpar(1)) > 45
    fprintf(' ⚠️  NEAR BOUNDS!');
end
fprintf('\n');

fprintf('  Scale: %.3f (bounds: [0, 100])', ResMatchIPonly.STpar(2));
if ResMatchIPonly.STpar(2) > 90
    fprintf(' ⚠️  NEAR BOUNDS!');
end
fprintf('\n');

fprintf('  Shape: %.3f (bounds: [-50, 50])', ResMatchIPonly.STpar(3));
if abs(ResMatchIPonly.STpar(3)) > 45
    fprintf(' ⚠️  NEAR BOUNDS!');
end
fprintf('\n');

fprintf('  Degrees of freedom: %.0f\n', ResMatchIPonly.STpar(4));

%% Check quantile matching quality
fprintf('\nQuantile matching quality:\n');
target_quantiles = [0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95];
QQ = ResMatch.QQ;

for i = 1:length(target_quantiles)
    target_q = target_quantiles(i);
    [~, idx] = min(abs(QQ - target_q));
    fitted_q = QQ(idx);
    fprintf('  Target %.2f -> Fitted %.3f (diff: %.4f)\n', target_q, fitted_q, abs(target_q - fitted_q));
end

%% Recommendations based on results
fprintf('\n=== RECOMMENDATIONS ===\n');

if any(abs(ResMatch.STpar([1,3])) > 45) || ResMatch.STpar(2) > 90
    fprintf('⚠️  PARAMETERS NEAR BOUNDS DETECTED!\n');
    fprintf('   → Try wider parameter bounds in QuantilesInterpolation_improved.m\n');
    fprintf('   → Use more extreme quantiles (0.01, 0.99)\n');
    fprintf('   → Increase grid range to [-50, 50]\n');
end

if ResMatch.STpar(4) < 3
    fprintf('⚠️  LOW DEGREES OF FREEDOM DETECTED!\n');
    fprintf('   → This can cause "cut" distributions\n');
    fprintf('   → Consider constraining df >= 3 in QuantilesInterpolation_improved.m\n');
end

if any(abs(target_quantiles - QQ) > 0.01)
    fprintf('⚠️  QUANTILE MATCHING ISSUES DETECTED!\n');
    fprintf('   → Quantiles not being matched properly\n');
    fprintf('   → Check QQ vector in your main file\n');
end

fprintf('\n=== END DIAGNOSTIC ===\n');

