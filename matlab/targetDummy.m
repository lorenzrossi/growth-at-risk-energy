function Dh = targetDummy(D, h, averaged)
%% targetDummy: dummy regressor for (conditioning t, target t+h) pairs
%
% D is a T-by-1 logical vector of flagged calendar months (covidDummy.m).
% Returns a (T-h)-by-1 double vector aligned with Zh = Z(1:end-h,:):
%   averaged = true  (target = mean of y(t+1..t+h)): 1 if ANY month in
%                     t+1..t+h is flagged
%   averaged = false (target = y(t+h)):              1 if month t+h is flagged
% The dummy absorbs the flagged outcomes when estimating the coefficients.
% Fitted (ex-ante) quantiles are computed with the dummy set to 0, since it
% is not known at the conditioning date.
D = logical(D(:));
T = numel(D);
Dh = zeros(T - h, 1);
for i = 1:(T - h)
    if averaged
        Dh(i) = any(D((i + 1):(i + h)));
    else
        Dh(i) = D(i + h);
    end
end
end
