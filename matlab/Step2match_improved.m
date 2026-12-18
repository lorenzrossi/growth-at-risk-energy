function Res = Step2match_improved(YQ,YQunc,QQ,varargin)
%% Step2match_improved: Enhanced version with configurable parameters
%
% This is an improved version of Step2match with configurable parameters
% for better fitting of skewed t-distributions.

%% Parse optional parameters
p = inputParser;
addParameter(p, 'Qmatch', [], @isnumeric);  % [] = all levels in QQ (5,10,...,95)
addParameter(p, 'df_range', 2:20, @isnumeric);  % e.g. 5:20 only as a robustness check
addParameter(p, 'alpha', 0.05, @isnumeric);
addParameter(p, 'delta1', 0.001, @isnumeric);  % ES integration step (was 0.01)
addParameter(p, 'delta', 0.1, @isnumeric);
addParameter(p, 'YY_range', [-30, 30], @isnumeric);  % was [-20, 20], which cut off April 2020
addParameter(p, 'use_improved_interpolation', true, @islogical);
addParameter(p, 'display_progress', true, @islogical);
parse(p, varargin{:});

Qmatch = p.Results.Qmatch;
if isempty(Qmatch), Qmatch = QQ; end
df_range = p.Results.df_range;
alpha = p.Results.alpha;
delta1 = p.Results.delta1;
delta = p.Results.delta;
YY_range = p.Results.YY_range;
use_improved_interpolation = p.Results.use_improved_interpolation;
display_progress = p.Results.display_progress;

% Find the location of the median in QQ
[~,jq50] = min(abs(QQ-.50));

% Grid of points to evaluate skewed t-density
YY = [YY_range(1):delta:YY_range(2)];

%% Fit skewed t-distribution to unconditional quantiles
qqTarg = YQunc;
if use_improved_interpolation
    [lcn,scn,shn,dfn] = QuantilesInterpolation_improved(qqTarg,QQ,[],[],[],Qmatch,df_range);
else
    [lcn,scn,shn,dfn] = QuantilesInterpolation(qqTarg,QQ);
end

PSTunc   = dskt(YY,lcn,scn,shn,dfn);
QSTunc   = qskt(QQ,lcn,scn,shn,dfn);
STparunc = [lcn scn shn dfn];

%% Fit skewed t-distribution to conditional quantiles
% Initialize matrices to store output
PST            = NaN(size(YQ,1),length(YY));
QST            = NaN(size(YQ));
STpar          = NaN(size(YQ,1),4);
MeanST         = NaN(size(YQ,1),1);
VarianceST     = NaN(size(YQ,1),1);
SkewnessST     = NaN(size(YQ,1),1);
KurtosisST     = NaN(size(YQ,1),1);
LeftEntropyST  = NaN(size(YQ,1),1);
RightEntropyST = NaN(size(YQ,1),1);
EsfST          = NaN(size(YQ,1),1);
EljST          = NaN(size(YQ,1),1);
GaRST          = NaN(size(YQ,1),1);   % alpha quantile (Growth-at-Risk)
MedianST       = NaN(size(YQ,1),1);
RangeST        = NaN(size(YQ,1),1);   % Q(1-alpha) - Q(alpha), e.g. Q95 - Q05
IQRST          = NaN(size(YQ,1),1);   % Q75 - Q25
KelleyST       = NaN(size(YQ,1),1);   % Kelley skewness
TailWeightST   = NaN(size(YQ,1),1);   % (Q95 - Q05) / (Q75 - Q25)

% Fit skewed t-distribution for each observation
for jt = 1:size(YQ,1)
    % Target quantiles, for observation jt
    qqTarg = YQ(jt,:);
    
    % Display progress message
    if display_progress && mod(jt,12)==0
        disp(['Now matching quantile function for observation ',...
              num2str(jt),' (out of a total of ',num2str(size(YQ,1)),')'])
    end
    
    if ~any(isnan(qqTarg))
        
        % Use improved interpolation if requested
        if use_improved_interpolation
            [lc,sc,sh,df]  = QuantilesInterpolation_improved(qqTarg,QQ,[],[],[],Qmatch,df_range);
        else
            [lc,sc,sh,df]  = QuantilesInterpolation(qqTarg,QQ);
        end
        
        % Compute PDF and CDF for fitted distribution
        PST(jt,:)   = dskt(YY,lc,sc,sh,df);
        QST(jt,:)   = qskt(QQ,lc,sc,sh,df);
        STpar(jt,:) = [lc sc sh df];
        
        % Quantile-based measures of the fitted distribution. Unlike the
        % moments they exist for every df > 0, so they are the measures to
        % report (as in Adrian, Boyarchenko and Giannone, 2019):
        %   Kelley skewness = (Q95 + Q05 - 2*Q50) / (Q95 - Q05), in [-1, 1],
        %                     0 for a symmetric distribution
        %   tail weight     = (Q95 - Q05) / (Q75 - Q25), 2.44 for a normal
        qa = qskt([alpha 0.25 0.50 0.75 1-alpha], lc, sc, sh, df);
        GaRST(jt,:)        = qa(1);
        MedianST(jt,:)     = qa(3);
        RangeST(jt,:)      = qa(5) - qa(1);
        IQRST(jt,:)        = qa(4) - qa(2);
        KelleyST(jt,:)     = (qa(5) + qa(1) - 2*qa(3)) / (qa(5) - qa(1));
        TailWeightST(jt,:) = (qa(5) - qa(1)) / (qa(4) - qa(2));

        % Moments (kept for reference only; NaN where they do not exist)
        % Moments from the analytical skew-t cumulants (Azzalini & Capitanio,
        % 2003) instead of sums over the truncated grid YY. The k-th moment
        % exists only for df > k: variance needs df > 2, skewness df > 3,
        % kurtosis df > 4. Moments that do not exist are set to NaN.
        nCum = min(4, df - 1);
        cum = skt_cumulants(lc, sc, sh, df, nCum);
        MeanST(jt,:) = cum(1);
        if nCum >= 2, VarianceST(jt,:) = cum(2); end
        if nCum >= 3, SkewnessST(jt,:) = cum(3) / cum(2)^(3/2); end
        if nCum >= 4, KurtosisST(jt,:) = cum(4) / cum(2)^2 + 3; end   % raw (non-excess) kurtosis
        
        % Compute left/right entropy and expected shortfall/longrise for
        % fitted distribution
        % Grid points where the fitted density underflows to 0 contribute
        % 0 (0*log 0 = 0); without the mask they give 0*(-Inf) = NaN.
        m = (YY < QST(jt,jq50)) & (PST(jt,:) > 0);
        LeftEntropyST(jt,:) = -sum((log(PSTunc(m)) - log(PST(jt,m))) .* PST(jt,m) * delta);
        
        m = (YY > QST(jt,jq50)) & (PST(jt,:) > 0);
        RightEntropyST(jt,:) = -sum((log(PSTunc(m)) - log(PST(jt,m))) .* PST(jt,m) * delta);
        
        % ES_alpha = (1/alpha) * integral_0^alpha Q(p) dp, midpoint rule with
        % step delta1 (the old right-endpoint sum skipped (0, delta1) and was
        % biased towards zero).
        pES = (delta1/2):delta1:alpha;
        qqTemp = qskt(pES, STpar(jt,1), STpar(jt,2), STpar(jt,3), STpar(jt,4));
        EsfST(jt,:) = 1/alpha * sum(qqTemp * delta1);
        
        qqTemp = qskt(1 - pES, STpar(jt,1), STpar(jt,2), STpar(jt,3), STpar(jt,4));
        EljST(jt,:) = 1/alpha * sum(qqTemp * delta1);
    end
end

%% Store all results in struct Res
Res.PST            = PST;
Res.QST            = QST;
Res.STpar          = STpar;
Res.MeanST         = MeanST;
Res.VarianceST     = VarianceST;
Res.SkewnessST     = SkewnessST;
Res.KurtosisST     = KurtosisST;
Res.LeftEntropyST  = LeftEntropyST;
Res.RightEntropyST = RightEntropyST;
Res.EsfST          = EsfST;
Res.EljST          = EljST;
Res.GaRST          = GaRST;
Res.MedianST       = MedianST;
Res.RangeST        = RangeST;
Res.IQRST          = IQRST;
Res.KelleyST       = KelleyST;
Res.TailWeightST   = TailWeightST;
Res.Qmatch         = Qmatch;
Res.df_range       = df_range;
Res.YY             = YY;

Res.PSTunc   = PSTunc;
Res.QSTunc   = QSTunc;
Res.STparunc = STparunc;



