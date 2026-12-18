# Guide: Skewness and Shape Parameter in Skewed t-Distribution

## Your IPI Data Characteristics

- **Skewness**: -0.7192 (negative = left-skewed)
- **Kurtosis**: 8.7176 (high = heavy tails, fat tails)

## Understanding the Shape Parameter

In the skewed t-distribution (Azzalini & Capitanio, 2003), the **shape parameter** (`sh` or `shape`) controls the asymmetry:

- **Negative shape** → Left skew (tail on the left, matches your data)
- **Positive shape** → Right skew (tail on the right)
- **Zero shape** → Symmetric (standard t-distribution)
- **Magnitude** → Degree of skewness (larger absolute value = more skewed)

## Relationship Between Skewness and Shape Parameter

The relationship is **non-linear** and depends on the degrees of freedom (`df`):

For typical `df` values (5-20):
- **Rough approximation**: `shape ≈ skewness × (2 to 3)`
- For your skewness of -0.7192: `shape ≈ -1.4 to -2.2`

However, this is only approximate. The exact relationship involves:
- Degrees of freedom (`df`)
- Scale parameter (`sc`)
- Location parameter (`lc`)

## Recommended Shape Parameter Ranges

Based on your skewness of **-0.7192**:

### Conservative Approach (Mild Skew)
- **Range**: `sh ∈ [-2, -0.5]`
- **Rationale**: Captures moderate left skew
- **Use when**: You want stable, conservative estimates

### Moderate Approach (Medium Skew)
- **Range**: `sh ∈ [-3, -1.5]`
- **Rationale**: Matches your observed skewness more closely
- **Use when**: You want to capture the observed asymmetry

### Aggressive Approach (Strong Skew)
- **Range**: `sh ∈ [-5, -2]`
- **Rationale**: Accounts for potential time-varying skewness
- **Use when**: You want to capture extreme tail behavior

## Best Practice Recommendation

Given your data:
1. **Start with**: `sh ∈ [-2.5, -1.5]` (moderate range)
2. **Let the optimization find the best fit**: The `QuantilesInterpolation_improved` function will optimize this automatically
3. **Check the fitted values**: After fitting, examine `STpar(:,3)` (the shape parameter column) to see what values the optimization chose

## Why Let Optimization Decide?

The `QuantilesInterpolation_improved` function:
- Optimizes `sh` along with `lc`, `sc`, and `df`
- Matches multiple quantiles (5th, 10th, 25th, 50th, 75th, 90th, 95th)
- Finds the best combination that fits your data

The optimization will naturally find shape parameters that:
- Match your observed skewness
- Fit the quantile structure
- Account for the high kurtosis (heavy tails)

## Rolling Skewness Analysis

The `AnalyzeIPISkewness.m` script computes:
- Rolling 12-month skewness (1-step ahead)
- Distribution of skewness over time
- Time-varying patterns

This helps you understand:
- Whether skewness is constant or time-varying
- What range of shape parameters might be needed
- Whether the distribution changes over time

## Key Takeaway

**You don't need to manually set the shape parameter!**

The `QuantilesInterpolation_improved` function will automatically find the optimal shape parameter that:
1. Matches your quantiles
2. Captures the observed skewness (-0.7192)
3. Accounts for the high kurtosis (8.7176)

The wide bounds in `QuantilesInterpolation_improved` (`LB = [-100, 0, -100]`, `UB = [100, 200, 100]`) ensure the optimization can find the best value.

## Expected Shape Parameter Values

Based on your skewness, expect fitted shape parameters in the range:
- **Most observations**: `sh ∈ [-3, -1]`
- **Extreme periods**: `sh ∈ [-5, -3]` or `sh ∈ [-1, 0]`
- **Average**: `sh ≈ -2` (roughly)

These will be automatically determined by the optimization process.









