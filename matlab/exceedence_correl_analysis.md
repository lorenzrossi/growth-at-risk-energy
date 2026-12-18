# Analysis of `exceedence_correl` Function

## Theoretical Definition (Ang & Chen, 2002)

**Exceedence Correlation:**
- **Upper tail**: ρ⁺(q) = Corr(X, Y | X > vₓ(q), Y > vᵧ(q))
- **Lower tail**: ρ⁻(q) = Corr(X, Y | X < vₓ(1-q), Y < vᵧ(1-q))

Where:
- vₓ(q) = quantile(X, q) - the q-th quantile of X
- vᵧ(q) = quantile(Y, q) - the q-th quantile of Y
- q ∈ [0.5, 1] for upper tail, q ∈ [0, 0.5] for lower tail

## Implementation Analysis

### ✅ **CORRECT Aspects:**

1. **Threshold Definition (Lines 37-38, 57-58):**
   - Upper tail: `X >= quantile(X, qc(jj))` AND `Y >= quantile(Y, qc(jj))` ✓
   - Lower tail: `X <= quantile(X, 1-qc(jj))` AND `Y <= quantile(Y, 1-qc(jj))` ✓
   - Uses separate quantiles for X and Y, which is standard practice ✓

2. **Correlation Calculation:**
   - Uses `corrcoef12` which computes Pearson correlation ✓
   - Calculates correlation only on filtered tail data ✓

3. **Symmetry Construction (Line 45):**
   - Creates symmetric quantile vector: `[qc2; 1-qc2]` ✓
   - Ensures lower and upper tails are symmetric ✓

4. **Test Statistic (Hong, Tu, Zhou 2003):**
   - Computes difference: `rhodiff = ρ⁺ - ρ⁻` ✓
   - Uses Newey-West HAC covariance estimator ✓
   - Chi-squared test statistic: `T * rhodiff' * inv(Ω) * rhodiff` ✓

### ❌ **CRITICAL BUG Found:**

**Location: Lines 51, 56-58**

**Problem:**
```matlab
q = qc1(end/2+1:end);  % Line 51: Extract filtered upper quantiles
k = length(q);          % Line 53: k = length of filtered quantiles
for jj = 1:k            % Line 56: Loop over filtered quantiles
    temp1 = find( (X<=quantile(X,1-qc(jj))).*(Y<=quantile(Y,1-qc(jj))) );  % Line 57: BUG!
    temp2 = find( (X>=quantile(X,qc(jj))).*(Y>=quantile(Y,qc(jj))) );      % Line 58: BUG!
```

**Issue:**
- `q` contains the **filtered** quantiles (after removing those with insufficient data)
- `qc` is the **original input** quantile vector
- The loop uses `qc(jj)` but should use `q(jj)`
- If quantiles were filtered out, `qc(jj)` may reference the wrong quantile or an out-of-bounds index

**Example:**
- Input: `qc = [0.5, 0.6, 0.7, 0.8, 0.9, 0.95]`
- After filtering (if 0.6 and 0.8 have insufficient data): `q = [0.5, 0.7, 0.9, 0.95]`
- Loop: `jj = 1:4`
- Current code uses: `qc(1)=0.5`, `qc(2)=0.6` ❌ (filtered out!), `qc(3)=0.7`, `qc(4)=0.8` ❌ (filtered out!)
- Should use: `q(1)=0.5`, `q(2)=0.7`, `q(3)=0.9`, `q(4)=0.95` ✓

### ⚠️ **POTENTIAL ISSUES:**

1. **Index Mismatch in Output (Line 60):**
   - `out1(end+1-jj,1)` assumes symmetric structure
   - If quantiles were filtered asymmetrically, this indexing may be incorrect

2. **Quantile Selection Logic (Lines 46-50):**
   - Complex logic for handling median (0.5) quantile
   - May create duplicate or missing quantiles in `qc1`

3. **Minimum Data Requirement:**
   - Requires at least 3 observations per tail (line 39)
   - May be too restrictive for small samples
   - Could lead to loss of extreme quantile information

4. **Standardization in Test Statistic (Lines 63-66):**
   - Standardizes using tail-specific means and std devs
   - This is correct for the Hong-Tu-Zhou test statistic
   - But should verify against the original paper

## Recommendations

### **Fix Required:**

Change lines 57-58 from:
```matlab
temp1 = find( (X<=quantile(X,1-qc(jj))).*(Y<=quantile(Y,1-qc(jj))) );
temp2 = find( (X>=quantile(X,qc(jj))).*(Y>=quantile(Y,qc(jj))) );
```

To:
```matlab
temp1 = find( (X<=quantile(X,1-q(jj))).*(Y<=quantile(Y,1-q(jj))) );
temp2 = find( (X>=quantile(X,q(jj))).*(Y>=quantile(Y,q(jj))) );
```

And update line 73-74 similarly:
```matlab
xi(:,jj) = T/size(temp2,1)*(x1plus.*x2plus - corrcoef12(X(temp2),Y(temp2))).*( (X>=quantile(X,q(jj))).*(Y>=quantile(Y,q(jj))) ) - ...
    T/size(temp1,1)*(x1minus.*x2minus - corrcoef12(X(temp1),Y(temp1))).*( (X<=quantile(X,1-q(jj))).*(Y<=quantile(Y,1-q(jj))) );
```

## Conclusion

**Theoretical Basis: ✅ CORRECT**
- Implementation follows Ang & Chen (2002) definition
- Uses appropriate quantile-based thresholds
- Test statistic follows Hong, Tu, Zhou (2003)

**Implementation: ⚠️ HAS BUG**
- Critical indexing bug: uses `qc(jj)` instead of `q(jj)`
- May produce incorrect results if quantiles are filtered
- Needs immediate fix

**Impact:**
- If no quantiles are filtered → works correctly by accident
- If quantiles are filtered → produces incorrect exceedence correlations
- Severity: **HIGH** - affects core functionality

