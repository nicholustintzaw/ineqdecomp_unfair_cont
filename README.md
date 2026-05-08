````markdown
# ineqdecomp_unfair_cont

Survey-weighted decomposition of socioeconomic inequality in **continuous outcomes** using unfair factors within the concentration index (CI) framework.

This Stata program implements a decomposition workflow grounded in:

- World Bank concentration-index decomposition methods  
- Convenient regression and concentration-index theory  
- Survey-weighted estimation  
- Multivariate unfairness ranking  
- VERSE-style contribution reporting and normalization  

The command is designed for continuous outcomes such as:

- women’s empowerment indices  
- dietary diversity scores  
- environmental exposure scores  
- food environment indicators  
- composite vulnerability indices  

---

# Methodological Overview

The decomposition follows the standard additive CI decomposition identity:

\[
CI_y =
\sum_k
\left(
\frac{\beta_k \bar{x}_k}{\mu_y}
\right)
CI_k
+
Residual
\]

where:

- \(CI_y\) = concentration index of the outcome  
- \(\beta_k\) = regression coefficient for unfair factor \(x_k\)  
- \(\bar{x}_k\) = weighted mean of unfair factor \(x_k\)  
- \(\mu_y\) = weighted mean of the outcome  
- \(CI_k\) = concentration index of unfair factor \(x_k\)  

The contribution of each unfair factor is computed as:

\[
Contribution_k = Elasticity_k \times CI_k
\]

with elasticity defined as:

\[
Elasticity_k =
\frac{\beta_k \bar{x}_k}{\mu_y}
\]

---

# Core Features

## 1. Multivariate unfairness ranking

The ranking variable is constructed from the predicted outcome score generated using unfair factors:

```stata
svy: regress outcome unfair_factors
predict rankscore, xb
```

The predicted score is then converted into a weighted fractional rank:

\[
R_i =
\frac{
cumweight_i - 0.5w_i
}{
\sum w_i
}
\]

This produces a multivariate unfairness ranking consistent with the concentration-index framework and `conindex`.

---

## 2. Survey-weighted decomposition

All models are estimated under the active `svyset` design.

The same analytic sample is used consistently for:

- rank estimation  
- regression model  
- outcome CI  
- unfair-factor CIs  
- decomposition calculations  

This avoids inconsistent estimation samples across decomposition components.

---

## 3. Concentration index calculation

The concentration index is calculated using the weighted summation formulation:

\[
CI =
\frac{2}{\mu_y}
\sum
w_i y_i (R_i - 0.5)
\]

This implementation matches the weighted fractional-rank logic used in `conindex`.

---

## 4. Contribution reporting

The program reports:

- signed contributions  
- absolute contributions  
- signed percentage contributions  
- absolute percentage contributions  
- normalized absolute contributions summing to 100%  

The additive decomposition identity is preserved using signed contributions:

\[
CI_y =
\sum Contribution_k + Residual
\]

Normalized absolute shares are intended for visualization and interpretation only.

---

# CI Types

## Relative CI (default)

\[
CI =
\frac{2}{\mu_y}
Cov(y,R)
\]

This is the recommended specification for decomposition because the additive identity holds directly.

---

## Wagstaff correction

\[
CI_W =
\frac{CI}{1-\mu_y}
\]

Included for sensitivity analysis only.

---

## Erreygers correction

\[
CI_E =
\frac{4\mu_y}{b-a}
\times CI
\]

where:

- \(a\) = lower bound of outcome  
- \(b\) = upper bound of outcome  

For outcomes bounded between 0 and 1:

\[
CI_E = 4\mu_y \times CI
\]

---

# Important Assumptions

## Outcome scaling

Continuous outcomes should be:

- non-negative  
- interpretable on a ratio-like scale  
- have positive mean values  

If the outcome contains negative values, recenter before decomposition:

```stata
summ wempo_index, meanonly
gen wempo_index_m0 = wempo_index + abs(r(min))
```

---

## Unfair variables

- Must be numeric  
- Must not use factor-variable notation (`i.var`) inside `unfair()`  
- Should already be analysis-ready  

---

## Survey design

The dataset must already be `svyset` before running the command.

---

# Installation

Place the `.ado` file in your Stata ado path or working directory.

Example:

```stata
do ineqdecomp_unfair_cont.ado
```

---

# Syntax

```stata
ineqdecomp_unfair_cont , ///
    outcome(varname) ///
    unfair(varlist) ///
    wvar(weightvar) ///
    [ citype(relative|wagstaff|erreygers) ///
      clear ]
```

---

# Example

```stata
global X_raw ///
    NationalScore_m0 ///
    logincome ///
    wempo_index_m0 ///
    hfc_distance_1 ///
    hfc_distance_2 ///
    hfc_distance_3 ///
    stratum_1 ///
    resp_highedu_2 ///
    resp_highedu_3 ///
    resp_highedu_4

ineqdecomp_unfair_cont , ///
    outcome(wempo_index_m0) ///
    unfair($X_raw) ///
    wvar(weight_var) ///
    citype(relative) ///
    clear
```

---

# Output Variables

| Variable | Description |
|---|---|
| `elasticity` | Elasticity of unfair factor |
| `var_ci` | Concentration index of unfair factor |
| `contribution` | Signed contribution |
| `contribution_abs` | Absolute contribution |
| `contribution_pct_signed` | Signed percentage contribution |
| `contribution_pct_abs` | Absolute percentage contribution |
| `contribution_pct_norml` | Normalized absolute contribution (%) |
| `outcome_ci` | Concentration index of outcome |
| `status` | Estimated / omitted / residual |
| `note` | Interpretation note |

---

# Interpretation

## Positive contribution

Indicates that the unfair factor contributes to inequality in the same direction as the outcome CI.

---

## Negative contribution

Indicates that the unfair factor offsets inequality.

---

## Residual

Represents unexplained inequality not captured by included unfair factors.

---

# References

## World Bank decomposition framework

O'Donnell O, van Doorslaer E, Wagstaff A, Lindelow M.  
**Analyzing Health Equity Using Household Survey Data**.  
World Bank; 2008.

---

## Concentration index implementation

O'Donnell O, O'Neill S, Van Ourti T, Walsh B.  
`conindex`: Estimation of concentration indices.  
*Stata Journal*. 2016;16(1):112–138.

---

## VERSE project

VERSE Equity Toolkit:

https://github.com/VERSE-Equity/Toolkit-DHS

---

## rineq package

https://cran.r-project.org/web/packages/rineq/index.html

---

# Recommended Usage

## Main decomposition results

Use:

```stata
citype(relative)
```

---

## Sensitivity analyses

Use:

```stata
citype(wagstaff)
citype(erreygers)
```

for bounded-index comparisons only.

---

# Author Notes

This command was developed to support decomposition analyses using:

- multivariate unfairness ranking  
- survey-weighted estimation  
- decomposition-consistent CI calculation  
- interpretable contribution reporting  

The implementation integrates methodological concepts from:

- World Bank decomposition methods  
- convenient regression CI estimation  
- VERSE reporting workflows  
- survey-based health equity analysis  

````
