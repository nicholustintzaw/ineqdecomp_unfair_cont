capture program drop ineqdecomp_unfair_cont
program define ineqdecomp_unfair_cont, rclass
    version 17.0

    /******************************************************************
    ineqdecomp_unfair_cont
    -------------------------------------------------------------------
    Purpose
      Decompose inequality in a continuous outcome using unfair factors
      within a concentration index (CI) framework.

    Core design
      1. Detect omitted / non-estimable unfair variables
      2. Build one fixed common analytic sample
      3. Construct unfairness rank from predicted outcome score and
         convert to weighted fractional rank (conindex-consistent)
      4. Estimate coefficients from survey-weighted linear regression
      5. Compute elasticity using observed mean outcome (WB-style)
      6. Compute factor CI using weighted summation formula:
           - relative CI (default, used for decomposition)
           - wagstaff (sensitivity only)
           - erreygers (sensitivity only)
      7. Compute signed contributions
      8. Report:
           - signed contribution
           - absolute percentage contribution
           - normalized absolute percentage contribution
      9. Report omitted variables separately

    Methodological rationale
      This program is the continuous-outcome analogue of
      ineqdecomp_unfair.

      (a) Ranking variable:
          The inequality ranking variable is created from the predicted
          value of the outcome using unfair factors, and then converted
          into a weighted fractional rank:

              R_i = (cum_weight_i - 0.5*w_i) / total_weight

      (b) Elasticity:
          Elasticities are computed using coefficients from
          survey-weighted linear regression:

              elasticity_x = (beta_x * mean(x)) / mean(y)

      (c) Contributions:
          Signed contributions are retained for the decomposition identity:

              CI_y = sum(contribution_x) + residual

          where:

              contribution_x = elasticity_x * CI_x

          Absolute normalized contributions are provided only for
          reporting and visualization.

      (d) CI calculation:
          The concentration index is computed using:

              CI = (2 / mean(y)) * sum[w_i * y_i * (R_i - 0.5)]

      (e) Common analytic sample:
          The same analytic sample is used for:
              - rank model
              - final regression model
              - outcome mean
              - unfair-factor means
              - outcome CI
              - unfair-factor CI

      (f) CI type and interpretation:
          Relative CI is the main decomposition scale. Wagstaff and
          Erreygers are included only as sensitivity checks.

    Important assumptions
      - The data must already be svyset before running the program.
      - unfair() should contain analysis-ready numeric variables.
      - Do not use factor-variable notation such as i.var in unfair().
      - The continuous outcome should be non-negative and have a
        positive mean for meaningful CI interpretation.
      - If the outcome contains negative values, create a recentered
        version before running this program.

    Output
      The resulting dataset is left in memory only if clear is specified.
      Otherwise, the original dataset is restored after returning scalars
      and macros in r().

    ******************************************************************/

    syntax , ///
        OUTcome(varname numeric) ///
        UNFair(varlist numeric) ///
        WVAR(varname numeric) ///
        [ CIType(string) ///
          CLEAR ]

    *---------------------------------------------------------------*
    * 0. Default options and basic checks
    *---------------------------------------------------------------*
    if "`citype'" == "" local citype relative
    local citype = lower("`citype'")

    if !inlist("`citype'", "relative", "wagstaff", "erreygers") {
        di as error "citype() must be relative, wagstaff, or erreygers"
        exit 198
    }

    marksample touse, strok

    tempvar analytic rankscore rank esample_rank esample_reg ///
            wnorm cumw wtmp obsid rcenter prod
    tempfile resultsfile finalout

    *---------------------------------------------------------------*
    * 1. Initial omission / collinearity check
    *    Use survey-weighted linear regression for continuous outcome.
    *---------------------------------------------------------------*
    quietly svy if `touse': regress `outcome' `unfair'

    matrix b0 = e(b)
    local terms : colnames b0

    local X_keep
    foreach term of local terms {
        if "`term'" == "_cons" continue

        capture noisily _ms_parse_parts `term'
        if !_rc {
            if r(omit) == 1 continue
            if r(base) == 1 continue
        }

        local X_keep `X_keep' `term'
    }

    local X_drop
    foreach x of local unfair {
        local found = 0
        foreach k of local X_keep {
            if "`x'" == "`k'" local found = 1
        }
        if `found' == 0 local X_drop `X_drop' `x'
    }

    if "`X_keep'" == "" {
        di as error "No estimable unfair variables remained after omission checks."
        exit 498
    }

    *---------------------------------------------------------------*
    * 2. Build a single common analytic sample
    *---------------------------------------------------------------*
    gen byte `analytic' = `touse'
    markout `analytic' `outcome' `X_keep' `wvar'

    quietly count if `analytic'
    if r(N) == 0 {
        di as error "No observations remain in the common analytic sample."
        exit 498
    }

    *---------------------------------------------------------------*
    * 3. Build unfairness rank from survey-weighted predicted score
    *    For continuous outcomes, rankscore is the linear prediction xb.
    *---------------------------------------------------------------*
    gen long `obsid' = _n

    quietly svy if `analytic': regress `outcome' `X_keep'
    gen byte `esample_rank' = e(sample)
    quietly predict double `rankscore' if e(sample), xb

    * Defensive check
    quietly count if `analytic' & `esample_rank' != 1
    if r(N) > 0 {
        di as error "Rank model estimation sample does not fully match the common analytic sample."
        exit 498
    }

    * Weighted fractional rank, conindex-style
    quietly summarize `wvar' if `analytic', meanonly
    scalar total_w = r(sum)

    if total_w <= 0 | missing(total_w) {
        di as error "Total analytic sample weight is zero or missing."
        exit 498
    }

    gen double `wtmp' = cond(`analytic', `wvar', 0)

    sort `rankscore' `obsid'
    gen double `cumw' = sum(`wtmp')

    gen double `rank' = (`cumw' - 0.5*`wvar') / total_w if `analytic'

    sort `obsid'

    gen double `wnorm'   = `wvar' / total_w if `analytic'
    gen double `rcenter' = `rank' - 0.5 if `analytic'

    *---------------------------------------------------------------*
    * 4. Final survey-weighted regression for coefficients
    *---------------------------------------------------------------*
    quietly svy if `analytic': regress `outcome' `X_keep'
    gen byte `esample_reg' = e(sample)

    quietly count if `analytic' & `esample_reg' != 1
    if r(N) > 0 {
        di as error "Final regression sample does not fully match the common analytic sample."
        exit 498
    }

    matrix b = e(b)

    *---------------------------------------------------------------*
    * 5. Outcome mean and outcome CI
    *---------------------------------------------------------------*
    quietly summarize `outcome' if `analytic' [aw=`wvar'], meanonly
    scalar mu_y  = r(mean)
    scalar min_y = r(min)
    scalar max_y = r(max)

    if abs(mu_y) < 1e-12 {
        di as error "Mean of outcome is zero or too close to zero."
        exit 498
    }

    if mu_y < 0 {
        di as error "Outcome mean is negative. Recenter the outcome before CI decomposition."
        exit 498
    }

    gen double `prod' = `wnorm' * `outcome' * `rcenter' if `analytic'
    quietly summarize `prod' if `analytic', meanonly
    scalar CI_rel_y = 2 * r(sum) / mu_y
    drop `prod'

    if "`citype'" == "relative" {
        scalar CI_y = CI_rel_y
    }
    else if "`citype'" == "wagstaff" {
        if abs(1 - mu_y) < 1e-12 {
            di as error "Wagstaff correction undefined because mean(outcome)=1."
            exit 498
        }
        scalar CI_y = CI_rel_y / (1 - mu_y)
    }
    else if "`citype'" == "erreygers" {
        if abs(max_y - min_y) < 1e-12 {
            di as error "Erreygers correction undefined because outcome has zero range."
            exit 498
        }
        scalar CI_y = CI_rel_y * (4 * mu_y / (max_y - min_y))
    }

    if abs(CI_y) < 1e-12 {
        di as error "Outcome CI is zero or too close to zero; percentage contributions undefined."
        exit 498
    }

    *---------------------------------------------------------------*
    * 6. Initialize result posting structure
    *---------------------------------------------------------------*
    tempname posth
    postfile `posth' ///
        int order_id ///
        str40 var ///
        str18 status ///
        double elasticity ///
        double var_ci ///
        double contribution ///
        double contribution_abs ///
        double contribution_pct_signed ///
        double contribution_pct_abs ///
        double outcome_ci ///
        using `resultsfile', replace

    scalar unfair_sum = 0

    *---------------------------------------------------------------*
    * 7. Loop over retained unfair variables
    *---------------------------------------------------------------*
    local i = 1
    foreach x of local X_keep {

        capture scalar beta_x = b[1,"`x'"]
        if _rc {
            di as error "Could not extract coefficient for variable `x'."
            di as error "Check variable naming and confirm unfair() contains analysis-ready numeric variables."
            exit 498
        }

        quietly summarize `x' if `analytic' [aw=`wvar'], meanonly
        scalar mu_x  = r(mean)
        scalar min_x = r(min)
        scalar max_x = r(max)

        if abs(mu_x) < 1e-12 {
            scalar elas_x = .
            scalar CI_x   = .
            scalar con_x  = .
            scalar cona_x = .
            scalar pcts_x = .
            scalar pcta_x = .
        }
        else {
            * Elasticity: linear model coefficient version
            scalar elas_x = (beta_x * mu_x) / mu_y

            * Relative CI of unfair factor
            tempvar prodx
            gen double `prodx' = `wnorm' * `x' * `rcenter' if `analytic'
            quietly summarize `prodx' if `analytic', meanonly
            scalar CI_rel_x = 2 * r(sum) / mu_x
            drop `prodx'

            * Apply selected CI correction to unfair factor
            if "`citype'" == "relative" {
                scalar CI_x = CI_rel_x
            }
            else if "`citype'" == "wagstaff" {
                if abs(1 - mu_x) < 1e-12 {
                    scalar CI_x = .
                }
                else {
                    scalar CI_x = CI_rel_x / (1 - mu_x)
                }
            }
            else if "`citype'" == "erreygers" {
                if abs(max_x - min_x) < 1e-12 {
                    scalar CI_x = .
                }
                else {
                    scalar CI_x = CI_rel_x * (4 * mu_x / (max_x - min_x))
                }
            }

            if missing(CI_x) {
                scalar con_x  = .
                scalar cona_x = .
                scalar pcts_x = .
                scalar pcta_x = .
            }
            else {
                scalar con_x  = elas_x * CI_x
                scalar cona_x = abs(con_x)
                scalar pcts_x = 100 * (con_x / CI_y)
                scalar pcta_x = abs(pcts_x)

                scalar unfair_sum = unfair_sum + con_x
            }
        }

        post `posth' ///
            (`i') ///
            ("`x'") ///
            ("estimated") ///
            (elas_x) ///
            (CI_x) ///
            (con_x) ///
            (cona_x) ///
            (pcts_x) ///
            (pcta_x) ///
            (CI_y)

        local ++i
    }

    *---------------------------------------------------------------*
    * 8. Add omitted / dropped unfair variables to output
    *---------------------------------------------------------------*
    foreach x of local X_drop {
        post `posth' ///
            (`i') ///
            ("`x'") ///
            ("omitted") ///
            (.) ///
            (.) ///
            (.) ///
            (.) ///
            (.) ///
            (.) ///
            (CI_y)
        local ++i
    }

    *---------------------------------------------------------------*
    * 9. Residual from signed decomposition
    *---------------------------------------------------------------*
    scalar residual_signed = CI_y - unfair_sum
    scalar residual_abs    = abs(residual_signed)
    scalar residual_pct_signed = 100 * (residual_signed / CI_y)
    scalar residual_pct_abs    = abs(residual_pct_signed)

    post `posth' ///
        (`i') ///
        ("Residual") ///
        ("residual") ///
        (.) ///
        (.) ///
        (residual_signed) ///
        (residual_abs) ///
        (residual_pct_signed) ///
        (residual_pct_abs) ///
        (CI_y)

    postclose `posth'

    *---------------------------------------------------------------*
    * 10. Finalize result dataset
    *---------------------------------------------------------------*
    quietly count if `analytic'
    local n_analytic = r(N)

    preserve
        use `resultsfile', clear
        sort order_id

        gen n_analytic = `n_analytic'

        egen contribution_pct_tot_abs = total(contribution_pct_abs)

        gen contribution_pct_norml = 100 * contribution_pct_abs / contribution_pct_tot_abs ///
            if !missing(contribution_pct_abs)

        gen note = ""
        replace note = "Estimated unfair factor" if status == "estimated"
        replace note = "Dropped from model due to omission/base/collinearity" if status == "omitted"
        replace note = "Residual from signed decomposition" if status == "residual"

        label var var                       "Unfair factor variable name"
        label var status                    "Estimation status"
        label var n_analytic                "Number of observations in common analytic sample"
        label var elasticity                "Elasticity"
        label var var_ci                    "Concentration index of unfair factor"
        label var contribution              "Signed contribution"
        label var contribution_abs          "Absolute contribution"
        label var contribution_pct_signed   "Signed percentage contribution"
        label var contribution_pct_abs      "Absolute percentage contribution"
        label var contribution_pct_tot_abs  "Total absolute percentage contribution"
        label var contribution_pct_norml    "Normalized absolute percentage contribution"
        label var outcome_ci                "Concentration index of outcome"
        label var note                      "Interpretation note"

        order order_id var status n_analytic elasticity var_ci contribution contribution_abs ///
              contribution_pct_signed contribution_pct_abs contribution_pct_tot_abs ///
              contribution_pct_norml outcome_ci note

        count if status == "estimated"
        return scalar n_estimated = r(N)

        count if status == "omitted"
        return scalar n_omitted = r(N)

        return scalar n_analytic   = `n_analytic'
        return scalar outcome_ci   = CI_y
        return scalar outcome_mean = mu_y
        return scalar explained_sum = unfair_sum
        return scalar residual     = residual_signed
        return scalar residual_abs = residual_abs
        return local unfair_kept   "`X_keep'"
        return local unfair_dropped "`X_drop'"
        return local citype        "`citype'"

        save `finalout', replace
    restore

    if "`clear'" != "" {
        use `finalout', clear
    }

end