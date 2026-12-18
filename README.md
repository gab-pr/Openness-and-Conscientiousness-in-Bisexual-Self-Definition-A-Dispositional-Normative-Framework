# SOEP reproducibility package

Analysis code for the longitudinal study of adolescent personality differences and prospective adult bisexual reporting in the German Socio-Economic Panel (SOEP).

## Data and software

- SOEP-Core v42, Stata-format longitudinal files: `ppathl.dta` (including `todjahr` and `netto`), `pl.dta`, and `youthl.dta` (or `jugendl.dta`).
- Obtain the microdata from the SOEP Research Data Center through the applicable data-access procedure: https://www.diw.de/soep
- R 4.6.2. The recorded package versions are listed in `software_versions.txt`.

## Execution

Extract the archive. Open R or RStudio, set the working directory to the extracted `SOEP_reproducibility_age_revised` directory, and run:

```r
install.packages(c("haven", "dplyr", "tibble", "tidyr", "mice"))
Sys.setenv(SOEP_DIR = "D:/path/to/SOEP-CORE.v42/Stata_DE/soepdata")
Sys.setenv(SOEP_STAGE = "all")
source("run_analysis.R")
```

Substitute the directory containing the original Stata files. For the primary IPW estimates, H1 weight-cap analyses, associated diagnostics and primary power calculations before item imputation, use `Sys.setenv(SOEP_STAGE = "primary")` and source the runner. The complete execution uses `SOEP_STAGE = "all"`. Results are generated in `results/primary/` or `results/all/`, respectively. To set a different output directory, specify `SOEP_OUTPUT_DIR` before running the script. The random seed is 20261268. Imputation uses 50 completed datasets, five chains, ten sweeps between retained draws, five predictive mean matching donors, match type 1, and ridge parameter 0.00001.

## Eligibility and orientation harmonization

Calendar age is defined as survey year minus birth year. Adolescent personality assessments are restricted to the calendar year in which respondents turn 17, with at least two valid items across the nine personality items for selection of the common assessment record. Adult orientation reports and adult personality assessments are eligible at calendar ages 19–100, inclusive. The same adult-age rule applies to the H1 potential reporting opportunities, H2 interval entry and follow-up opportunities, baseline personality assessments, and the 2023 auxiliary personality items. The adult lower bound ensures that respondents are at least 18 during the designated survey year, and defines eligibility consistently for respondents and nonrespondents.

The original questionnaire versions determine response categories, with the harmonized variable used when no recognized original response is available. The following codes are used:

| Variable | Heterosexual | Homosexual | Bisexual | Other orientation | Refusal |
| --- | ---: | ---: | ---: | ---: | ---: |
| `pld0298_v1` (2016) | 1 | 2 | 3 | 4 | 5 |
| `pld0298_v2` (2019) | 1 | 2 | 3 | — | 4 |
| `pld0298_v3` (2019, sample Q) | 1 | 2 | 3 | 5 | 4 |
| `pld0298_v4` (2024) | 1 | 2 | 3 | 5 | 4 |
| `pld0298_h` | 1 | 2 | 3 | — | 4 |

When both 2019 original versions contain recognized responses, differing categories are classified as conflicts. A conflicting harmonized core response also excludes the report. Other orientation is a valid response; refusals and unavailable responses are nonresponses. Substantive regressions compare heterosexual and bisexual reporters. In H1, the earliest valid adult orientation report defines the group, including when that report is gay/lesbian or other orientation. H1 requires that this first report occurs after the selected adolescent assessment. In H2, entry requires an observed heterosexual report at the start of the respective interval.

For both designs, exclude assessment opportunities after the recorded year of death (`todjahr`) or the earliest confirmed-deceased tracking year (`netto = 99`), whichever comes first. At that boundary year, retain an opportunity if a personal questionnaire record or a realized personal-interview tracking status (10, 12, 15, 16, 19) is recorded. An unknown death year without a dated confirmed-deceased tracking status does not establish an exclusion date. Select the first finite nonnegative subsample code across consistent demographic records.

SOEP tracking documentation: https://companion.soep.de/Working%20with%20SOEP%20Data/Working%20with%20Tracking%20Data.html and https://paneldata.org/soep-core/datasets/ppathl/todjahr.

## Analysis sequence

1. **Primary IPW:** separately for Openness and Conscientiousness, fit H1 weighted linear regressions (adolescent assessment-year fixed effects, sex) and H2 pooled weighted logistic regressions (linear and quadratic baseline age, interval intercept, sex). Use untruncated inverse probabilities of valid orientation response. Score standardization uses the eligible complete-case heterosexual reference (H1) or interval-specific stable heterosexual baseline reference (H2). Estimate separate logistic response models for each trait. H1 response models include adolescent year and first calendar opportunity as factors, prior questionnaire participation, subsample, sex, available-item personality proxies, item counts and sex-by-proxy predictors. H2 estimates the response model separately in each interval. Subsample groups with fewer than 50 records are pooled within the corresponding response-model population; a separate zero-item indicator enters when both categories have at least 50 observations. Assess balance for pooled and interval-specific populations. Calculate the one-step joint person-deletion jackknife covariance (including estimated response weights) and use a t reference distribution with G−1 degrees of freedom, where G is the number of people in the eligible response-model population. Calculate leverage and influence diagnostics, and check the five largest approximate deletion effects against exact fixed-design refits for each primary association.
2. **IPW–MI sensitivity:** repeat H1 and H2 using MI1 (partially missing target scales) and MI2 (extended same-wave eligibility). Only target items coded −1 or −9 are imputed. Response models are estimated separately for each trait and imputation specification; response probabilities remain fixed across the completed datasets. Add their logits to the imputation predictor matrix. Include available repeated 2023 personality items as auxiliary predictors in the H2 wide-format imputation. Keep the primary complete-case reference constants, fit the same weighted substantive models with the same leverage-adjusted covariance, and combine estimates and variances using Rubin's rules and the Barnard–Rubin degrees-of-freedom calculation.
3. **H1 response weighting and influential observations sensitivity:** repeat the H1 weighted models with caps of 20 and 10; include the uncapped primary estimate as the reference. Calculate leverage, influence concentration, the ratio of leverage-adjusted to original joint-sandwich SEs, weight and balance diagnostics, and compare the five largest approximate deletion effects per specification with exact fixed-design deletion refits.
4. **Primary-analysis power:** calculate two-sided conditional power under hypothetical true effects and minimum detectable effects at 80% power, using the primary IPW standard errors and degrees of freedom. Evaluate nominal alpha .05 and the conservative per-test threshold .025. H1 effects are in heterosexual-reference SD units; H2 effects are odds ratios.

Apply Holm correction to the two personality associations within each hypothesis and analytical specification. Sex is a covariate in the substantive models and is included in the response-model and imputation predictor matrices.

## Code files

| File | Purpose |
| --- | --- |
| `run_analysis.R` | Configuration and execution |
| `code/01_helpers.R` | Data checks, reference scales, inference and table export |
| `code/02_data.R` | SOEP import, mortality eligibility, harmonization and item scoring |
| `code/03_frames.R` | H1 and H2 model frames and multiplicity correction |
| `code/04_item_eligibility.R` | Item eligibility and wide-format auxiliary matrices |
| `code/05_response_weights.R` | Response populations, probability estimation and diagnostics |
| `code/06_primary_IPW.R` | Substantive regression specifications |
| `code/07_IPW_MI.R` | Item imputation, weighted fitting and Rubin pooling |
| `code/08_joint_leverage.R` | Joint deletion covariance, H1 weight caps and influence checks |
| `code/09_power.R` | Conditional power and minimum detectable effects |

## Generated tables

| File | Contents |
| --- | --- |
| `01_primary_IPW.csv` | Four primary coefficients, SEs, CIs, p-values, Holm-adjusted p-values and sample counts |
| `02_sensitivity_IPW_MI.csv` | Eight pooled IPW–MI estimates and pooling diagnostics (all stage) |
| `03_H1_sensitivity_leverage.csv` | Six H1 estimates across weight caps, including uncapped primary references |
| `04_primary_IPW_power.csv` | Primary IPW conditional power |
| `04_primary_IPW_MDES.csv` | Primary IPW minimum detectable effects |
| `reference_constants.csv` | Score-standardization constants |
| `mortality_eligibility_counts.csv` | Counts before and after mortality eligibility restrictions |
| `orientation_harmonization_counts.csv` | Orientation response classification by wave |
| `response_weight_diagnostics.csv` | Response rates, weight distributions and effective sample sizes, pooled and by H2 interval |
| `response_covariate_balance.csv` | Standardized differences before and after weighting, pooled and by H2 interval |
| `response_sample_counts.csv` | Response and analytical sample counts |
| `H1_prior_participation_counts.csv` | Prior record and response counts at adolescent calendar age 17 |
| `primary_influence_summary.csv` | Primary-model leverage, influence concentration and SE ratios |
| `primary_deletion_check_summary.csv` | Aggregate approximate and exact deletion comparisons for primary models |
| `MI_chain_diagnostics.csv` | Imputation chain and donor summaries (all stage) |
| `H1_influence_summary.csv` | H1 leverage, influence concentration and SE ratios across caps |
| `H1_deletion_check_summary.csv` | Aggregate approximate and exact H1 deletion comparisons across caps |
| `H1_weight_diagnostics.csv` | Weight distributions across caps |
| `H1_covariate_balance.csv` | Balance across caps |
| `H1_outcome_group_weight_diagnostics.csv` | Group-specific weight summaries |
| `session_info.txt`, `package_versions.csv`, `run_manifest.csv` | Execution environment and stage counts |
