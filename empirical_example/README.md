# Empirical example: estrogen therapy and prostate cancer mortality

The Byar (1980) randomised trial (stage III/IV prostate cancer), as analysed by Young et al. (2020). Each estrogen dose (0.2 mg, 1.0 mg,
5.0 mg) is compared with the same placebo group; follow-up is truncated at 50 months and cancer death is the outcome, with other-cause
death as the competing event. The cause-specific g-formula (cause of death known) is compared with the relative survival g-formula
(excess hazard weights). Expected mortality comes from the US male life table of the Human Mortality Database (mx).

The entry dates in the public Byar1980 file start in April 1977, 10 years after the trial's accrual began (April 1967; Bailar and Byar,
Cancer 1970). `00_obtain_data.R` shifts them back by 10 years (`YEAR_SHIFT`) before merging the life-table rates.

## Data you need to provide

1. Register (free) at https://www.mortality.org, download "United States, Life tables (period 1x1), Males" (`mltper_1x1.txt`), and save the file as
   `empirical_example/data/USHMD_male.txt`. The Human Mortality Database does not allow redistribution of its data, so it is not in this repo.
2. The Byar trial data are downloaded from https://github.com/IowaBiostat/data-sets by `00_obtain_data.R`.

## Order of work (run from the repo root; restart R before each script)

1. `00_obtain_data.R`: downloads the trial data and joins the life-table rates; writes `data/data_50months.csv`.
2. `01_prepare_data.R`: analysis data sets `analysis_data_0.2mg.csv`, `analysis_data_1.0mg.csv`, `analysis_data_5.0mg.csv`.
3. `04_diagnostics.R` (seconds): observed versus life-table-expected other-cause deaths by arm and subgroup.
4. `test_empirical.R` (a few minutes): the relative survival method given the true cause of death must equal the cause-specific method.
5. `03_run_empirical.R`: bootstrap for the three doses. Set `B` at the top of the script (20 for a quick test). Writes
   `results_empirical.csv`, `risks_50m.csv`, `weights_diagnostic.csv`, `cif_empirical.pdf`.
6. `05_sensitivity_lifetable.R`: relative survival with the life-table rates multiplied by factors from 1 to 2.5 (steps of 0.25), and a
   calibrated factor per dose (where the other-cause weights add up to the observed other-cause deaths). Fits of the excess hazard model
   that end on a boundary (degenerate weights) are flagged and left out of the plot and the calibration. Set `B_sens` at the top. Writes `sensitivity_lifetable_estimates.csv`, `sensitivity_lifetable_weights.csv`,
   `sensitivity_lifetable.pdf`. Run after step 5 (it draws the cause-specific results on the plot).
7. `06_composite_benchmark.R`: the non-parametric and cause-specific benchmarks repeated with the event of interest defined as death
   from prostate cancer, heart or vascular disease, cerebrovascular disease or pulmonary embolus (chosen in advance from the known
   toxicity of estrogen). Set `B` at the top. Writes `results_composite.csv`, `composite_comparison.csv`, `composite_benchmark.pdf`.
   Run after step 5. Compare risk differences only.
8. `python3 make_latex_tables.py`: LaTeX table bodies from the CSV outputs.

`02_functions.R` holds the functions used by steps 5 and 6. The CSV and PDF outputs from the run reported in the paper are included.

The paper's sensitivity analysis used `B_sens <- 100` bootstrap resamples per factor (the default) and `B <- 200` elsewhere.
