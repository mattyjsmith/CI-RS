################################################################################
# Composite benchmark for the empirical example (Byar 1980 trial).
#
# Why: the relative survival (RS) g-formula estimates the effect on EXCESS mortality, i.e. deaths in excess of the life table,
# whether from prostate cancer or from anything the treatment adds (for example cardiovascular toxicity of estrogen).
# The cause-specific benchmarks in 03_run_empirical.R count prostate cancer deaths only. This script adds a benchmark that
# counts prostate cancer deaths PLUS the causes estrogen is known to increase (cardiovascular and thromboembolic deaths),
# so the RS estimate can be compared with a benchmark that targets the same kind of deaths.
#
# Composite event (pre-specified from the known toxicity of estrogen, not from the data):
#   "dead - prostatic ca", "dead - heart or vascular", "dead - cerebrovascular", "dead - pulmonary embolus"
# All other deaths are the competing event.
#
# Compare the RISK DIFFERENCE only: the composite also counts background cardiovascular deaths, which the RS method removes
# through the life table. These are similar in both arms, so they largely cancel in the risk difference but not in the risk ratio.
#
# Nothing in the existing results is changed: this script reads analysis_data_*.csv (from 01_prepare_data.R) and
# results_empirical.csv (from 03_run_empirical.R), and writes new files only:
#   results_composite.csv, composite_comparison.csv, composite_benchmark.pdf
# Run after 03_run_empirical.R. For a quick test set B <- 20.
################################################################################

if (!requireNamespace("here", quietly = TRUE)) install.packages("here")
setwd(here::here("empirical_example"))
rm(list = ls())
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(survival); library(mexhaz); library(boot); library(cmprsk); library(ggplot2)
})
source("02_functions.R")

B      <- 200                                 # bootstrap resamples, as in 03_run_empirical.R (use 20 for a quick test)
batch  <- 10
ncpus  <- as.integer(Sys.getenv("N_CORES", "8"))
doses  <- c("0.2 mg estrogen", "1.0 mg estrogen", "5.0 mg estrogen")
tag_of <- function(dose) gsub(" ", "", sub(" estrogen$", "", dose))
RNGkind("L'Ecuyer-CMRG")

composite_causes <- c("dead - prostatic ca", "dead - heart or vascular", "dead - cerebrovascular", "dead - pulmonary embolus")

# Recode the event: 1 = composite (prostate cancer or treatment-related cardiovascular death), 2 = any other death, 0 = alive
make_composite <- function(dat) {
  dat$eventType_int <- dplyr::case_when(dat$status50 == "alive" ~ 0L,
                                        dat$status50 %in% composite_causes ~ 1L,
                                        TRUE ~ 2L)
  dat
}

est_names <- c("RD", "logRR", "RD_comp", "logRR_comp")
methods <- list(
  "Aalen-Johansen, composite"           = aj_est,
  "Cause-specific g-formula, composite" = function(d) gformula_est(d, "young")
)

analyse_dose <- function(dose, seed, i) {
  message("\n===== Dose ", i, " of ", length(doses), ": ", dose, " vs placebo  (started ", format(Sys.time(), "%H:%M"), ") =====")
  dat <- as.data.frame(read_csv(sprintf("analysis_data_%s.csv", tag_of(dose)), show_col_types = FALSE))
  dat <- make_composite(dat)
  cat("\n", dose, ": deaths by event type (1 = composite, 2 = other) and arm\n", sep = "")
  print(table(arm = ifelse(dat$rx == 1, "Estrogen", "Placebo"), event = dat$eventType_int))
  set.seed(seed)

  run_boot <- function(stat, label) {
    safe <- function(d) tryCatch(stat(d), error = function(e) {
      cat(sprintf("%s | %s | %s\n", dose, label, conditionMessage(e)), file = "composite_bootstrap_errors.log", append = TRUE)
      rep(NA_real_, 4)
    })
    sizes <- rep(batch, B %/% batch); if (B %% batch > 0) sizes <- c(sizes, B %% batch)
    t_all <- NULL; t0 <- NULL; start <- Sys.time()
    for (sz in sizes) {
      b <- boot(data = dat, statistic = function(data, indices) safe(data[indices, ]), R = sz, strata = dat$rx,
                parallel = if (ncpus > 1) "multicore" else "no", ncpus = ncpus)
      t_all <- rbind(t_all, b$t); if (is.null(t0)) t0 <- b$t0
      done <- nrow(t_all); el <- as.numeric(difftime(Sys.time(), start, units = "mins"))
      message(sprintf("      %s: %d / %d resamples, %.1f min elapsed, about %.1f min left",
                      label, done, B, el, el * (B - done) / done))
    }
    list(t0 = t0, t = t_all)
  }

  res <- list()
  for (m in names(methods)) {
    message("    ", m)
    b <- run_boot(methods[[m]], m)
    res[[m]] <- data.frame(dose = dose, method = m, estimand = est_names, estimate = b$t0,
                           lower = apply(b$t, 2, quantile, probs = 0.025, na.rm = TRUE),
                           upper = apply(b$t, 2, quantile, probs = 0.975, na.rm = TRUE),
                           failed_resamples = colSums(!is.finite(b$t)), row.names = NULL)
  }
  bind_rows(res)
}

out <- bind_rows(lapply(seq_along(doses), function(i) analyse_dose(doses[i], seed = 20261201 + i, i = i)))

# Same layout as results_empirical.csv (RR on the ratio scale)
rr <- out %>% dplyr::filter(estimand %in% c("logRR", "logRR_comp")) %>%
  dplyr::mutate(estimand = ifelse(estimand == "logRR", "RR", "RR_comp"),
                estimate = exp(estimate), lower = exp(lower), upper = exp(upper))
results_composite <- bind_rows(out %>% dplyr::filter(!estimand %in% c("logRR", "logRR_comp")), rr) %>%
  dplyr::mutate(estimand = factor(estimand, levels = c("RD", "RR", "RD_comp", "RR_comp"),
                                  labels = c("Composite death: risk difference", "Composite death: risk ratio",
                                             "Other death: risk difference", "Other death: risk ratio")),
                dose = factor(dose, levels = doses)) %>%
  dplyr::arrange(dose, estimand, method)
write_csv(results_composite, "results_composite.csv")

# ---- Risk-difference comparison: prostate-only benchmarks, composite benchmarks and the RS g-formula ----
main <- read_csv("results_empirical.csv", show_col_types = FALSE) %>%
  dplyr::filter(estimand == "Prostate cancer death: risk difference") %>%
  dplyr::mutate(method = dplyr::case_when(
    method == "Aalen-Johansen (non-parametric)" ~ "Aalen-Johansen, prostate cancer only",
    method == "Cause-specific g-formula"        ~ "Cause-specific g-formula, prostate cancer only",
    TRUE ~ method))
comp <- results_composite %>% dplyr::filter(estimand == "Composite death: risk difference") %>%
  dplyr::mutate(dose = as.character(dose))
method_order <- c("Aalen-Johansen, prostate cancer only", "Cause-specific g-formula, prostate cancer only",
                  "Aalen-Johansen, composite", "Cause-specific g-formula, composite", "Relative survival g-formula")
comparison <- bind_rows(main %>% dplyr::mutate(dose = as.character(dose)), comp) %>%
  dplyr::select(dose, method, estimate, lower, upper, failed_resamples) %>%
  dplyr::mutate(dose = factor(dose, levels = doses), method = factor(method, levels = method_order)) %>%
  dplyr::arrange(dose, method)
write_csv(comparison, "composite_comparison.csv")

cat("\n\nRisk difference at 50 months (estrogen minus placebo), 95% percentile bootstrap intervals:\n")
print(as.data.frame(comparison %>% dplyr::mutate(across(c(estimate, lower, upper), ~ round(.x, 3)))), row.names = FALSE)

p <- ggplot(comparison, aes(x = method, y = estimate, ymin = lower, ymax = upper, colour = method)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_pointrange() +
  facet_wrap(~ dose) +
  coord_flip() +
  labs(x = NULL, y = "Risk difference at 50 months (estrogen minus placebo)", colour = NULL,
       title = "Relative survival g-formula against prostate-only and composite benchmarks") +
  theme_minimal(base_size = 12) + theme(legend.position = "none")
print(p)
ggsave("composite_benchmark.pdf", p, width = 12, height = 5)
message("Saved results_composite.csv, composite_comparison.csv, composite_benchmark.pdf")
