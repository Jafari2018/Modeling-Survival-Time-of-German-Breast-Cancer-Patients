# =============================================================================
# Modeling Survival Time of German Breast Cancer Patients
# Reproducible R analysis based on the uploaded STAT 633 project (2018)
#
# Source note:
# The uploaded PDF contains 11 pages and does not include an appendix or
# original R code. This script reconstructs the analyses described in the
# Methods and Results sections. It uses the GBSG2 data distributed with
# TH.data. Verify the event coding and variable definitions against the
# original data source before interpreting results.
# =============================================================================

# 0. Setup --------------------------------------------------------------------

required <- c("survival", "TH.data", "ggplot2", "dplyr", "tidyr", "broom")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing)

library(survival)
library(TH.data)
library(ggplot2)
library(dplyr)
library(tidyr)
library(broom)

set.seed(633)

# 1. Load and inspect data -----------------------------------------------------

data("GBSG2", package = "TH.data")
dat <- as.data.frame(GBSG2)

cat("\nDataset dimensions:\n")
print(dim(dat))
cat("\nVariable names and structure:\n")
str(dat)
cat("\nMissing values:\n")
print(colSums(is.na(dat)))

# TH.data::GBSG2 has 686 observations. In this dataset, `cens` is the event
# indicator used with Surv(time, cens) in the package examples.
# Confirm this coding before proceeding.
stopifnot(all(c("time", "cens", "horTh", "age", "menostat",
                "tsize", "tgrade", "pnodes", "progrec", "estrec") %in%
              names(dat)))

# Ensure categorical variables have explicit reference levels.
dat <- dat %>%
  mutate(
    horTh   = factor(horTh, levels = c("yes", "no")),
    menostat = factor(menostat),
    tgrade  = factor(tgrade, levels = c("I", "II", "III")),
    event   = as.integer(cens)
  )

# Check the coding and event count. The project reports 299 recurrence events
# and 171 deaths; the GBSG2 endpoint is recurrence-free survival, not overall
# survival. Do not label this endpoint as death/overall survival.
cat("\nEvent indicator distribution (event=1 should denote an event):\n")
print(table(dat$event, useNA = "ifany"))
cat("\nFollow-up time summary:\n")
print(summary(dat$time))

# 2. Create categories using the cut points reported in the project ----------

# Project cut points:
# age: 15-49 vs 50+
# tumour size: <20 mm vs 20+ mm
# positive nodes: <4 vs 4+
# progesterone receptor: <22 vs 22+ fmol

dat <- dat %>%
  mutate(
    age_group = factor(ifelse(age < 50, "15-49", "50+"),
                       levels = c("15-49", "50+")),
    tsize_group = factor(ifelse(tsize < 20, "<20", "20+"),
                         levels = c("<20", "20+")),
    pnodes_group = factor(ifelse(pnodes < 4, "<4", "4+"),
                          levels = c("<4", "4+")),
    progrec_group = factor(ifelse(progrec < 22, "<22", "22+"),
                           levels = c("22+", "<22"))
  )

# Review category counts.
category_counts <- lapply(
  dat[c("horTh", "age_group", "tsize_group", "tgrade",
        "pnodes_group", "progrec_group", "menostat")],
  table
)
print(category_counts)

# 3. Descriptive survival analysis --------------------------------------------

surv_obj <- with(dat, Surv(time = time, event = event))

km_overall <- survfit(surv_obj ~ 1, data = dat)
print(summary(km_overall))

plot(km_overall, xlab = "Time", ylab = "Survival probability",
     main = "Kaplan-Meier estimate: GBSG2")

# Optional unadjusted curves for the six covariates in the selected model.
for (v in c("horTh", "age_group", "tsize_group", "tgrade",
            "pnodes_group", "progrec_group")) {
  f <- as.formula(paste("surv_obj ~", v))
  fit <- survfit(f, data = dat)
  plot(fit, col = seq_len(nlevels(dat[[v]])), lty = 1,
       xlab = "Time", ylab = "Survival probability",
       main = paste("Kaplan-Meier curves by", v))
  legend("bottomleft", legend = levels(dat[[v]]),
         col = seq_len(nlevels(dat[[v]])), lty = 1, bty = "n")
}

# 4. Model building: full and reduced Cox models ------------------------------

# Full model with all eight standard prognostic factors.
cox_full <- coxph(
  Surv(time, event) ~ horTh + age_group + menostat + tsize_group +
    tgrade + pnodes_group + progrec_group + estrec,
  data = dat, x = TRUE
)

# The paper reports retaining six covariates and excluding menopausal status
# and estrogen receptor after Wald tests/AIC comparison.
cox_reduced <- coxph(
  Surv(time, event) ~ horTh + age_group + tsize_group +
    tgrade + pnodes_group + progrec_group,
  data = dat, x = TRUE
)

cat("\nFull Cox model:\n")
print(summary(cox_full))
cat("\nReduced Cox model:\n")
print(summary(cox_reduced))
cat("\nAIC comparison (lower is preferred, all else equal):\n")
print(AIC(cox_full, cox_reduced))

# Joint Wald tests for the two covariates excluded in the paper.
# Use robust coefficient-name matching in case factor coding differs.
wald_drop <- function(model, term_pattern) {
  b <- coef(model)
  V <- vcov(model)
  idx <- grep(term_pattern, names(b))
  if (!length(idx)) {
    warning("No coefficients matched: ", term_pattern)
    return(NULL)
  }
  chi <- drop(t(b[idx]) %*% solve(V[idx, idx, drop = FALSE]) %*% b[idx])
  data.frame(term = term_pattern, df = length(idx),
             chisq = chi, p_value = pchisq(chi, df = length(idx),
                                          lower.tail = FALSE))
}
print(wald_drop(cox_full, "^menostat"))
print(wald_drop(cox_full, "^estrec$"))

# 5. Final Cox proportional hazards model -------------------------------------

cox_final <- cox_reduced
cat("\nFinal Cox PH model:\n")
print(summary(cox_final))

# Hazard ratios and 95% confidence intervals.
cox_table <- broom::tidy(cox_final, exponentiate = TRUE,
                         conf.int = TRUE)
print(cox_table)

# 6. Weibull accelerated failure time model ------------------------------------

# survreg(..., dist="weibull") fits a Weibull AFT model.
weibull_final <- survreg(
  Surv(time, event) ~ horTh + age_group + tsize_group +
    tgrade + pnodes_group + progrec_group,
  data = dat, dist = "weibull"
)

cat("\nFinal Weibull AFT model:\n")
print(summary(weibull_final))
cat("\nEstimated Weibull scale parameter:\n")
print(weibull_final$scale)

# For survreg's Weibull parameterization:
#   time ratio (TR) = exp(beta)
#   hazard ratio (HR) = exp(-beta / scale)
# The project reports the latter as its relative-risk measure.
w_beta <- coef(weibull_final)
w_se <- sqrt(diag(vcov(weibull_final)))[names(w_beta)]
w_z <- w_beta / w_se
w_p <- 2 * pnorm(abs(w_z), lower.tail = FALSE)
w_hr <- exp(-w_beta / weibull_final$scale)
w_hr_low <- exp(-(w_beta + 1.96 * w_se) / weibull_final$scale)
w_hr_high <- exp(-(w_beta - 1.96 * w_se) / weibull_final$scale)

weibull_table <- data.frame(
  term = names(w_beta),
  estimate = unname(w_beta),
  std_error = unname(w_se),
  p_value = unname(w_p),
  hazard_ratio = unname(w_hr),
  HR_95CI_lower = unname(w_hr_low),
  HR_95CI_upper = unname(w_hr_high),
  row.names = NULL
)
print(weibull_table)

# Compare information criteria. AIC values are comparable because the models
# use the same observations and event-time response.
cat("\nAIC comparison: Cox and Weibull:\n")
print(AIC(cox_final, weibull_final))

# 7. Cox proportional hazards assumption --------------------------------------

# Schoenfeld residual-based test and diagnostic plots.
ph_test <- cox.zph(cox_final, transform = "km")
cat("\nProportional hazards test:\n")
print(ph_test)
par(mfrow = c(2, 3))
plot(ph_test)
par(mfrow = c(1, 1))

# Stratified baseline cumulative hazard plots, following the project's
# graphical approach. For each variable, fit a Cox model stratified by it,
# then plot log cumulative baseline hazards for its strata.
plot_stratified_cumhaz <- function(data, strata_var) {
  f <- as.formula(paste0(
    "Surv(time, event) ~ horTh + age_group + tsize_group + tgrade + ",
    "pnodes_group + progrec_group + strata(", strata_var, ")"
  ))
  fit <- coxph(f, data = data)
  bh <- basehaz(fit, centered = FALSE)
  bh$stratum <- if ("strata" %in% names(bh)) bh$strata else "All"
  bh <- bh %>% filter(hazard > 0)

  p <- ggplot(bh, aes(x = time, y = log(hazard), colour = stratum)) +
    geom_step(linewidth = 0.7) +
    labs(title = paste("Log cumulative baseline hazards by", strata_var),
         x = "Time", y = "Log cumulative baseline hazard",
         colour = strata_var) +
    theme_minimal()
  print(p)
  invisible(list(model = fit, baseline_hazard = bh, plot = p))
}

strata_results <- lapply(
  c("horTh", "age_group", "tsize_group", "tgrade",
    "pnodes_group", "progrec_group"),
  function(v) plot_stratified_cumhaz(dat, v)
)
names(strata_results) <- c("horTh", "age_group", "tsize_group",
                           "tgrade", "pnodes_group", "progrec_group")

# The project reports non-parallel curves for age and tumour grade and suggests
# considering these variables as strata. This is a diagnostic recommendation,
# not proof that stratification is necessarily the best final specification.
cox_stratified <- coxph(
  Surv(time, event) ~ horTh + tsize_group + pnodes_group +
    progrec_group + strata(age_group) + strata(tgrade),
  data = dat, x = TRUE
)
cat("\nCox model stratified by age group and tumour grade:\n")
print(summary(cox_stratified))
print(AIC(cox_final, cox_stratified))

# 8. Cox-Snell residual diagnostics -------------------------------------------

# Cox model: cumulative hazard H0(t) * exp(linear predictor).
# basehaz(centered=FALSE) returns the baseline cumulative hazard at LP=0.
cox_cs_residuals <- function(model, data) {
  bh <- basehaz(model, centered = FALSE)
  H0_at_time <- approx(
    x = bh$time, y = bh$hazard,
    xout = data$time, method = "constant",
    f = 0, yleft = 0, yright = max(bh$hazard)
  )$y
  H0_at_time * exp(predict(model, newdata = data, type = "lp"))
}

dat$cs_cox <- cox_cs_residuals(cox_final, dat)

# Weibull AFT model: derive fitted cumulative hazard from its fitted survival.
# For survreg Weibull, scale is the AFT scale parameter.
weibull_lp <- predict(weibull_final, newdata = dat, type = "lp")
dat$cs_weibull <- (dat$time / exp(weibull_lp))^(1 / weibull_final$scale)

# Nelson-Aalen cumulative hazard of residuals, treating original censoring
# status as the censoring indicator.
cs_cox_fit <- survfit(Surv(cs_cox, event) ~ 1, data = dat)
cs_weibull_fit <- survfit(Surv(cs_weibull, event) ~ 1, data = dat)

par(mfrow = c(1, 2))
plot(cs_cox_fit, fun = "cumhaz", conf.int = FALSE,
     xlab = "Cox-Snell residual", ylab = "Estimated cumulative hazard",
     main = "Cox model")
abline(0, 1, lty = 2)
plot(cs_weibull_fit, fun = "cumhaz", conf.int = FALSE,
     xlab = "Cox-Snell residual", ylab = "Estimated cumulative hazard",
     main = "Weibull model")
abline(0, 1, lty = 2)
par(mfrow = c(1, 1))

# 9. Export key results ---------------------------------------------------------

write.csv(cox_table, "cox_model_results.csv", row.names = FALSE)
write.csv(weibull_table, "weibull_model_results.csv", row.names = FALSE)

capture.output(
  summary(cox_final),
  summary(weibull_final),
  ph_test,
  file = "model_summaries.txt"
)

cat("\nAnalysis completed. Output files saved in the current working directory.\n")

# =============================================================================
# Important interpretation cautions
# =============================================================================
# 1. The endpoint in GBSG2 is recurrence-free survival. Avoid describing the
#    event as death unless a separate death endpoint is explicitly available.
# 2. The source paper's Table 1 reports rounded estimates and a Weibull scale
#    of 0.7145. Exact reproduction may differ because the paper's data version,
#    event coding, cut-point selection, and modelling implementation are not
#    fully documented in the uploaded PDF.
# 3. The project describes a maximally selected log-rank cut-point method, but
#    its final cut points are reported as 50 years, 20 mm, 4 nodes, and 22 fmol.
#    This script applies those reported cut points; it does not re-estimate them.
# 4. The paper's prose occasionally calls the endpoint/dependent event "death";
#    that wording is not assumed here.
# =============================================================================
