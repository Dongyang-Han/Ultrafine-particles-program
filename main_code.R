# UFP and Alzheimer’s disease and related dementia

library(survival)

cohort <- readRDS("analysis_cohort.rds")
model_data <- as.data.frame(cohort)

# Fit categorical covariates as factors.
model_data$sex     <- factor(model_data$sex)
model_data$race    <- factor(model_data$race)
model_data$edu     <- factor(model_data$edu)
model_data$income  <- factor(model_data$income)
model_data$smoke   <- factor(model_data$smoke)
model_data$drink   <- factor(model_data$drink)
model_data$met     <- factor(model_data$met)
model_data$region5 <- factor(model_data$region5)

# Scale UFP once, using the IQR of the full analysis cohort.
ufp_iqr <- IQR(model_data$UFP_average)
model_data$UFP_per_IQR <- model_data$UFP_average / ufp_iqr

outcomes <- c("ADRD", "AD", "VaD", "Other")
main_results <- data.frame()

for (outcome in outcomes) {
  model_data$event <- model_data[, paste0("event_", outcome)]

  # Age-based basic model with attained age as the time scale.
  age_basic <- coxph(
    Surv(age, age_exit, event) ~ UFP_per_IQR,
    data = model_data,
    ties = "efron",
    singular.ok = FALSE,
    na.action = na.fail
  )

  # Model 1 adds sex, ethnicity, education and income.
  model_1 <- coxph(
    Surv(age, age_exit, event) ~ UFP_per_IQR +
      sex +
      race +
      edu +
      income,
    data = model_data,
    ties = "efron",
    singular.ok = FALSE,
    na.action = na.fail
  )

  # Model 2 adds BMI and lifestyle factors.
  model_2 <- coxph(
    Surv(age, age_exit, event) ~ UFP_per_IQR +
      sex +
      race +
      edu +
      income +
      BMI +
      diet_score +
      smoke +
      drink +
      met,
    data = model_data,
    ties = "efron",
    singular.ok = FALSE,
    na.action = na.fail
  )

  # Model 3 stratifies the baseline hazard by residential region.
  model_3 <- coxph(
    Surv(age, age_exit, event) ~ UFP_per_IQR +
      sex +
      race +
      edu +
      income +
      BMI +
      diet_score +
      smoke +
      drink +
      met +
      strata(region5),
    data = model_data,
    ties = "efron",
    singular.ok = FALSE,
    na.action = na.fail
  )

  # HR per IQR increase in UFP and its 95% Wald confidence interval.
  ufp_estimates <- rbind(
    summary(age_basic)$coefficients["UFP_per_IQR", ],
    summary(model_1)$coefficients["UFP_per_IQR", ],
    summary(model_2)$coefficients["UFP_per_IQR", ],
    summary(model_3)$coefficients["UFP_per_IQR", ]
  )
  log_hr <- ufp_estimates[, "coef"]
  se_log_hr <- ufp_estimates[, "se(coef)"]
  z_95 <- qnorm(0.975)

  outcome_results <- data.frame(
    outcome         = outcome,
    model           = c("Age-based basic", "Model 1", "Model 2", "Model 3"),
    participants    = nrow(model_data),
    events          = sum(model_data$event),
    ufp_iqr_per_cm3 = ufp_iqr,
    HR              = exp(log_hr),
    lower_95        = exp(log_hr - z_95 * se_log_hr),
    upper_95        = exp(log_hr + z_95 * se_log_hr),
    p_value         = ufp_estimates[, "Pr(>|z|)"],
    row.names       = NULL
  )
  main_results <- rbind(main_results, outcome_results)
}

print(main_results, row.names = FALSE)
