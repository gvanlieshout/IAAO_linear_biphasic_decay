# === Load required libraries ===
library(nlme)     # for mixed-effects models
library(ggplot2)  # for plotting
library(MuMIn)    # for R² calculations in mixed models
library(dplyr)    # for data manipulation
library(tidyr)    # for reshaping data
library(openxlsx) # for reading, writing, and formatting Excel (.xlsx) files

# === Load dataset ===
setwd("Folder/Data") # specify folder containing your data file
data <- read.xlsx("Data.xlsx", sheet = "Data")  # read Excel data; specify name of data file and name of sheet containing the data

# Handle missing values
data <- data %>%
  filter(!is.na(PheOx), !is.na(Treatment), !is.na(Subject)) # in this example, we test variable PheOx over Treatment (AA intake level) in a repeated measures design per Subject

# === Function to calculate AICc (corrected AIC for small sample sizes) ===
compute_AICc <- function(fit, n) {
  k <- attr(logLik(fit), "df")   # number of estimated parameters in the model
  AIC_val <- AIC(fit)            # standard AIC
  if (n - k - 1 <= 0) return(Inf)  # avoid division by zero if n too small
  AIC_val + (2 * k * (k + 1)) / (n - k - 1)  # small-sample correction
}

n_full <- nrow(data)  # total number of observations in dataset

# === 1. Linear Mixed-Effects Model ===
# PheOx ~ Treatment, with random intercept per Subject
linear_fit <- lme(PheOx ~ Treatment, data = data, random = ~ 1 | Subject, control = lmeControl(opt = "optim", msMaxIter = 200, maxIter = 200))

# Extract marginal and conditional R² (variance explained by fixed effects / total variance)
r2_linear_marg_cond <- r.squaredGLMM(linear_fit)

# Compute AIC and AICc
aic_linear <- AIC(linear_fit)
aicc_linear <- compute_AICc(linear_fit, n_full)

# Extract coefficients for predictions
intercept_linear <- fixef(linear_fit)[1]
slope_linear <- fixef(linear_fit)[2]

# Prediction function for linear model
predict_linear <- function(Treatment_value) intercept_linear + slope_linear * Treatment_value

# === 2. Biphasic Model ===
# Goal: find the breakpoint where slope changes to 0
treatment_min <- min(data$Treatment)
treatment_max <- max(data$Treatment)
step_size <- 0.1 # Adjust step size to your dataset if needed

# Exclude the minimum and maximum values from candidate breakpoints
candidate_breakpoints <- seq(treatment_min, treatment_max, by = step_size)
candidate_breakpoints <- candidate_breakpoints[!(candidate_breakpoints %in% c(treatment_min, treatment_max))]

# Initialize storage for AICc values for each candidate breakpoint
AICcs_biphasic <- numeric(length(candidate_breakpoints))

# Loop through candidate breakpoints to find the one with lowest AICc
for (bp_index in seq_along(candidate_breakpoints)) {
  candidate_bp <- candidate_breakpoints[bp_index]
  
  # Create "segment variable" that is 0 above breakpoint, linear below
  segment_variable <- ifelse(data$Treatment < candidate_bp, data$Treatment - candidate_bp, 0)
  
  tryCatch({
    segment_fit <- lme(PheOx ~ segment_variable, data = data, random = ~ 1 | Subject) #with random intercept per subject
    AICcs_biphasic[bp_index] <- compute_AICc(segment_fit, n_full)
  }, error = function(e) {
    AICcs_biphasic[bp_index] <- NA
  })
}

# Identify the optimal breakpoint (lowest AICc)
optimal_index <- which.min(AICcs_biphasic)
optimal_breakpoint <- candidate_breakpoints[optimal_index]
aicc_opt <- AICcs_biphasic[optimal_index]

# 95% CI for breakpoint via AICc +4 band
in_ci_mask <- !is.na(AICcs_biphasic) & (AICcs_biphasic <= aicc_opt + 4)  # since aicc_opt is the minimum

# Restrict to the contiguous region around the optimal breakpoint
  # Find contiguous runs of TRUE values in in_ci_mask
rle_mask <- rle(in_ci_mask)
ends <- cumsum(rle_mask$lengths)
starts <- c(1, head(ends, -1) + 1)

  # Identify which run contains the optimal breakpoint
opt_run <- which(sapply(seq_along(starts), function(i) {
  any(starts[i]:ends[i] == optimal_index)
}))

  # CI bounds from that contiguous run only
bp_ci_low <- candidate_breakpoints[starts[opt_run]]
bp_ci_high <- candidate_breakpoints[ends[opt_run]]

# Plot AICc vs candidate breakpoints (with CI lines)
AICc_plot_data <- data.frame(Breakpoint = candidate_breakpoints, AICc = AICcs_biphasic)
ggplot(AICc_plot_data, aes(x = Breakpoint, y = AICc)) +
  geom_line(color = "blue") +
  annotate("point", x = optimal_breakpoint, y = aicc_opt, color = "red", size = 3) +
  geom_vline(xintercept = bp_ci_low,  linetype = "dashed") +
  geom_vline(xintercept = bp_ci_high, linetype = "dashed") +
  labs(title = "Biphasic Model: AICc vs Candidate Breakpoints",
       subtitle = paste0("Optimal Breakpoint = ", round(optimal_breakpoint, 2),
                         " (95% AICc band: ", round(bp_ci_low,2), "–", round(bp_ci_high,2), ")"),
       x = "Candidate Breakpoint (mg/kg/h)",
       y = "AICc") +
  theme_minimal()

# Fit final biphasic model using optimal breakpoint
data$final_segment_variable <- ifelse(data$Treatment < optimal_breakpoint,
                                      data$Treatment - optimal_breakpoint, 0)
biphasic_fit <- lme(PheOx ~ final_segment_variable, data = data, random = ~ 1 | Subject, control = lmeControl(opt = "optim", msMaxIter = 200, maxIter = 200))

# Extract R² and AIC values
r2_biphasic_marg_cond <- r.squaredGLMM(biphasic_fit)
aic_biphasic <- AIC(biphasic_fit)
aicc_biphasic <- compute_AICc(biphasic_fit, n_full)

# Coefficients for prediction
intercept_biphasic <- fixef(biphasic_fit)[1]
slope_biphasic <- fixef(biphasic_fit)[2]

# Prediction function for biphasic model
predict_biphasic <- function(Treatment_value) {
  segment_var <- ifelse(Treatment_value < optimal_breakpoint, Treatment_value - optimal_breakpoint, 0)
  intercept_biphasic + slope_biphasic * segment_var
}

# === 3. Nonlinear Decay Model ===
# Formula: PheOx = a * exp(-b * Treatment) + c
decay_results <- tryCatch({
start_vals <- c(a = max(data$PheOx) - min(data$PheOx), b = 0.1, c = min(data$PheOx)) # If the decay model does not converge, changing starting value b may be needed based on the data
decay_model <- nlme(PheOx ~ a * exp(-b * Treatment) + c,
                    data = data,
                    fixed = a + b + c ~ 1,
                    random = a + c ~ 1 | Subject, #If the decay model does not converge when various starting values for b have been tested, try using a as the only random factor
                    start = start_vals,
                    control = list(maxIter = 200, msMaxIter = 200))

# Compute pseudo-R² for nonlinear model because regular R² does not work for nlme
fitted_vals <- fitted(decay_model)
residuals_decay <- resid(decay_model)
SST <- sum((data$PheOx - mean(data$PheOx))^2)
SSR <- sum(residuals_decay^2)
pseudo_R2_decay_model <- 1 - (SSR / SST)

# Extract fixed-effect parameters
params_decay <- fixef(decay_model)
a_decay <- params_decay["a"]
b_decay <- params_decay["b"]
c_decay <- params_decay["c"]

# Store decay model results if convergence succeeds
list(
  success = TRUE,
  model = decay_model,
  pseudo_R2 = pseudo_R2_decay_model,
  a = a_decay, b = b_decay, c = c_decay,
  aic = AIC(decay_model),
  aicc = compute_AICc(decay_model, n_full),
  pvals = summary(decay_model)$tTable[, "p-value"],
  half_life = ifelse(b_decay > 0, log(2) / b_decay, NA_real_),  # AA intake to reach 50% of amplitude
  t_at_95pct = ifelse(b_decay > 0, log(20) / b_decay, NA_real_) # AA intake to reach 95% of asymptote (remaining 5%)
)

}, error = function(e) {
  message("⚠️ Decay model did not converge: ", e$message)
  list(
    success = FALSE,
    model = NULL,
    pseudo_R2 = NA,
    a = NA, b = NA, c = NA,
    aic = NA,
    aicc = NA,
    pvals = c(a = NA, b = NA, c = NA),
    half_life = NA,
    t_at_95pct = NA
  )
})

# === Extract p-values for linear & biphasic models ===
pvals_linear <- summary(linear_fit)$tTable[, "p-value"]
pvals_biphasic <- summary(biphasic_fit)$tTable[, "p-value"]

# === Create and export Summary Table including ΔAICc and Akaike weights ===
all_aicc <- c(aicc_linear, aicc_biphasic, decay_results$aicc)
delta_aicc <- all_aicc - min(all_aicc, na.rm = TRUE)
akaike_weights <- exp(-0.5 * delta_aicc) / sum(exp(-0.5 * delta_aicc), na.rm = TRUE)

summary_table <- data.frame(
  Model = c("Linear", "Biphasic", "Decay"),
  AIC = c(aic_linear, aic_biphasic, decay_results$aic),
  AICc = all_aicc,
  Delta_AICc = delta_aicc,
  Akaike_weight = akaike_weights,
  R2_marginal = c(r2_linear_marg_cond[1], r2_biphasic_marg_cond[1], NA),
  R2_conditional = c(r2_linear_marg_cond[2], r2_biphasic_marg_cond[2], NA),
  Pseudo_R2 = c(NA, NA, decay_results$pseudo_R2),
  
  Intercept = c(intercept_linear, intercept_biphasic, NA),
  Intercept_p = c(pvals_linear["(Intercept)"], pvals_biphasic["(Intercept)"], NA),
  
  Slope_or_b = c(slope_linear, slope_biphasic, decay_results$b),
  Slope_or_b_p = c(pvals_linear["Treatment"], pvals_biphasic["final_segment_variable"], decay_results$pvals["b"]),
  
  Breakpoint_or_a = c(NA, optimal_breakpoint, decay_results$a),
  Breakpoint_or_a_p = c(NA, NA, decay_results$pvals["a"]),
  
  c_param = c(NA, NA, decay_results$c),
  c_param_p = c(NA, NA, decay_results$pvals["c"]),
  
  Breakpoint_95CI_low  = c(NA, bp_ci_low, NA),
  Breakpoint_95CI_high = c(NA, bp_ci_high, NA),
  Half_life_Treatment  = c(NA, NA, decay_results$half_life),
  T_at_95pct_asymptote = c(NA, NA, decay_results$t_at_95pct)
)

write.xlsx(summary_table, "PheOx_Summary_Model_Comparison.xlsx", rowNames = FALSE) # specify file name for summary table of model comparison

# === Generate predictions for plotting ===
prediction_grid <- data.frame(Treatment = seq(min(data$Treatment), max(data$Treatment), length.out = 200))
prediction_grid$PheOx_linear_pred <- predict_linear(prediction_grid$Treatment)
prediction_grid$PheOx_biphasic_pred <- predict_biphasic(prediction_grid$Treatment)

if (decay_results$success) {
  predict_decay <- function(Treatment_value) {
    decay_results$a * exp(-decay_results$b * Treatment_value) + decay_results$c
  }
  prediction_grid$PheOx_decay_pred <- predict_decay(prediction_grid$Treatment)
} else {
  prediction_grid$PheOx_decay_pred <- NA
}

# Reshape for ggplot
prediction_grid_long <- prediction_grid %>%
  pivot_longer(cols = starts_with("PheOx_"),
               names_to = "Model", values_to = "Fit")

# Plot observed vs fitted lines for all models
ggplot(data, aes(x = Treatment, y = PheOx)) +
  geom_point(alpha = 0.5, size = 1.5) +
  geom_line(data = prediction_grid_long, aes(x = Treatment, y = Fit, color = Model),
            linewidth = 1.2) +
  labs(color = "Model",
       title = "Model Fits: PheOx vs Treatment",
       subtitle = paste("Biphasic Breakpoint at", round(optimal_breakpoint, 2),
                        " (95% AICc band:", round(bp_ci_low,2), "–", round(bp_ci_high,2), ")"),
       x = "Treatment (mg/kg/h)",
       y = "PheOx") +
  theme_minimal() +
  theme(plot.title = element_text(size = 14, face = "bold"))

# Export predictions to XLSX
predictions_export <- data.frame(
  Treatment = prediction_grid$Treatment,
  Linear = prediction_grid$PheOx_linear_pred,
  biphasic = prediction_grid$PheOx_biphasic_pred,
  Decay = prediction_grid$PheOx_decay_pred
)

write.xlsx(predictions_export, "PheOx_Model_Predictions.xlsx", rowNames = FALSE) # specify file name for model predictions