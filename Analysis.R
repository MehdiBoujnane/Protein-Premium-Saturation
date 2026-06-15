library(tidyverse)
library(logitr)
library(ggplot2)

# 1. LOAD RAW DATA

raw <- read.csv(
  "Protein Bar Study - Mehdi Boujnane_8 June 2026_19.49.csv",
  header           = TRUE,
  stringsAsFactors = FALSE
)

raw <- raw[-c(1, 2), ]
rownames(raw) <- NULL
cat("Raw rows loaded:", nrow(raw), "\n")


# 2. REMOVE INCOMPLETE AND PREVIEW RESPONSES

df <- raw %>%
  mutate(Finished = as.integer(Finished)) %>%
  filter(
    Finished == 1,
    DistributionChannel != "preview"
  )
cat("After removing incomplete and previews:", nrow(df), "\n")


# 3. ATTENTION CHECK EXCLUSIONS
## Exclude only if BOTH failed

df <- df %>%
  rename(
    att_check_1 = ATTENTION.CHECK.1,
    att_check_2 = ATTENTION.CHECK.2
  ) %>%
  mutate(
    ac1         = as.integer(att_check_1),
    ac2         = as.integer(att_check_2),
    failed_ac1  = (ac1 != 1),
    failed_ac2  = (ac2 != 2),
    failed_both = failed_ac1 & failed_ac2
  )

cat("Failed attention check 1:", sum(df$failed_ac1, na.rm = TRUE), "\n")
cat("Failed attention check 2:", sum(df$failed_ac2, na.rm = TRUE), "\n")
cat("Failed BOTH (excluded):  ", sum(df$failed_both, na.rm = TRUE), "\n")

df <- df %>% filter(!failed_both)
cat("After attention check exclusion:", nrow(df), "\n")


# 4. MANIPULATION CHECK

df <- df %>%
  mutate(
    CONDITION   = as.integer(CONDITION),
    manip_check = case_when(
      CONDITION == 0 ~ as.numeric(Q16_1),
      CONDITION == 1 ~ as.numeric(Q17_1)
    )
  )

cat("\n--- MANIPULATION CHECK ---\n")
manip_summary <- df %>%
  group_by(CONDITION) %>%
  summarise(
    n    = n(),
    mean = round(mean(manip_check, na.rm = TRUE), 2),
    sd   = round(sd(manip_check,   na.rm = TRUE), 2),
    .groups = "drop"
  )
print(manip_summary)

t_res <- t.test(
  df %>% filter(CONDITION == 1) %>% pull(manip_check),
  df %>% filter(CONDITION == 0) %>% pull(manip_check)
)
cat("t =", round(t_res$statistic, 3),
    "| df =", round(t_res$parameter, 1),
    "| p =", format.pval(t_res$p.value, digits = 3), "\n")

df <- df %>%
  mutate(manip_fail = case_when(
    CONDITION == 0 & manip_check >= 4 ~ TRUE,
    CONDITION == 1 & manip_check <= 4 ~ TRUE,
    TRUE ~ FALSE
  ))
cat("Manipulation check failures flagged:", sum(df$manip_fail, na.rm = TRUE), "\n")


# 5. COVARIATES AND DESCRIPTIVES

df <- df %>%
  mutate(
    Q1_1 = as.numeric(Q1_1),
    Q1_2 = as.numeric(Q1_2),
    Q1_3 = as.numeric(Q1_3),
    Q1_4 = as.numeric(Q1_4),
    Q1_5 = as.numeric(Q1_5),
    exercise_freq   = as.numeric(Q5.1),
    supplement_use  = as.numeric(Q6.1),
    bar_freq        = as.numeric(Q7.1),
    label_attention = as.numeric(Q8.1),
    age             = as.numeric(Q9.1),
    gender          = as.numeric(Q10.1),
    education       = as.numeric(Q11),
    country         = as.numeric(Q12)
  ) %>%
  mutate(
    hc_score = rowMeans(cbind(Q1_1, Q1_2, Q1_3, Q1_4, Q1_5), na.rm = TRUE),
    resp_id  = row_number()
  )

cat("\n--- SAMPLE DESCRIPTIVES ---\n")
cat("Total respondents:", nrow(df), "\n")
cat("Low  saturation (CONDITION=0):", sum(df$CONDITION == 0), "\n")
cat("High saturation (CONDITION=1):", sum(df$CONDITION == 1), "\n")

cat("\nAge (1=18-24, 2=25-34, 3=35-44, 4=45-54, 5=55+):\n")
print(table(df$age))

cat("\nGender (1=Male, 2=Female, 3=Non-binary, 4=Prefer not to say):\n")
print(table(df$gender))

cat("\nEducation (1=Secondary, 2=Bachelor, 3=Master, 4=PhD, 5=Other):\n")
print(table(df$education))

cat("\nCountry (1=Netherlands, 2=Other):\n")
print(table(df$country))

cat("\nHealth consciousness (1-7): Mean =",
    round(mean(df$hc_score, na.rm = TRUE), 2),
    "| SD =", round(sd(df$hc_score, na.rm = TRUE), 2), "\n")

cat("\nExercise frequency (1=Never, 2=1-2x/week, 3=3-4x/week, 4=5+x/week):\n")
print(table(df$exercise_freq))

cat("\nProtein supplement use (1=Regularly, 2=Occasionally, 3=No):\n")
print(table(df$supplement_use))

cat("\nProtein bar purchase frequency (1=Never, 2=<1/month, 3=1-3x/month, 4=Weekly+):\n")
print(table(df$bar_freq))

cat("\nNutrition label attention (1=Never, 2=Rarely, 3=Sometimes, 4=Often, 5=Always):\n")
print(table(df$label_attention))


# 6. CONJOINT DESIGN MATRIX

design <- tribble(
  ~task, ~alt, ~price, ~claim, ~protein_g, ~sugar_g, ~brand,
  1,  1,  1.99,  0,  10,   2,  0,
  1,  2,  2.49,  1,  25,   8,  1,
  2,  1,  2.49,  1,  15,   2,  1,
  2,  2,  1.99,  0,  20,  16,  0,
  3,  1,  3.49,  0,  10,   2,  1,
  3,  2,  2.49,  1,  25,   8,  0,
  4,  1,  3.49,  1,  20,  16,  0,
  4,  2,  2.49,  0,  10,   8,  1,
  5,  1,  1.99,  0,  15,   8,  1,
  5,  2,  1.49,  1,  20,   2,  0,
  6,  1,  1.49,  0,  15,   8,  1,
  6,  2,  2.49,  1,  10,  16,  0,
  7,  1,  2.49,  0,  20,   8,  0,
  7,  2,  1.99,  1,  25,   2,  1,
  8,  1,  2.49,  0,  10,   2,  0,
  8,  2,  1.49,  1,  15,  16,  1,
  9,  1,  3.49,  1,  25,  16,  1,
  9,  2,  1.49,  0,  20,   8,  0,
  10, 1,  3.49,  1,  25,   8,  0,
  10, 2,  2.49,  0,  20,  16,  1
)


# 7. RESHAPE TO LONG FORMAT

choice_cols <- c("Q1","Q2","Q3","Q4","Q5","Q6","Q7","Q8","Q9","Q10")

choices_long <- df %>%
  select(resp_id, CONDITION, hc_score, exercise_freq, supplement_use,
         bar_freq, label_attention, manip_fail, all_of(choice_cols)) %>%
  pivot_longer(
    cols      = all_of(choice_cols),
    names_to  = "task_col",
    values_to = "chosen_alt"
  ) %>%
  mutate(
    task       = as.integer(str_remove(task_col, "Q")),
    chosen_alt = as.integer(chosen_alt)
  ) %>%
  select(-task_col)

long_ab <- choices_long %>%
  left_join(design, by = "task", relationship = "many-to-many") %>%
  mutate(chosen = as.integer(chosen_alt == alt))

long_nopurchase <- choices_long %>%
  mutate(
    alt       = 3L,
    price     = 0,
    claim     = 0,
    protein_g = 0,
    sugar_g   = 0,
    brand     = 0,
    chosen    = as.integer(chosen_alt == 3)
  )

long_data <- bind_rows(long_ab, long_nopurchase) %>%
  arrange(resp_id, task, alt) %>%
  mutate(obs_id = as.numeric(factor(paste(resp_id, task, sep = "_"))))

cat("\nLong format rows:", nrow(long_data),
    "| Expected:", nrow(df) * 10 * 3, "\n")

chosen_check <- long_data %>%
  group_by(obs_id) %>%
  summarise(n_chosen = sum(chosen), .groups = "drop")
cat("Obs with exactly 1 chosen:", sum(chosen_check$n_chosen == 1), "\n")
cat("Obs with 0 chosen (problem):", sum(chosen_check$n_chosen == 0), "\n")
cat("Obs with >1 chosen (problem):", sum(chosen_check$n_chosen > 1), "\n")


# 8. MODEL 1 - BASELINE MIXED LOGIT (H1, H2, H3a)

cat("\n--- MODEL 1: BASELINE MIXED LOGIT ---\n")

m1 <- logitr(
  data     = long_data,
  outcome  = "chosen",
  obsID    = "obs_id",
  pars     = c("price", "claim", "protein_g", "sugar_g", "brand"),
  randPars = c(claim = "n", protein_g = "n", sugar_g = "n", brand = "n"),
  numDraws = 500,
  numCores = 1
)
summary(m1)


# 9. MODEL 2 – EXTENDED MIXED LOGIT (H3b, H4)
## Reduced random structure for convergence: only protein_g and sugar_g random

cat("\n--- MODEL 2: EXTENDED MIXED LOGIT ---\n")

long_data <- long_data %>%
  mutate(
    claim_x_sugar        = claim * sugar_g,
    claim_x_saturation   = claim * CONDITION,
    protein_x_saturation = protein_g * CONDITION
  )

m2 <- logitr(
  data     = long_data,
  outcome  = "chosen",
  obsID    = "obs_id",
  pars     = c("price", "claim", "protein_g", "sugar_g", "brand",
               "claim_x_sugar", "claim_x_saturation"),
  randPars = c(protein_g = "n", sugar_g = "n"),
  numDraws = 1000,
  numCores = 1
)
summary(m2)


# 10. MODEL FIT COMPARISON

cat("\n--- MODEL FIT COMPARISON ---\n")
cat("Model 1 | LL:", round(logLik(m1), 3),
    "| AIC:", round(AIC(m1), 3),
    "| BIC:", round(BIC(m1), 3), "\n")
cat("Model 2 | LL:", round(logLik(m2), 3),
    "| AIC:", round(AIC(m2), 3),
    "| BIC:", round(BIC(m2), 3), "\n")


# 11. WTP CALCULATIONS WITH CONFIDENCE INTERVALS

cat("\n--- WTP ESTIMATES WITH 95% CONFIDENCE INTERVALS ---\n")

wtp_ci <- function(model, attr_name, price_name = "price", alpha = 0.05) {
  coefs    <- coef(model)
  vcov_mat <- vcov(model)
  
  b_attr  <- coefs[attr_name]
  b_price <- coefs[price_name]
  wtp     <- -b_attr / b_price
  
  var_attr  <- vcov_mat[attr_name,  attr_name]
  var_price <- vcov_mat[price_name, price_name]
  cov_ap    <- vcov_mat[attr_name,  price_name]
  
  var_wtp <- (1/b_price^2) * var_attr +
    (b_attr^2 / b_price^4) * var_price -
    2 * (b_attr / b_price^3) * cov_ap
  
  se_wtp  <- sqrt(abs(var_wtp))
  z       <- qnorm(1 - alpha/2)
  
  data.frame(
    attribute = attr_name,
    wtp       = round(wtp, 3),
    se        = round(se_wtp, 3),
    ci_lower  = round(wtp - z * se_wtp, 3),
    ci_upper  = round(wtp + z * se_wtp, 3)
  )
}

# Model 1 WTP
cat("\nModel 1 WTP with 95% CIs:\n")
wtp_ci_m1 <- bind_rows(
  wtp_ci(m1, "claim"),
  wtp_ci(m1, "protein_g"),
  wtp_ci(m1, "sugar_g"),
  wtp_ci(m1, "brand")
)
print(wtp_ci_m1)

# Model 2 coefficients and vcov
coefs_m2 <- coef(m2)
vcov_m2  <- vcov(m2)
b_price  <- coefs_m2["price"]
var_price <- vcov_m2["price", "price"]
z <- qnorm(0.975)

# H4: conditional WTP for claim by saturation condition
cat("\nModel 2 – Claim WTP by saturation condition (H4):\n")

# Low saturation (CONDITION=0): WTP = -claim / price
wtp_low_ci <- wtp_ci(m2, "claim")
cat("Low saturation:\n"); print(wtp_low_ci)

# High saturation (CONDITION=1): WTP = -(claim + claim x saturation) / price
b_combined   <- coefs_m2["claim"] + coefs_m2["claim_x_saturation"]
wtp_high     <- -b_combined / b_price

var_claim    <- vcov_m2["claim", "claim"]
var_cxs      <- vcov_m2["claim_x_saturation", "claim_x_saturation"]
cov_c_cxs    <- vcov_m2["claim", "claim_x_saturation"]
var_combined <- var_claim + var_cxs + 2 * cov_c_cxs
cov_comb_p   <- vcov_m2["claim", "price"] + vcov_m2["claim_x_saturation", "price"]

var_wtp_high <- (1/b_price^2) * var_combined +
  (b_combined^2 / b_price^4) * var_price -
  2 * (b_combined / b_price^3) * cov_comb_p
se_high <- sqrt(abs(var_wtp_high))

cat("High saturation:\n")
cat("  WTP =", round(wtp_high, 3),
    "| SE =", round(se_high, 3),
    "| 95% CI [", round(wtp_high - z*se_high, 3), ",",
    round(wtp_high + z*se_high, 3), "]\n")

cat("WTP dilution (low - high):",
    round(as.numeric(wtp_low_ci$wtp) - wtp_high, 3), "\n")

# H3b: WTP for sugar by claim presence
cat("\nModel 2 – Sugar WTP by claim presence (H3b):\n")

# Without claim
wtp_sugar_ci <- wtp_ci(m2, "sugar_g")
cat("Without claim:\n"); print(wtp_sugar_ci)

# With claim: WTP = -(sugar_g + claim_x_sugar) / price
b_sugar_claim  <- coefs_m2["sugar_g"] + coefs_m2["claim_x_sugar"]
wtp_sc         <- -b_sugar_claim / b_price

var_sugar      <- vcov_m2["sugar_g", "sugar_g"]
var_cxsugar    <- vcov_m2["claim_x_sugar", "claim_x_sugar"]
cov_s_cxs      <- vcov_m2["sugar_g", "claim_x_sugar"]
var_scombined  <- var_sugar + var_cxsugar + 2 * cov_s_cxs
cov_sc_p       <- vcov_m2["sugar_g", "price"] + vcov_m2["claim_x_sugar", "price"]

var_wtp_sc <- (1/b_price^2) * var_scombined +
  (b_sugar_claim^2 / b_price^4) * var_price -
  2 * (b_sugar_claim / b_price^3) * cov_sc_p
se_sc <- sqrt(abs(var_wtp_sc))

cat("With claim:\n")
cat("  WTP =", round(wtp_sc, 3),
    "| SE =", round(se_sc, 3),
    "| 95% CI [", round(wtp_sc - z*se_sc, 3), ",",
    round(wtp_sc + z*se_sc, 3), "]\n")


# 11b. PLOTS

# PLOT 1: WTP estimates with 95% CIs (Model 1 main attributes)
wtp_plot1 <- data.frame(
  attribute = c("Protein claim\n(H2)", "Protein content\nper gram (H1)",
                "Sugar content\nper gram (H3a)", "National brand"),
  wtp       = c(-0.415, 0.372, -0.265, 0.624),
  ci_lower  = c(-0.763, 0.317, -0.325, 0.348),
  ci_upper  = c(-0.067, 0.427, -0.205, 0.900)
)

# Order by WTP value
wtp_plot1$attribute <- factor(wtp_plot1$attribute,
                              levels = wtp_plot1$attribute[order(wtp_plot1$wtp)])

p1 <- ggplot(wtp_plot1, aes(x = wtp, y = attribute)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper),
                 height = 0.2, color = "black", linewidth = 0.6) +
  geom_point(size = 3.5, color = "black", fill = "white", shape = 21, stroke = 1.2) +
  scale_x_continuous(labels = function(x) paste0("€", sprintf("%.2f", x)),
                     limits = c(-1.0, 1.2),
                     breaks = seq(-1.0, 1.2, by = 0.2)) +
  labs(
    title    = "Figure 1. Willingness-to-Pay Estimates with 95% Confidence Intervals",
    subtitle = "Model 1 baseline mixed logit",
    x        = "WTP (EUR per unit)",
    y        = NULL
  ) +
  theme_minimal(base_size = 11, base_family = "serif") +
  theme(
    plot.title    = element_text(size = 11, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 10, color = "grey40", hjust = 0),
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.text.y        = element_text(size = 10),
    plot.margin        = margin(10, 20, 10, 10)
  )

ggsave("Figure1_WTP_estimates.png", plot = p1,
       width = 7, height = 4, dpi = 300, bg = "white")
cat("Figure 1 saved.\n")


# PLOT 2: Claim WTP by saturation condition (H4)
wtp_plot2 <- data.frame(
  condition = factor(c("Low saturation\n(2 in 10 bars)", "High saturation\n(8 in 10 bars)"),
                     levels = c("Low saturation\n(2 in 10 bars)", "High saturation\n(8 in 10 bars)")),
  wtp       = c(4.929, 3.718),
  ci_lower  = c(2.339, 1.472),
  ci_upper  = c(7.519, 5.964)
)

p2 <- ggplot(wtp_plot2, aes(x = condition, y = wtp)) +
  geom_col(fill = c("grey30", "grey70"), width = 0.5, color = "black", linewidth = 0.4) +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper),
                width = 0.12, color = "black", linewidth = 0.7) +
  geom_text(aes(label = paste0("€", sprintf("%.2f", wtp))),
            vjust = -0.8, size = 3.5, fontface = "bold", family = "serif") +
  annotate("segment",
           x = 1, xend = 2,
           y = max(wtp_plot2$ci_upper) + 0.4,
           yend = max(wtp_plot2$ci_upper) + 0.4,
           color = "black", linewidth = 0.5) +
  annotate("text",
           x = 1.5, y = max(wtp_plot2$ci_upper) + 0.7,
           label = paste0("\u0394 = \u20ac1.21 (p < .001)"),
           size = 3.2, family = "serif") +
  scale_y_continuous(labels = function(x) paste0("€", x),
                     limits = c(0, 10),
                     breaks = seq(0, 10, by = 2)) +
  labs(
    title    = "Figure 2. WTP for Protein Claim by Saturation Condition (H4)",
    subtitle = "Model 2 conditional estimates; error bars = 95% CI",
    x        = NULL,
    y        = "WTP for protein claim (EUR)"
  ) +
  theme_minimal(base_size = 11, base_family = "serif") +
  theme(
    plot.title         = element_text(size = 11, face = "bold", hjust = 0),
    plot.subtitle      = element_text(size = 10, color = "grey40", hjust = 0),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.text.x        = element_text(size = 10),
    plot.margin        = margin(10, 20, 10, 10)
  )

ggsave("Figure2_H4_saturation.png", plot = p2,
       width = 6, height = 5, dpi = 300, bg = "white")
cat("Figure 2 saved.\n")


# PLOT 3: Sugar WTP by claim presence (H3b)
wtp_plot3 <- data.frame(
  condition = factor(c("Without protein claim", "With protein claim"),
                     levels = c("Without protein claim", "With protein claim")),
  wtp       = c(-0.058, -0.535),
  ci_lower  = c(-0.159, -0.773),
  ci_upper  = c( 0.044, -0.297),
  significant = c(FALSE, TRUE)
)

p3 <- ggplot(wtp_plot3, aes(x = condition, y = wtp)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.5) +
  geom_col(aes(fill = significant), width = 0.5, color = "black", linewidth = 0.4) +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper),
                width = 0.12, color = "black", linewidth = 0.7) +
  geom_text(aes(label = paste0("€", sprintf("%.3f", wtp))),
            vjust = 1.6, size = 3.5, fontface = "bold", family = "serif",
            color = "white") +
  annotate("text", x = 1, y = 0.08,
           label = "n.s.", size = 3.2, family = "serif", color = "grey40") +
  annotate("text", x = 2, y = 0.08,
           label = "p < .001", size = 3.2, family = "serif", color = "grey40") +
  scale_fill_manual(values = c("FALSE" = "grey75", "TRUE" = "grey30"),
                    guide = "none") +
  scale_y_continuous(labels = function(x) paste0("€", sprintf("%.2f", x)),
                     limits = c(-0.9, 0.2),
                     breaks = seq(-0.9, 0.2, by = 0.2)) +
  labs(
    title    = "Figure 3. WTP per Gram of Sugar by Protein Claim Presence (H3b)",
    subtitle = "Model 2 conditional estimates; error bars = 95% CI; n.s. = not significant",
    x        = NULL,
    y        = "WTP per gram of sugar (EUR)"
  ) +
  theme_minimal(base_size = 11, base_family = "serif") +
  theme(
    plot.title         = element_text(size = 11, face = "bold", hjust = 0),
    plot.subtitle      = element_text(size = 10, color = "grey40", hjust = 0),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.text.x        = element_text(size = 10),
    plot.margin        = margin(10, 20, 10, 10)
  )

ggsave("Figure3_H3b_sugar_claim.png", plot = p3,
       width = 6, height = 5, dpi = 300, bg = "white")
cat("Figure 3 saved.\n")

cat("\nAll figures saved to your working directory.\n")


# 12. ROBUSTNESS 1 – CONDITIONAL LOGIT

cat("\n--- ROBUSTNESS 1: CONDITIONAL LOGIT ----\n")

m_clogit <- logitr(
  data    = long_data,
  outcome = "chosen",
  obsID   = "obs_id",
  pars    = c("price", "claim", "protein_g", "sugar_g", "brand",
              "claim_x_sugar", "claim_x_saturation")
)
summary(m_clogit)


# 13. ROBUSTNESS 2 – EXCLUDE MANIPULATION CHECK FAILURES

cat("\n--- ROBUSTNESS 2: EXCLUDE MANIPULATION FAILURES ---\n")

long_robust <- long_data %>% filter(!manip_fail)
cat("Respondents retained:", n_distinct(long_robust$resp_id), "\n")

m2_robust <- logitr(
  data     = long_robust,
  outcome  = "chosen",
  obsID    = "obs_id",
  pars     = c("price", "claim", "protein_g", "sugar_g", "brand",
               "claim_x_sugar", "claim_x_saturation"),
  randPars = c(protein_g = "n", sugar_g = "n"),
  numDraws = 1000,
  numCores = 1
)
summary(m2_robust)


# 14. ROBUSTNESS 3 – PROTEIN x SATURATION

cat("\n--- ROBUSTNESS 3: PROTEIN x SATURATION ---\n")

m2_explore <- logitr(
  data     = long_data,
  outcome  = "chosen",
  obsID    = "obs_id",
  pars     = c("price", "claim", "protein_g", "sugar_g", "brand",
               "claim_x_sugar", "claim_x_saturation",
               "protein_x_saturation"),
  randPars = c(protein_g = "n", sugar_g = "n"),
  numDraws = 1000,
  numCores = 1
)
summary(m2_explore)


# 15. HETEROGENEITY – HEALTH CONSCIOUSNESS SPLIT

cat("\n--- HETEROGENEITY: HEALTH CONSCIOUSNESS SPLIT ---\n")

hc_median <- median(df$hc_score, na.rm = TRUE)
cat("HC median:", hc_median, "\n")

df_hc   <- df %>% mutate(hc_high = hc_score >= hc_median)
long_hc <- long_data %>%
  left_join(df_hc %>% select(resp_id, hc_high), by = "resp_id")

m2_hc_high <- logitr(
  data     = long_hc %>% filter(hc_high == TRUE),
  outcome  = "chosen",
  obsID    = "obs_id",
  pars     = c("price", "claim", "protein_g", "sugar_g", "brand",
               "claim_x_sugar", "claim_x_saturation"),
  randPars = c(protein_g = "n", sugar_g = "n"),
  numDraws = 1000,
  numCores = 1
)

m2_hc_low <- logitr(
  data     = long_hc %>% filter(hc_high == FALSE),
  outcome  = "chosen",
  obsID    = "obs_id",
  pars     = c("price", "claim", "protein_g", "sugar_g", "brand",
               "claim_x_sugar", "claim_x_saturation"),
  randPars = c(protein_g = "n", sugar_g = "n"),
  numDraws = 1000,
  numCores = 1
)

cat("\nHigh HC:\n"); summary(m2_hc_high)
cat("\nLow HC:\n");  summary(m2_hc_low)


# 16. SAVE ALL OBJECTS

save(df, long_data, design,
     m1, m2, m_clogit, m2_robust, m2_explore, m2_hc_high, m2_hc_low,
     wtp_ci_m1,
     file = "thesis_models.RData")

cat("\nAll models saved to thesis_models.RData\n")