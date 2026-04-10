############################################################
# A1Q3 – Karl Preliminary Analysis
############################################################

## =========================================================
## 0. Load packages
## =========================================================
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")

pacman::p_load(
  readxl, dplyr, stringr, readr, tidyr, janitor,
  ggplot2, scales, broom, purrr, forcats, emmeans
)

theme_set(theme_minimal(base_size = 13))

## =========================================================
## 1. Read and clean data
## =========================================================
raw_path <- "../raw-data/FITFR-final-data-v3.xlsx"

df_raw <- read_excel(raw_path, skip = 1) |>
  clean_names()

print(names(df_raw))

df <- df_raw |>
  mutate(
    id = suppressWarnings(as.integer(id)),
    age = suppressWarnings(as.numeric(age)),
    age = if_else(age == -99, NA_real_, age),
    sex = str_to_title(str_trim(as.character(sex))),
    treatment = str_to_upper(str_trim(as.character(treatment))),
    smoker = str_to_upper(str_trim(as.character(smoker))),
    af = suppressWarnings(as.numeric(af)),
    pr = case_when(
      str_to_lower(str_trim(as.character(pr))) == "yes" ~ 1,
      str_to_lower(str_trim(as.character(pr))) == "no"  ~ 0,
      TRUE ~ NA_real_
    )
  ) |>
  filter(!is.na(id)) |>
  slice_head(n = 100) |>
  mutate(
    sex = factor(sex),
    treatment = factor(treatment),
    smoker = factor(smoker)
  )

snp_cols <- names(df)[str_detect(names(df), "^rs")]

dir.create("../data", showWarnings = FALSE, recursive = TRUE)
dir.create("../tabs", showWarnings = FALSE, recursive = TRUE)
dir.create("../figs", showWarnings = FALSE, recursive = TRUE)

write_csv(df, "../data/clean_data.csv")

cat("Sample size:", nrow(df), "\n")
cat("Variables:", ncol(df), "\n")
cat("SNP count:", length(snp_cols), "\n\n")

print(table(df$treatment, useNA = "ifany"))
print(table(df$sex, useNA = "ifany"))
print(table(df$smoker, useNA = "ifany"))

## =========================================================
## 2. Descriptive statistics
## =========================================================
overall_summary <- df |>
  summarise(
    n = n(),
    age_mean = mean(age, na.rm = TRUE),
    age_sd = sd(age, na.rm = TRUE),
    age_median = median(age, na.rm = TRUE),
    age_min = min(age, na.rm = TRUE),
    age_max = max(age, na.rm = TRUE),
    af_mean = mean(af, na.rm = TRUE),
    af_sd = sd(af, na.rm = TRUE),
    af_median = median(af, na.rm = TRUE),
    af_min = min(af, na.rm = TRUE),
    af_max = max(af, na.rm = TRUE),
    pr_yes_rate = mean(pr, na.rm = TRUE)
  )

by_treatment_summary <- df |>
  group_by(treatment) |>
  summarise(
    n = n(),
    age_mean = mean(age, na.rm = TRUE),
    age_sd = sd(age, na.rm = TRUE),
    af_mean = mean(af, na.rm = TRUE),
    af_sd = sd(af, na.rm = TRUE),
    pr_yes_rate = mean(pr, na.rm = TRUE),
    .groups = "drop"
  )

sex_summary <- df |>
  count(sex) |>
  mutate(prop = n / sum(n))

smoker_summary <- df |>
  count(smoker) |>
  mutate(prop = n / sum(n))

write_csv(overall_summary, "../tabs/overall_summary.csv")
write_csv(by_treatment_summary, "../tabs/by_treatment_summary.csv")
write_csv(sex_summary, "../tabs/sex_summary.csv")
write_csv(smoker_summary, "../tabs/smoker_summary.csv")

## =========================================================
## 3. Helper functions
## =========================================================
is_useful_covariate <- function(x) {
  if (is.factor(x)) {
    nlevels(droplevels(x)) >= 2
  } else {
    dplyr::n_distinct(x, na.rm = TRUE) >= 2
  }
}

prop_ci_df <- function(success, total) {
  if (is.na(total) || total == 0) {
    return(tibble(rate = NA_real_, lower = NA_real_, upper = NA_real_))
  }

  p <- success / total
  se <- sqrt(p * (1 - p) / total)

  tibble(
    rate = p,
    lower = pmax(0, p - 1.96 * se),
    upper = pmin(1, p + 1.96 * se)
  )
}

base_covars <- c("age", "sex", "smoker")
use_covars <- base_covars[sapply(df[base_covars], is_useful_covariate)]

cat("Covariates:", paste(use_covars, collapse = ", "), "\n")

make_formula <- function(outcome, include_treatment = TRUE, extra_terms = NULL) {
  rhs <- c(
    if (include_treatment) "treatment" else NULL,
    use_covars,
    extra_terms
  )
  rhs <- rhs[!is.na(rhs) & rhs != ""]
  as.formula(paste(outcome, "~", paste(rhs, collapse = " + ")))
}

## =========================================================
## 4. EDA
## =========================================================
p_age <- ggplot(df, aes(x = age)) +
  geom_histogram(bins = 15, fill = "#6baed6", alpha = 0.75) +
  labs(title = "Age distribution", x = "Age", y = "Count")

ggsave("../figs/age_distribution.png", plot = p_age, width = 6, height = 4, dpi = 300)

p_af <- ggplot(df, aes(x = af)) +
  geom_histogram(bins = 15, fill = "#74c476", alpha = 0.75) +
  labs(title = "AF distribution", x = "AF", y = "Count")

ggsave("../figs/af_distribution.png", plot = p_af, width = 6, height = 4, dpi = 300)

p_af_age <- ggplot(df, aes(x = age, y = af, colour = treatment)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm", se = FALSE) +
  labs(title = "AF vs age (by treatment)", x = "Age", y = "AF")

ggsave("../figs/af_vs_age_by_treatment.png", plot = p_af_age, width = 7, height = 5, dpi = 300)

p_pr_age <- ggplot(df, aes(x = age, y = pr, colour = treatment)) +
  geom_smooth(method = "glm", method.args = list(family = binomial()), se = FALSE) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(title = "Predicted PR vs age", x = "Age", y = "Probability")

ggsave("../figs/pr_vs_age_by_treatment.png", plot = p_pr_age, width = 7, height = 5, dpi = 300)

p_af_trt <- ggplot(df, aes(x = treatment, y = af, colour = treatment)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.6)

ggsave("../figs/af_by_treatment.png", plot = p_af_trt, width = 6.5, height = 4.5, dpi = 300)

pr_by_treatment <- df |>
  group_by(treatment) |>
  summarise(
    n = sum(!is.na(pr)),
    yes = sum(pr == 1, na.rm = TRUE),
    .groups = "drop"
  )

pr_by_treatment_ci <- map2_dfr(pr_by_treatment$yes, pr_by_treatment$n, prop_ci_df)
pr_by_treatment <- bind_cols(pr_by_treatment, pr_by_treatment_ci)

write_csv(pr_by_treatment, "../tabs/pr_by_treatment_summary.csv")

p_pr_trt <- ggplot(pr_by_treatment, aes(x = treatment, y = rate, fill = treatment)) +
  geom_col(alpha = 0.8) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.15) +
  scale_y_continuous(labels = percent_format(accuracy = 1))

ggsave("../figs/pr_by_treatment.png", plot = p_pr_trt, width = 6.5, height = 4.5, dpi = 300)

## =========================================================
## 5. Main models
## =========================================================
af_formula <- make_formula("af", TRUE)
mod_af <- lm(af_formula, data = df)

af_coef <- tidy(mod_af, conf.int = TRUE)
af_fit <- glance(mod_af)

write_csv(af_coef, "../tabs/model_af_coefficients.csv")
write_csv(af_fit, "../tabs/model_af_fit.csv")

af_formula_no_treat <- make_formula("af", FALSE)
mod_af_no_treat <- lm(af_formula_no_treat, data = df)

af_anova <- anova(mod_af_no_treat, mod_af)
write_csv(as.data.frame(af_anova), "../tabs/model_af_treatment_test.csv")

af_treatment_p <- af_anova$`Pr(>F)`[2]

emm_af <- emmeans(mod_af, specs = "treatment")
af_pairs <- contrast(emm_af, method = "pairwise", adjust = "tukey") |> tidy()

write_csv(af_pairs, "../tabs/model_af_tukey_pairs.csv")

pr_formula <- make_formula("pr", TRUE)
mod_pr <- glm(pr_formula, data = df, family = binomial())

pr_or <- tidy(mod_pr, conf.int = TRUE, exponentiate = TRUE)
pr_fit <- glance(mod_pr)

write_csv(pr_or, "../tabs/model_pr_odds_ratios.csv")
write_csv(pr_fit, "../tabs/model_pr_fit.csv")

pr_formula_no_treat <- make_formula("pr", FALSE)
mod_pr_no_treat <- glm(pr_formula_no_treat, data = df, family = binomial())

pr_lrt <- anova(mod_pr_no_treat, mod_pr, test = "LRT")
write_csv(as.data.frame(pr_lrt), "../tabs/model_pr_treatment_lrt.csv")

pr_treatment_p <- pr_lrt$`Pr(>Chi)`[2]

age_or_row <- pr_or |> filter(term == "age")

## =========================================================
## 6. SNP screening
## =========================================================
screen_one_snp_af <- function(snp) {
  full_formula <- make_formula("af", TRUE, snp)
  reduced_formula <- make_formula("af", TRUE)

  dat <- df |>
    select(all_of(unique(c("af", "treatment", use_covars, snp)))) |>
    mutate(across(all_of(snp), as.factor)) |>
    drop_na()

  if (nrow(dat) < 20) return(NULL)
  if (!is_useful_covariate(dat[[snp]])) return(NULL)

  fit0 <- try(lm(reduced_formula, data = dat), silent = TRUE)
  fit1 <- try(lm(full_formula, data = dat), silent = TRUE)

  if (inherits(fit0, "try-error") || inherits(fit1, "try-error")) return(NULL)

  a <- anova(fit0, fit1)

  tibble(snp = snp, p_value = a$`Pr(>F)`[2])
}

screen_one_snp_pr <- function(snp) {
  full_formula <- make_formula("pr", TRUE, snp)
  reduced_formula <- make_formula("pr", TRUE)

  dat <- df |>
    select(all_of(unique(c("pr", "treatment", use_covars, snp)))) |>
    mutate(across(all_of(snp), as.factor)) |>
    drop_na()

  if (nrow(dat) < 20) return(NULL)
  if (!is_useful_covariate(dat[[snp]])) return(NULL)

  fit0 <- try(glm(reduced_formula, data = dat, family = binomial()), silent = TRUE)
  fit1 <- try(glm(full_formula, data = dat, family = binomial()), silent = TRUE)

  if (inherits(fit0, "try-error") || inherits(fit1, "try-error")) return(NULL)

  a <- anova(fit0, fit1, test = "LRT")

  tibble(snp = snp, p_value = a$`Pr(>Chi)`[2])
}

af_snp_results <- map_dfr(snp_cols, screen_one_snp_af) |>
  mutate(p_adj_bh = p.adjust(p_value, "BH"), neglog10p = -log10(p_value)) |>
  arrange(p_value)

pr_snp_results <- map_dfr(snp_cols, screen_one_snp_pr) |>
  mutate(p_adj_bh = p.adjust(p_value, "BH"), neglog10p = -log10(p_value)) |>
  arrange(p_value)

write_csv(af_snp_results, "../tabs/af_snp_screen.csv")
write_csv(pr_snp_results, "../tabs/pr_snp_screen.csv")

top10_af <- af_snp_results |> slice_head(n = 10)
top10_pr <- pr_snp_results |> slice_head(n = 10)

write_csv(top10_af, "../tabs/top10_af_snps.csv")
write_csv(top10_pr, "../tabs/top10_pr_snps.csv")

## =========================================================
## 9. Done
## =========================================================
cat("All outputs saved.\n")
