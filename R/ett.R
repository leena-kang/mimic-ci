# Usage: Rscript --vanilla R/ett.R (from any directory), after R/setup.R. All paths resolve to this
# repository: reads data/ and .R-library/ (created by R/setup.R), writes results/ and figures/.
script <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
if (length(script)) setwd(dirname(dirname(normalizePath(script[1]))))
stopifnot(file.exists("R/cohort.R"))  # repository root
# Binary BMI (X = BMI > 25 vs 18.5 < BMI <= 25) and in-hospital mortality by baseline subgroup.
# Estimators: unadjusted contrast (TV), outcome regression, AIPW and a causal forest.
# Estimands: total effect (TE), z-specific TE within baseline subgroups, and the effect on the treated (ETT).
# Primary question: does the mortality risk difference vary by baseline subgroup?
# Treated-population and forest estimates are supplementary.
.libPaths(c(normalizePath(".R-library"), .libPaths()))
Sys.setenv(RICU_DATA_PATH = file.path(normalizePath("."), "data"), RICU_SRC_LOAD = "miiv")
for (p in c("results", "figures")) dir.create(p, showWarnings = FALSE)
started <- proc.time()[3]
library(splines)
library(ggplot2)
library(grf)
theme_set(theme_bw(base_size = 12))
set.seed(2026)
source("R/cohort.R")

# The binary exposure and eligibility criteria are set in cohort.R.
d[, cci_group := factor(pmin(cci, 3), levels = 0:3, labels = c("0", "1", "2", "3+"))]
d[, age_decile := cut(age, unique(quantile(age, seq(0, 1, .1))), include.lowest = TRUE)]
fwrite(d[, .(n = .N, deaths = sum(death), mortality = mean(death), mean_age = mean(age),
             female = mean(sex == "F"), mean_cci = mean(cci)), by = .(X)],
       "results/binary_cohort.csv")

# Subgroups. Age, sex and Charlson are baseline covariates (z-specific TE).
# Admission type is recorded after BMI (post-exposure), so its subgroups are descriptive only.
subgroups <- function(x) list(
  All = rep(TRUE, nrow(x)), Female = x$sex == "F", Male = x$sex == "M",
  `Age 18-64` = x$age < 65, `Age 65+` = x$age >= 65,
  `Charlson 0` = x$cci == 0, `Charlson 1+` = x$cci > 0,
  `Emergency/urgent` = x$admission_group == "Emergency/urgent",
  `Surgical/elective` = x$admission_group == "Surgical/elective",
  Observation = x$admission_group == "Observation")
group_names <- names(subgroups(d))
baseline_defined <- !group_names %in% c("Emergency/urgent", "Surgical/elective", "Observation")

# ---- Balance (ECDF of covariates by exposure group) ---------------------------------
balance <- melt(d[, .(X, age, cci)], id.vars = "X", variable.name = "Measure", value.name = "Value")
balance[, Measure := factor(Measure, labels = c("Age (years)", "Charlson score"))]
p_balance <- ggplot(balance, aes(Value, color = factor(X))) +
  stat_ecdf(linewidth = 0.8) +
  facet_wrap(~ Measure, scales = "free_x") +
  scale_color_discrete(name = "BMI > 25", labels = c("No", "Yes")) +
  labs(x = NULL, y = "Cumulative proportion")
ggsave("figures/ett_balance.png", p_balance, width = 8, height = 4, dpi = 150)

# ---- Estimators ---------------------------------------------------------------------
# Outcome model mu_x(z) and propensity score pi(z), both logistic.
f_mu <- death ~ X * (ns(age, 3) + sex + log1p(cci) + history)
f_pi <- X ~ ns(age, 3) + sex + log1p(cci) + history
clip01 <- function(p, eps = 1e-3) pmin(pmax(p, eps), 1 - eps)
estimates <- function(x) {
  mu <- glm(f_mu, data = x, family = binomial())
  pi <- clip01(predict(glm(f_pi, data = x, family = binomial()), type = "response"))
  mu1 <- predict(mu, newdata = transform(x, X = 1L), type = "response")
  mu0 <- predict(mu, newdata = transform(x, X = 0L), type = "response")
  X <- x$X; Y <- x$death
  psi <- mu1 - mu0 + X * (Y - mu1) / pi - (1 - X) * (Y - mu0) / (1 - pi)   # AIPW score
  sg <- subgroups(x)
  rbindlist(lapply(names(sg), function(g) {
    i <- sg[[g]]; t <- i & X == 1; u <- i & X == 0
    data.table(group = g,
      TV = mean(Y[t]) - mean(Y[u]),                      # association only
      ATE_reg = mean(mu1[i] - mu0[i]),                   # z-TE by regression standardization
      ETT_reg = mean(Y[t] - mu0[t]),                     # E[Y_1 - Y_0 | X=1, G=g]
      ETU_reg = mean(mu1[u] - Y[u]),                     # effect on the untreated (BMI <= 25)
      ATE_aipw = mean(psi[i]),                           # doubly robust
      ETT_aipw = sum(X[i] * (Y[i] - mu0[i]) - (1 - X[i]) * pi[i] / (1 - pi[i]) * (Y[i] - mu0[i])) / sum(X[i]),
      risk1 = mean(mu1[i]), risk0 = mean(mu0[i]))
  }))
}
point <- estimates(d)
# ETT/ETU/AIPW within a group require the group to be baseline (part of Z). For the post-BMI
# admission groups only the association (TV) and the descriptive standardized contrast are kept.
mask_l3 <- function(r) { r[!group %in% group_names[baseline_defined],
                          c("ETT_reg", "ETU_reg", "ATE_aipw", "ETT_aipw") := NA_real_]; r }
point <- mask_l3(point)
B <- as.integer(Sys.getenv("CI_BOOTSTRAPS", "500"))
stopifnot(B >= 500)
# Patient-level bootstrap, refitting both nuisance models in every resample.
boot <- mask_l3(rbindlist(lapply(seq_len(B), function(b) estimates(d[sample.int(nrow(d), replace = TRUE)])[, b := b])))
est_cols <- c("TV", "ATE_reg", "ETT_reg", "ETU_reg", "ATE_aipw", "ETT_aipw")
long <- melt(point[, c("group", est_cols), with = FALSE], id.vars = "group", variable.name = "estimand", value.name = "estimate")
ci <- melt(boot[, c("group", est_cols), with = FALSE], id.vars = "group", variable.name = "estimand")[
  , .(lower = quantile(value, .025, na.rm = TRUE), upper = quantile(value, .975, na.rm = TRUE), se = sd(value)), by = .(group, estimand)]
long <- merge(long, ci, by = c("group", "estimand"), sort = FALSE)
long <- long[!is.na(estimate)]
sg <- subgroups(d)
long[, n := vapply(sg[group], sum, numeric(1))]
long[, n_treated := vapply(group, function(g) sum(sg[[g]] & d$X == 1), numeric(1))]
long[, baseline_defined := baseline_defined[match(group, group_names)]]
long[, `:=`(estimate_pp = 100 * estimate, lower_pp = 100 * lower, upper_pp = 100 * upper, se_pp = 100 * se)]
# Direct ETT-minus-ATE and between-subgroup differences with bootstrap intervals.
diffs <- boot[!is.na(ETT_reg), .(ETT_minus_ATE = ETT_reg - ATE_reg), by = .(group, b)][
  , .(estimate_pp = 100 * mean(ETT_minus_ATE), lower_pp = 100 * quantile(ETT_minus_ATE, .025),
      upper_pp = 100 * quantile(ETT_minus_ATE, .975)), by = group]
diffs[, estimate_pp := 100 * (point$ETT_reg - point$ATE_reg)[match(group, point$group)]]
pairs <- list(`Age 65+ minus 18-64` = c("Age 65+", "Age 18-64"), `Female minus male` = c("Female", "Male"),
              `Charlson 1+ minus 0` = c("Charlson 1+", "Charlson 0"))
pair_diffs <- rbindlist(lapply(names(pairs), function(nm) {
  a <- pairs[[nm]][1]; c0 <- pairs[[nm]][2]
  rbindlist(lapply(c("ATE_reg", "ETT_reg"), function(e) {
    dlt <- boot[group == a][[e]] - boot[group == c0][[e]]
    data.table(comparison = nm, estimand = e,
               estimate_pp = 100 * (point[group == a][[e]] - point[group == c0][[e]]),
               lower_pp = 100 * quantile(dlt, .025), upper_pp = 100 * quantile(dlt, .975),
               p_wald = 2 * pnorm(-abs((point[group == a][[e]] - point[group == c0][[e]]) / sd(dlt))))
  }))
}))
pair_diffs[, p_holm := p.adjust(p_wald, method = "holm"), by = estimand]
fwrite(long[, .(group, estimand, n, n_treated, baseline_defined, estimate_pp, lower_pp, upper_pp, se_pp, bootstraps = B)],
       "results/ett_subgroups.csv")
fwrite(diffs, "results/ett_minus_ate.csv")
fwrite(pair_diffs, "results/ett_subgroup_differences.csv")

# E-value for the total risk ratio (VanderWeele and Ding, 2017), for the full binary cohort.
ev <- point[group == "All", .(group, risk_bmi_high = risk1, risk_bmi_low = risk0)]
ev[, trr := risk_bmi_low / risk_bmi_high]            # oriented so TRR > 1 means higher mortality at low BMI
ev[, e_value := trr + sqrt(trr * (trr - 1))]
fwrite(ev, "results/evalue.csv")

# ---- Causal forest (grf) ----------------------------------------------------------------
z <- model.matrix(~ age + sex + log1p(cci) + history, d)[, -1, drop = FALSE]
forest <- causal_forest(X = z, Y = d$death, W = d$X, num.trees = 2000, num.threads = 2, seed = 2026)
d[, cate := predict(forest)$predictions]
# Mean predicted conditional effect over all / treated / untreated,
# plus grf's doubly robust ATE / ETT / ETU (average_treatment_effect, target.sample).
populations <- data.table(population = c("All patients", "BMI > 25 (treated)", "BMI 18.5-25 (untreated)"),
                          target = c("all", "treated", "control"))
populations[, mean_predicted_pp := 100 * c(mean(d$cate), mean(d[X == 1, cate]), mean(d[X == 0, cate]))]
dr <- t(vapply(populations$target, function(t) average_treatment_effect(forest, target.sample = t), numeric(2)))
populations[, `:=`(dr_estimate_pp = 100 * dr[, 1], dr_lower_pp = 100 * (dr[, 1] - 1.96 * dr[, 2]),
                   dr_upper_pp = 100 * (dr[, 1] + 1.96 * dr[, 2]))]
fwrite(populations, "results/forest_binary_populations.csv")

# Subgroup ATE and ETT from the forest, for baseline-defined groups (covariate subsets are valid).
forest_sub <- rbindlist(lapply(group_names[baseline_defined], function(g) {
  i <- sg[[g]]
  rbindlist(lapply(c(ATE_forest = "all", ETT_forest = "treated"), function(t) {
    e <- average_treatment_effect(forest, target.sample = t, subset = i)
    data.table(group = g, n = sum(i), estimate_pp = 100 * e[1],
               lower_pp = 100 * (e[1] - 1.96 * e[2]), upper_pp = 100 * (e[1] + 1.96 * e[2]))
  }), idcol = "estimand")
}))
fwrite(forest_sub, "results/forest_binary_subgroups.csv")

# Effect by age decile and by Charlson group, with 95% CIs.
het <- rbindlist(lapply(c(age_decile = "age_decile", cci_group = "cci_group"), function(v) {
  rbindlist(lapply(levels(d[[v]]), function(g) {
    i <- d[[v]] == g
    e <- average_treatment_effect(forest, subset = i)
    data.table(group = g, n = sum(i), mean_predicted_pp = 100 * mean(d$cate[i]),
               estimate_pp = 100 * e[1], lower_pp = 100 * (e[1] - 1.96 * e[2]), upper_pp = 100 * (e[1] + 1.96 * e[2]))
  }))
}), idcol = "dimension")
fwrite(het, "results/forest_binary_heterogeneity.csv")

# ---- Figures ------------------------------------------------------------------------------
plot_long <- long[estimand %in% c("ATE_reg", "ETT_reg")]
plot_long[, estimand := factor(estimand, levels = c("ATE_reg", "ETT_reg"),
                               labels = c("TE (all patients in group): E[Y1 - Y0 | G]",
                                          "ETT (BMI > 25 patients in group): E[Y1 - Y0 | X=1, G]"))]
plot_long[, label := ifelse(baseline_defined, group, paste0(group, "*"))]
plot_long[, label := factor(label, levels = rev(unique(label)))]
p_ett <- ggplot(plot_long, aes(estimate_pp, label, color = estimand)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey50") +
  geom_errorbar(aes(xmin = lower_pp, xmax = upper_pp), width = 0.25, position = position_dodge(width = 0.6)) +
  geom_point(size = 2.3, position = position_dodge(width = 0.6)) +
  scale_color_manual(values = c("#215f9e", "#c0392b"), name = NULL) +
  labs(x = "Mortality difference, BMI > 25 vs BMI 18.5-25 (pp), 95% bootstrap CI", y = NULL,
       title = "Within-subgroup total effect (TE) vs effect on the treated (ETT)",
       caption = "* admission type is recorded after BMI: descriptive standardized contrast only, no ETT") +
  theme(legend.position = "bottom") + guides(color = guide_legend(nrow = 2))
ggsave("figures/ett_vs_ate_subgroups.png", p_ett, width = 8, height = 5.5, dpi = 150)

het[, panel := ifelse(dimension == "age_decile", "Age decile", "Prior Charlson score")]
het[, group := factor(paste0(group, "\n(n=", n, ")"),
                      levels = paste0(c(levels(d$age_decile), levels(d$cci_group)), "\n(n=", n[match(c(levels(d$age_decile), levels(d$cci_group)), group)], ")"))]
p_het <- ggplot(het, aes(group, estimate_pp)) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey50") +
  geom_errorbar(aes(ymin = lower_pp, ymax = upper_pp), width = 0.2, color = "#215f9e") +
  geom_line(aes(group = 1), color = "#215f9e") + geom_point(color = "#215f9e", size = 2) +
  facet_wrap(~ panel, scales = "free_x") +
  labs(x = NULL, y = "Effect of BMI > 25 on mortality (pp), 95% CI",
       title = "Causal forest: conditional effects by baseline group") +
  theme(axis.text.x = element_text(size = 8))
ggsave("figures/ett_forest_heterogeneity.png", p_het, width = 10, height = 4.5, dpi = 150)

fs <- copy(forest_sub)[, estimand := factor(estimand, labels = c("TE (forest AIPW)", "ETT (forest AIPW)"))]
fs[, group := factor(group, levels = rev(unique(group)))]
p_fs <- ggplot(fs, aes(estimate_pp, group, color = estimand)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey50") +
  geom_errorbar(aes(xmin = lower_pp, xmax = upper_pp), width = 0.25, position = position_dodge(width = 0.6)) +
  geom_point(size = 2.3, position = position_dodge(width = 0.6)) +
  scale_color_manual(values = c("#215f9e", "#c0392b"), name = NULL) +
  labs(x = "Mortality difference, BMI > 25 vs 18.5-25 (pp), 95% CI", y = NULL,
       title = "Forest-based TE vs ETT by baseline subgroup") +
  theme(legend.position = "bottom")
ggsave("figures/ett_vs_ate_forest.png", p_fs, width = 8, height = 4.5, dpi = 150)

print(long[estimand %in% c("TV", "ATE_reg", "ETT_reg", "ATE_aipw", "ETT_aipw"),
           .(group, estimand, n, n_treated, estimate_pp = round(estimate_pp, 2),
             lower_pp = round(lower_pp, 2), upper_pp = round(upper_pp, 2))])
print(populations); print(ev)
cat("Completed on", nrow(d), "patients; elapsed seconds:", proc.time()[3] - started, "\n")
# Record R and package versions only; drop machine-specific lines (library paths, locale, time zone).
info <- capture.output(sessionInfo())
info <- info[!(grepl("^(BLAS|LAPACK|locale|time zone|tzcode)", info) | grepl("UTF-8/", info, fixed = TRUE))]
writeLines(info[!(c(FALSE, head(info, -1) == "") & info == "")], "results/session-info.txt")  # collapse blank runs
