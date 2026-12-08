# Environmental differences between regions (SST, chl-a, wave height) and their correlation with the CHI
#
# 1. regional differences (Shapiro-Wilk, Wilcoxon)
# 2. Spearman correlations with the CHI and among the variables
#
# Input:  data/sites_CHI.csv, data/site_environment.csv
# Output: results/env_region_comparison.csv, env_correlations.csv
#         (the GAMs with the environmental variables are in 03_gam.R)


dir.create("results", showWarnings = FALSE)

sites <- read.csv("data/sites_CHI.csv")
env   <- read.csv("data/site_environment.csv")
sites <- merge(sites, env[, c("id", "chl_mean", "Hs_mean", "chl_dist_km", "wave_dist_km")], by = "id")
sites$SST    <- sites$avg_temp
sites$chl    <- sites$chl_mean
sites$Hs     <- sites$Hs_mean
sites$region <- factor(sites$region)

# sites whose nearest model cell is > 10 km away are left out (steps 1 and 2)
max_dist_km <- 10
far <- sites$chl_dist_km > max_dist_km | sites$wave_dist_km > max_dist_km
cat("Left out of the environmental analyses (model cell >", max_dist_km, "km away):",
    paste(sites$site[far], collapse = ", "), "\n")
env_sites <- sites[!far, ]

env_vars <- c("SST", "chl", "Hs")


# --- 1. Regional differences ---------------------------------------

region_comparison <- do.call(rbind, lapply(env_vars, function(v) {
  nas <- env_sites[[v]][env_sites$region == "NAS"]
  sal <- env_sites[[v]][env_sites$region == "SAL"]
  data.frame(variable     = v,
             NAS_median   = round(median(nas), 3),
             NAS_IQR      = paste(round(quantile(nas, c(0.25, 0.75)), 3), collapse = "-"),
             NAS_mean     = round(mean(nas), 3),
             NAS_SD       = round(sd(nas), 3),
             SAL_median   = round(median(sal), 3),
             SAL_IQR      = paste(round(quantile(sal, c(0.25, 0.75)), 3), collapse = "-"),
             SAL_mean     = round(mean(sal), 3),
             SAL_SD       = round(sd(sal), 3),
             shapiro_p_NAS = signif(shapiro.test(nas)$p.value, 3),
             shapiro_p_SAL = signif(shapiro.test(sal)$p.value, 3),
             W            = unname(wilcox.test(nas, sal, exact = FALSE)$statistic),
             p_value      = signif(wilcox.test(nas, sal, exact = FALSE)$p.value, 3))
}))
print(region_comparison)
write.csv(region_comparison, "results/env_region_comparison.csv", row.names = FALSE)


# --- 2. Correlations -----------------------------------------------

pairs <- list(c("CHI", "SST"), c("CHI", "chl"), c("CHI", "Hs"),
              c("SST", "chl"), c("SST", "Hs"), c("chl", "Hs"))
correlations <- do.call(rbind, lapply(pairs, function(p) {
  test <- cor.test(env_sites[[p[1]]], env_sites[[p[2]]], method = "spearman", exact = FALSE)
  data.frame(variable_1 = p[1], variable_2 = p[2], rho = round(unname(test$estimate), 2),
             p_value = signif(test$p.value, 3))
}))
print(correlations)
write.csv(correlations, "results/env_correlations.csv", row.names = FALSE)
