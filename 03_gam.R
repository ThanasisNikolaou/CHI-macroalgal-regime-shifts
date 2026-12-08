# Figure 5c: GAMs of canopy cover against the CHI and the environmental variables
#
# Candidate models (Tweedie, log link, REML), all fitted on the same sites:
#   NULL, CHI, SST, chl-a, Hs, SST + Hs, CHI + SST, CHI + chl-a, CHI + Hs, CHI + SST + Hs
# chl-a is not combined with SST or Hs because they are strongly correlated (05_environment.R).
#
# Input:  data/sites_CHI.csv, data/site_environment.csv
# Output: results/gam_model_selection.csv (Supplementary Table 5), results/gam_summary.txt,
#         results/gam_dharma_tests.csv, results/gam_sites.csv,
#         results/gam_significant_change.csv, results/gam_curve.csv,
#         figures/fig5_panel_gam.png (Figure 5c)
#         figures/supplementary figures/FigS4a_DHARMa_best_model.png, FigS4b_DHARMa_CHI_model.png

library(mgcv)
library(DHARMa)
library(gratia)
library(ggplot2)
library(dplyr)

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
dir.create("figures/supplementary figures", showWarnings = FALSE)


# --- Data ------------------------------------------------------------

sites <- read.csv("data/sites_CHI.csv")
env   <- read.csv("data/site_environment.csv")
sites <- merge(sites, env[, c("id", "chl_mean", "Hs_mean", "chl_dist_km", "wave_dist_km")], by = "id")

sites$SST     <- sites$avg_temp
sites$log_chl <- log10(sites$chl_mean)
sites$Hs      <- sites$Hs_mean
sites$region  <- factor(sites$region)

# sites with the nearest model cell > 10 km away are left out
sites <- sites[sites$chl_dist_km <= 10 & sites$wave_dist_km <= 10, ]
cat("Sites used:", nrow(sites), "\n")

write.csv(sites[, c("id", "site", "region", "CHI", "canopy_avg")], "results/gam_sites.csv", row.names = FALSE)


# --- Candidate models ------------------------------------------------

formulas <- list(
  "NULL"           = canopy_avg ~ 1,
  "CHI"            = canopy_avg ~ s(CHI, k = 4),
  "SST"            = canopy_avg ~ s(SST, k = 3),
  "chl-a"          = canopy_avg ~ s(log_chl, k = 3),
  "Hs"             = canopy_avg ~ s(Hs, k = 3),
  "SST + Hs"       = canopy_avg ~ s(SST, k = 3) + s(Hs, k = 3),
  "CHI + SST"      = canopy_avg ~ s(CHI, k = 4) + s(SST, k = 3),
  "CHI + chl-a"    = canopy_avg ~ s(CHI, k = 4) + s(log_chl, k = 3),
  "CHI + Hs"       = canopy_avg ~ s(CHI, k = 4) + s(Hs, k = 3),
  "CHI + SST + Hs" = canopy_avg ~ s(CHI, k = 4) + s(SST, k = 3) + s(Hs, k = 3)
)

models <- lapply(formulas, function(f) gam(f, family = tw(link = "log"), data = sites, method = "REML"))


# --- AIC, BIC and BIC weights ----------------------------------------

aic       <- sapply(models, AIC)
bic       <- sapply(models, BIC)
delta_bic <- bic - min(bic)
weight    <- exp(-delta_bic / 2) / sum(exp(-delta_bic / 2))

model_selection <- data.frame(
  model         = names(models),
  edf           = round(sapply(models, function(m) sum(m$edf)), 2),
  AIC           = round(aic, 1),
  delta_AIC     = round(aic - min(aic), 1),
  BIC           = round(bic, 1),
  delta_BIC     = round(delta_bic, 1),
  weight        = round(weight, 3),
  dev_explained = round(sapply(models, function(m) summary(m)$dev.expl), 3)
)
model_selection <- model_selection[order(model_selection$BIC), ]
rownames(model_selection) <- NULL

print(model_selection)
write.csv(model_selection, "results/gam_model_selection.csv", row.names = FALSE)


# --- Best model and best-ranked model with the CHI -------------------

best_name <- model_selection$model[1]
chi_name  <- model_selection$model[grepl("CHI", model_selection$model)][1]
cat("Best model:", best_name, "\n")
cat("Best-ranked model with the CHI:", chi_name, "\n")

gam_best <- models[[best_name]]
gam_chi  <- models[[chi_name]]
summary(gam_best)
summary(gam_chi)

capture.output(cat("Best model:", best_name, "\n\n"), summary(gam_best),
               cat("\n\nBest-ranked model with the CHI:", chi_name, "\n\n"), summary(gam_chi),
               file = "results/gam_summary.txt")

# residual diagnostics (Supplementary Figure 4a, b)
dharma_check <- function(model, name, file) {
  set.seed(123)
  sim_res <- simulateResiduals(fittedModel = model, n = 1000)

  png(file, width = 2400, height = 1200, res = 300)
  plot(sim_res, title = paste("DHARMa residual diagnostics:", name))
  dev.off()

  data.frame(model            = name,
             uniformity_p     = signif(testUniformity(sim_res, plot = FALSE)$p.value, 3),
             dispersion_p     = signif(testDispersion(sim_res, plot = FALSE)$p.value, 3),
             zero_inflation_p = signif(testZeroInflation(sim_res, plot = FALSE)$p.value, 3))
}

dharma_tests <- rbind(
  dharma_check(gam_best, best_name, "figures/supplementary figures/FigS4a_DHARMa_best_model.png"),
  dharma_check(gam_chi,  chi_name,  "figures/supplementary figures/FigS4b_DHARMa_CHI_model.png")
)
print(dharma_tests)
write.csv(dharma_tests, "results/gam_dharma_tests.csv", row.names = FALSE)


# --- First derivative of the CHI smooth (SiZer) ----------------------

set.seed(123)
deriv <- derivatives(gam_chi,
                     select   = "s(CHI)",
                     type     = "central",
                     n        = 200,
                     interval = "simultaneous",
                     n_sim    = 10000)

# significant slope: interval does not include 0
deriv$significant <- (deriv$.lower_ci > 0) | (deriv$.upper_ci < 0)

runs   <- rle(deriv$significant)
ends   <- cumsum(runs$lengths)
starts <- ends - runs$lengths + 1
significant_change <- data.frame(CHI_from = deriv$CHI[starts],
                                 CHI_to   = deriv$CHI[ends],
                                 significant = runs$values) %>%
  filter(significant)
significant_change

write.csv(significant_change, "results/gam_significant_change.csv", row.names = FALSE)


# --- Figure 5c -------------------------------------------------------
# CHI curve with the other terms at their median

newdata <- data.frame(CHI     = seq(min(sites$CHI), max(sites$CHI), length.out = 200),
                      SST     = median(sites$SST),
                      log_chl = median(sites$log_chl),
                      Hs      = median(sites$Hs))
pred <- predict(gam_chi, newdata, type = "link", se.fit = TRUE)

curve <- data.frame(CHI   = newdata$CHI,
                    fit   = exp(pred$fit),
                    upper = exp(pred$fit + 1.96 * pred$se.fit),
                    lower = exp(pred$fit - 1.96 * pred$se.fit))
write.csv(curve, "results/gam_curve.csv", row.names = FALSE)

p_panel <- ggplot() +
  geom_rect(data = significant_change,
            aes(xmin = CHI_from, xmax = CHI_to, ymin = -Inf, ymax = Inf),
            fill = "#de2d26", alpha = 0.2) +
  geom_ribbon(data = curve, aes(x = CHI, ymin = lower, ymax = upper),
              fill = "grey70", alpha = 0.4) +
  geom_line(data = curve, aes(x = CHI, y = fit), linewidth = 0.7) +
  geom_point(data = sites, aes(x = CHI, y = canopy_avg, colour = region),
             size = 1.2, alpha = 0.85) +
  scale_colour_manual(values = c(NAS = "#7aa3cd", SAL = "#d17480")) +
  scale_x_continuous(breaks = seq(0, 40, 10)) +
  scale_y_continuous(breaks = seq(0, 60, 20)) +
  coord_cartesian(xlim = c(-1, 40), ylim = c(-3, 63), expand = FALSE) +
  labs(x = expression(bold("CHI (g consumed/day/m"^2*")")),
       y = "Canopy cover (%)") +
  theme_classic(base_size = 8) +
  theme(axis.text       = element_text(color = "black"),
        axis.title      = element_text(face = "bold", size = 9),
        legend.position = "none",
        panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.4),
        plot.margin     = margin(2, 3, 2, 2, "mm"))

p_panel

ggsave("figures/fig5_panel_gam.png", p_panel, width = 140, height = 68.4, units = "mm", dpi = 600)
