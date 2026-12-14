# Modelos aditivos generalizados (mgcv) para a variabilidade espacial de ln(dose).
# Entrada: COSMIC_WORK/gam_sample.csv (amostra ponderada por area, gerada por 09_drivers.py).
# Saida: results/summary_gam.json.
suppressPackageStartupMessages({library(mgcv); library(jsonlite)})

args <- commandArgs(trailingOnly = FALSE)
script <- sub("--file=", "", args[grep("--file=", args)])
root <- normalizePath(file.path(dirname(script), ".."))
work <- Sys.getenv("COSMIC_WORK", unset = file.path(root, "work"))
d <- read.csv(file.path(work, "gam_sample.csv"))
d$saa <- d$rc - d$rc_dipole   # desvio de Rc em relacao ao dipolo centrado (GV)

fit <- function(f) bam(f, data = d, method = "fREML", discrete = TRUE)
r2 <- function(m) {
  s <- summary(m)
  list(r2_adj = unname(s$r.sq), deviance_explained = unname(s$dev.expl),
       residual_sd = sd(residuals(m)))
}

out <- list(n = nrow(d))
for (y in c("ln_effective", "ln_neutron", "ln_muon", "ln_air")) {
  forms <- list(
    elevation                    = "s(elev, k = 20)",
    cutoff                       = "s(rc, k = 20)",
    elevation_cutoff             = "s(elev, k = 20) + s(rc, k = 20)",
    elevation_cutoff_interaction = "s(elev, k = 20) + s(rc, k = 20) + ti(elev, rc, k = 10)",
    dipole_latitude              = "s(maglat, k = 20)",
    elevation_dipole_latitude    = "s(elev, k = 20) + s(maglat, k = 20)",
    elevation_dipole_latitude_F  = "s(elev, k = 20) + s(maglat, k = 20) + s(F, k = 20)"
  )
  res <- list()
  models <- list()
  for (nm in names(forms)) {
    models[[nm]] <- fit(as.formula(paste(y, "~", forms[[nm]])))
    res[[nm]] <- r2(models[[nm]])
    cat(sprintf("%-13s %-30s R2 = %.5f  sd residual = %.5f\n", y, nm, res[[nm]]$r2_adj, res[[nm]]$residual_sd))
  }
  # Assinatura da AMAS: o que sobra depois de altitude + latitude geomagnetica dipolar
  e <- residuals(models$elevation_dipole_latitude)
  res$saa_test <- list(
    residual_sd_after_elevation_dipole = sd(e),
    residual_range_pct = as.list(100 * (exp(quantile(e, c(0.01, 0.5, 0.99))) - 1)),
    cor_residual_F = cor(e, d$F),
    cor_residual_rc_minus_dipole = cor(e, d$saa),
    r2_gain_from_F = res$elevation_dipole_latitude_F$r2_adj - res$elevation_dipole_latitude$r2_adj,
    share_of_remaining_variance_explained_by_F =
      1 - var(residuals(models$elevation_dipole_latitude_F)) / var(e)
  )
  cat(sprintf("   AMAS: residuo apos altitude + latitude dipolar: sd = %.5f; cor com F = %.3f; F explica %.1f%% do que sobra\n",
              sd(e), cor(e, d$F), 100 * res$saa_test$share_of_remaining_variance_explained_by_F))
  out[[y]] <- res
}
write_json(out, file.path(root, "results", "summary_gam.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)
