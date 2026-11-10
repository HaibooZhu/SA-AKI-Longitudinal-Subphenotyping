# Per-run aggregates (no identifiers printed or written): uncertain assignments (lower 95% HPD bound of the posterior
# probability of the assigned component <= 0.5), high lag-1 % of component-mean parameters (|lag-1 autocorrelation| > 0.85),
# min/median ESS of component means. Usage: Rscript extra_run_metrics.R <out.json> <run_dir> [<run_dir> ...]
args <- commandArgs(trailingOnly = TRUE)
out <- args[1]; runs <- args[-1]
.libPaths(c(Sys.getenv("SAKI_R_LIBS"), .libPaths()))
suppressPackageStartupMessages({library(jsonlite); library(coda)})
res <- list()
for (d in runs) {
  x <- readRDS(file.path(d, "membership_draws.rds"))
  a <- read.csv(file.path(d, "assignments.csv"))
  n <- nrow(x$mean); K <- ncol(x$mean); S <- nrow(x$prob)
  stopifnot(ncol(x$prob) == n * K, identical(as.integer(a$stay_id), as.integer(x$patient_order)))
  # determine column layout of draws: patient-major (i1c1,i1c2,..) vs component-major (c1i1,c1i2,..)
  pm <- colMeans(x$prob)
  m_pat <- matrix(pm, nrow = n, ncol = K, byrow = TRUE)
  m_cmp <- matrix(pm, nrow = n, ncol = K, byrow = FALSE)
  e_pat <- max(abs(m_pat - x$mean)); e_cmp <- max(abs(m_cmp - x$mean))
  layout <- if (e_pat <= e_cmp) "patient_major" else "component_major"
  assigned <- a$group
  argmax_ok <- mean(max.col(x$mean, ties.method = "first") == assigned)
  lower <- numeric(n)
  for (i in seq_len(n)) {
    col <- if (layout == "patient_major") (i - 1) * K + assigned[i] else (assigned[i] - 1) * n + i
    lower[i] <- HPDinterval(as.mcmc(x$prob[, col]), prob = 0.95)[1, "lower"]
  }
  unc <- sum(lower <= 0.5)
  p <- readRDS(file.path(d, "parameter_chains.rds"))
  mu <- p$means
  ac1 <- apply(mu, 2, function(v) if (sd(v) > 0) acf(v, lag.max = 1, plot = FALSE)$acf[2] else NA_real_)
  ess <- effectiveSize(as.mcmc(mu))
  res[[basename(d)]] <- list(n = n, K = K, draws = S, layout = layout, layout_max_abs_error = min(e_pat, e_cmp),
                             assignment_equals_argmax_posterior_mean = argmax_ok,
                             uncertain_n = unc, uncertain_pct = round(100 * unc / n, 2),
                             group_counts = as.list(table(factor(assigned, levels = 1:K))),
                             n_component_mean_parameters = ncol(mu),
                             high_lag1_pct = round(100 * mean(abs(ac1) > 0.85, na.rm = TRUE), 1),
                             ess_min = round(min(ess)), ess_median = round(median(ess)))
}
write_json(res, out, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("done", length(res), "\n")
