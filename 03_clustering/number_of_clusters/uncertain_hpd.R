# R1 Table S2B rule (extract_archived_eicu_k_diagnostics.R): assigned class = argmax of posterior median
# membership probability; uncertain when the 95% HPD lower bound of that class probability is <= 0.5.
suppressMessages(library(coda))
args <- commandArgs(TRUE)
for (run in args) {
  m <- readRDS(file.path(run, 'membership_draws.rds'))
  P <- m$prob; K <- ncol(m$mean); I <- nrow(m$mean)
  hpd <- HPDinterval(mcmc(P), prob = 0.95)
  lower <- matrix(hpd[, 'lower'], I, K, byrow = TRUE)
  gmed <- max.col(m$median, ties.method = 'first'); gmean <- max.col(m$mean, ties.method = 'first')
  unc_med <- lower[cbind(seq_len(I), gmed)] <= 0.5
  unc_mean <- lower[cbind(seq_len(I), gmean)] <= 0.5
  cat(sprintf('%s draws=%d I=%d K=%d median_vs_mean_assign_agree=%.4f uncertain(median rule)=%d (%.1f%%) uncertain(mean assign)=%d (%.1f%%)\n',
      basename(run), nrow(P), I, K, mean(gmed == gmean), sum(unc_med), 100 * mean(unc_med), sum(unc_mean), 100 * mean(unc_mean)))
  saveRDS(list(unc_med = unc_med, unc_mean = unc_mean, gmed = gmed, gmean = gmean, ids = m$patient_order),
          file.path(Sys.getenv('SAKI_EICU_DESCRIPTIVE_DIR'), 'private', paste0('uncertain_', basename(run), '.rds')))
}
