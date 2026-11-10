# C4: Kaplan-Meier (survival::survfit) and log-rank (survdiff), as in R1. Private inputs/outputs only.
args <- commandArgs(trailingOnly = TRUE)
d <- args[1]
suppressPackageStartupMessages(library(survival))
grid <- seq(0, 30, by = 0.25)
x <- read.csv(file.path(d, "km_input_private.csv"), as.is = TRUE)
grid_rows <- list(); stat_rows <- list(); n <- 0L
for (pn in unique(x$panel)) {
  z <- subset(x, panel == pn)
  z$arm <- factor(z$arm)
  fit <- survfit(Surv(km_time, km_event) ~ arm, data = z)
  a <- summary(fit, times = grid, extend = TRUE)
  n <- n + 1L
  grid_rows[[n]] <- data.frame(panel = pn, arm = sub("^arm=", "", as.character(a$strata)), time = round(a$time, 2),
                               surv = a$surv, lower = a$lower, upper = a$upper, n_risk = a$n.risk)
  p <- NA
  if (nlevels(z$arm) > 1) {
    lr <- survdiff(Surv(km_time, km_event) ~ arm, data = z)
    p <- pchisq(lr$chisq, length(lr$n) - 1, lower.tail = FALSE)
  }
  tb <- summary(fit)$table
  med <- if (is.matrix(tb)) tb[, "median"] else tb["median"]
  stat_rows[[n]] <- data.frame(panel = pn, n_arms = nlevels(z$arm), logrank_p = p,
                               median_days = paste(round(as.numeric(med), 2), collapse = ";"))
}
write.csv(do.call(rbind, grid_rows), file.path(d, "km_grid_private.csv"), row.names = FALSE)
write.csv(do.call(rbind, stat_rows), file.path(d, "km_stats_private.csv"), row.names = FALSE)
cat("C4_SURVFIT_DONE\n")
