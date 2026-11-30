#!/usr/bin/env Rscript
# Read saved draws and submitted labels on the data host. Print only protected aggregates.
suppressPackageStartupMessages(library(coda))
suppressPackageStartupMessages(library(jsonlite))
suppressPackageStartupMessages(library(digest))

main <- function(args) {
  if (length(args) != 5L) {
    stop("Usage: Rscript boundary_uncertainty.R membership.rds submitted_labels.csv cohort N uncertain_N")
  }
  model <- readRDS(args[1L])
  labels <- read.csv(args[2L], colClasses = "character")
  expected_n <- as.integer(args[4L])
  expected_uncertain <- as.integer(args[5L])
  stopifnot(nrow(labels) == expected_n, !anyDuplicated(labels$stay_id),
            nrow(model$median) == expected_n, ncol(model$median) == 3L,
            !anyDuplicated(model$patient_order), ncol(model$prob) == expected_n * 3L,
            all(is.finite(model$median)), all(model$median >= 0), all(model$median <= 1))
  aligned <- match(as.character(model$patient_order), labels$stay_id)
  reference <- as.integer(labels$group[aligned])
  stopifnot(!anyNA(reference), all(reference %in% 1:3))
  # Determine the component-name mapping against the submitted labels.
  # R2 eICU labels were exported by maximal posterior mean. S2B used maximal median.
  highest_mean <- max.col(model$mean, ties.method = "first")
  permutations <- rbind(c(1,2,3), c(1,3,2), c(2,1,3), c(2,3,1), c(3,1,2), c(3,2,1))
  agreement <- apply(permutations, 1L, function(p) sum(p[highest_mean] == reference))
  stopifnot(max(agreement) == expected_n, sum(agreement == expected_n) == 1L)
  component_to_group <- permutations[which.max(agreement), ]

  highest <- max.col(model$median, ties.method = "first")
  remainder <- model$median
  remainder[cbind(seq_len(expected_n), highest)] <- -Inf
  second <- max.col(remainder, ties.method = "first")
  interval <- HPDinterval(mcmc(model$prob), prob = 0.95)
  hpd_columns <- (seq_len(expected_n) - 1L) * 3L + highest
  uncertain <- interval[hpd_columns, "lower"] <= 0.5
  stopifnot(!anyNA(uncertain), sum(uncertain) == expected_uncertain)

  top_groups <- component_to_group[highest]
  next_groups <- component_to_group[second]
  pair_codes <- c("1-2", "1-3", "2-3")
  pair_names <- c("RR–DR", "DR–PW", "RR–PW")
  keys <- paste(pmin(top_groups, next_groups), pmax(top_groups, next_groups), sep="-")
  # Check whether the unordered pair changes when the submitted primary label
  # is used as the first member and the best distinct median as the other.
  submitted_component <- match(reference, component_to_group)
  available <- model$median
  available[cbind(seq_len(expected_n), submitted_component)] <- -Inf
  competitor <- component_to_group[max.col(available, ties.method="first")]
  submitted_keys <- paste(pmin(reference, competitor), pmax(reference, competitor), sep="-")
  stopifnot(identical(keys[uncertain], submitted_keys[uncertain]))
  counts <- vapply(pair_codes, function(code) sum(keys[uncertain] == code), integer(1L))
  # Cross-check the unordered pair counts from a directed table.
  directed <- table(factor(top_groups[uncertain], levels=1:3),
                    factor(next_groups[uncertain], levels=1:3))
  verified <- vapply(strsplit(pair_codes, "-", fixed=TRUE), function(pair) {
    g <- as.integer(pair)
    as.integer(directed[g[1], g[2]] + directed[g[2], g[1]])
  }, integer(1L))
  stopifnot(sum(counts) == expected_uncertain, identical(unname(counts), verified))
  hpd_alternative <- vapply(hpd_columns, function(j) {
    x <- sort(model$prob[, j])
    n <- length(x)
    distance <- round(0.95 * n)
    i <- which.min(x[(distance+1L):n] - x[seq_len(n-distance)])
    x[i]
  }, numeric(1L))
  stopifnot(identical(hpd_alternative <= 0.5, unname(uncertain)))

  protected <- counts > 0 & counts < 10
  if (sum(protected) == 1L) {
    positive_public <- which(!protected & counts > 0)
    if (length(positive_public)) protected[positive_public[which.min(counts[positive_public])]] <- TRUE
  }
  if (any(protected) && sum(counts[protected]) <= 2L) protected[] <- TRUE
  output <- data.frame(boundary=pair_names, count=ifelse(protected, NA_integer_, counts),
                       percent=ifelse(protected, NA_real_, 100 * counts / expected_uncertain))
  rownames(output) <- NULL
  cat(toJSON(list(cohort=args[3L], admissions=expected_n, uncertain=expected_uncertain,
                  pair_sum_matches_table_S2B=TRUE, independent_HPD_check=TRUE,
                  group_mapping_matches_submitted=TRUE, pairs_match_when_anchored_to_primary_label=TRUE,
                  boundary=output,
                  membership_sha256=digest(file=args[1L], algo="sha256"),
                  submitted_labels_sha256=digest(file=args[2L], algo="sha256"),
                  r_version=as.character(getRversion()), coda=as.character(packageVersion("coda")),
                  patient_rows_exported=FALSE), auto_unbox=TRUE, na="null", pretty=TRUE, digits=12), "\n")
}

main(commandArgs(trailingOnly=TRUE))
