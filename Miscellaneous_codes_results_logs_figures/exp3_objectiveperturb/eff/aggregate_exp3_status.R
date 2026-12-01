## ============================================================================
## aggregate_exp3_status.R
##
## Experiment 3 (objective perturbation, Penalized Wald): resolution status
## and coverage of every replication, over the 16 cells
##   n       in {100, 200, 500, 1000}
##   epsilon in {0.1, 0.3, 1, 3}.
##
## For each cell it reads the folder written by eff.R,
##   <ROOT_DIR>/n_<n>_eps_<eps>_eff/logistic/rep_XXXX.csv     one row per replication
##   <ROOT_DIR>/n_<n>_eps_<eps>_eff/summary/Repro_logistic.csv cell summary (cross-check)
## and falls back to summary/summary_CIs.csv if the rep_XXXX.csv files are absent.
## It only reads files; nothing is modified.
##
## Output, written to OUT_DIR:
##   exp3_status_by_cell.csv   one row per cell: status counts and coverage
##   exp3_failed_reps.csv      every replication that is not resolved, with its status
##   exp3_status_table.tex     LaTeX table for the supplement
##
## Definitions (the same as in eff.R):
##   resolved    status "ok" with finite lower and upper endpoints
##   unresolved  status "unresolved": the numerical search stopped without a decision
##   no_accept   status "no_accept": the search finished but accepted no beta1
##   other       any other status, e.g. "ok" with a missing endpoint or an unreadable file
##   missing     a replication number in 1..reps_expected with no file
##   covered     resolved and lower <= beta1_true <= upper
##
##   coverage_resolved  = covered / resolved                 (the value plotted in Figure 3)
##   coverage_lower_all = covered / reps_expected            (every failure counted as a miss)
##   coverage_upper_all = (covered + failures) / reps_expected
##                                                          (every failure counted as a cover)
##   where failures = unresolved + no_accept + other + missing.
## ============================================================================


## ----------------------------------------------------------------------------
## 1. Settings: same paths and grid as eff.R and heatmap.R
## ----------------------------------------------------------------------------

ROOT_DIR <- path.expand("~/R_Simuls/exp3_objectiveperturb/eff")
OUT_DIR  <- ROOT_DIR

n_values      <- c(100L, 200L, 500L, 1000L)
eps_values    <- c(0.1, 0.3, 1, 3)
reps_expected <- 1000L
beta1_true    <- 2

alpha          <- 0.10
R              <- 200L
rank_cutoff    <- floor(alpha * (R + 1L)) + 1L
finite_R_bound <- (R + 2L - rank_cutoff) / (R + 1L)      # 0.90050

full_range_width <- 20                                    # search range [-10, 10]

## Same folder-name formatting as eff.R: 0.1 -> "0.1", 1 -> "1", 3 -> "3".
eps_label <- function(eps) format(eps, scientific = FALSE, trim = TRUE)


## ----------------------------------------------------------------------------
## 2. Helpers
## ----------------------------------------------------------------------------

empty_reps <- function() {
  data.frame(rep = integer(0), lower = numeric(0), upper = numeric(0),
             status = character(0), stringsAsFactors = FALSE)
}

## Read one rep_XXXX.csv file. An unreadable or malformed file is kept, with
## status "unreadable", so that it is counted rather than silently dropped.
read_one_rep <- function(f) {
  rep_from_name <- suppressWarnings(
    as.integer(sub("^rep_([0-9]+)\\.csv$", "\\1", basename(f)))
  )
  out <- tryCatch(utils::read.csv(f, stringsAsFactors = FALSE),
                  error = function(e) NULL)
  ok_format <- !is.null(out) && nrow(out) >= 1L &&
    all(c("lower", "upper", "status") %in% names(out))
  if (!ok_format) {
    return(data.frame(rep = rep_from_name, lower = NA_real_, upper = NA_real_,
                      status = "unreadable", stringsAsFactors = FALSE))
  }
  rep_id <- if ("rep" %in% names(out)) suppressWarnings(as.integer(out$rep[1])) else NA_integer_
  if (is.na(rep_id)) rep_id <- rep_from_name
  data.frame(rep    = rep_id,
             lower  = suppressWarnings(as.numeric(out$lower[1])),
             upper  = suppressWarnings(as.numeric(out$upper[1])),
             status = as.character(out$status[1]),
             stringsAsFactors = FALSE)
}

## Exact (Clopper--Pearson) 95% interval for a binomial proportion.
cp_interval <- function(x, n, level = 0.95) {
  if (n == 0L) return(c(NA_real_, NA_real_))
  a  <- (1 - level) / 2
  lo <- if (x == 0L) 0 else stats::qbeta(a, x, n - x + 1)
  hi <- if (x == n) 1 else stats::qbeta(1 - a, x + 1, n - x)
  c(lo, hi)
}


## ----------------------------------------------------------------------------
## 3. Loop over the 16 cells
## ----------------------------------------------------------------------------

cells  <- list()
failed <- list()

for (n_cur in n_values) {
  for (eps_cur in eps_values) {
    
    tag      <- sprintf("n_%d_eps_%s_eff", n_cur, eps_label(eps_cur))
    cell_dir <- file.path(ROOT_DIR, tag)
    cat("Reading", tag, "... ")
    
    ## Per-replication records ------------------------------------------------
    rep_files <- list.files(file.path(cell_dir, "logistic"),
                            pattern = "^rep_[0-9]+\\.csv$", full.names = TRUE)
    cis_file  <- file.path(cell_dir, "summary", "summary_CIs.csv")
    
    if (length(rep_files) > 0L) {
      reps_df     <- do.call(rbind, lapply(rep_files, read_one_rep))
      source_used <- "logistic/rep_XXXX.csv"
    } else if (file.exists(cis_file)) {
      tmp <- utils::read.csv(cis_file, stringsAsFactors = FALSE)
      reps_df <- data.frame(rep    = as.integer(tmp$rep),
                            lower  = suppressWarnings(as.numeric(tmp$lower)),
                            upper  = suppressWarnings(as.numeric(tmp$upper)),
                            status = as.character(tmp$status),
                            stringsAsFactors = FALSE)
      source_used <- "summary/summary_CIs.csv"
    } else {
      reps_df     <- empty_reps()
      source_used <- "no files found"
    }
    
    reps_df$status[is.na(reps_df$status)] <- "unreadable"
    
    ## Keep one record per replication number in 1..reps_expected.
    keep    <- !is.na(reps_df$rep) & reps_df$rep >= 1L & reps_df$rep <= reps_expected
    reps_df <- reps_df[keep, , drop = FALSE]
    reps_df <- reps_df[!duplicated(reps_df$rep), , drop = FALSE]
    
    ## Classification ---------------------------------------------------------
    finite_ci   <- is.finite(reps_df$lower) & is.finite(reps_df$upper)
    is_resolved <- reps_df$status == "ok" & finite_ci
    is_unres    <- reps_df$status == "unresolved"
    is_noacc    <- reps_df$status == "no_accept"
    is_other    <- !(is_resolved | is_unres | is_noacc)
    is_covered  <- is_resolved &
      reps_df$lower <= beta1_true & reps_df$upper >= beta1_true
    
    missing_ids <- setdiff(seq_len(reps_expected), reps_df$rep)
    
    n_found   <- nrow(reps_df)
    n_missing <- length(missing_ids)
    n_res     <- sum(is_resolved)
    n_cov     <- sum(is_covered)
    n_unres   <- sum(is_unres)
    n_noacc   <- sum(is_noacc)
    n_other   <- sum(is_other)
    n_fail    <- n_unres + n_noacc + n_other + n_missing
    
    cp     <- cp_interval(n_cov, n_res)
    widths <- (reps_df$upper - reps_df$lower)[is_resolved]
    
    ## Cross-check against the cell summary written by eff.R ------------------
    summ_file <- file.path(cell_dir, "summary", "Repro_logistic.csv")
    matches   <- NA
    if (file.exists(summ_file)) {
      s      <- utils::read.csv(summ_file)
      fields <- c("covered", "n_unresolved", "n_no_accepted_point")
      if (all(fields %in% names(s))) {
        matches <- isTRUE(all.equal(
          as.numeric(c(s$covered[1], s$n_unresolved[1], s$n_no_accepted_point[1])),
          as.numeric(c(n_cov, n_unres, n_noacc))
        ))
      }
    }
    
    cells[[tag]] <- data.frame(
      n                     = n_cur,
      epsilon               = eps_cur,
      source                = source_used,
      reps_expected         = reps_expected,
      reps_found            = n_found,
      reps_missing          = n_missing,
      n_resolved            = n_res,
      n_unresolved          = n_unres,
      n_no_accept           = n_noacc,
      n_other               = n_other,
      n_failed_total        = n_fail,
      n_covered             = n_cov,
      coverage_resolved     = if (n_res > 0L) n_cov / n_res else NA_real_,
      cp_lo_resolved        = cp[1],
      cp_hi_resolved        = cp[2],
      coverage_lower_all    = n_cov / reps_expected,
      coverage_upper_all    = (n_cov + n_fail) / reps_expected,
      lower_all_above_bound = (n_cov / reps_expected) >= finite_R_bound,
      mean_width_resolved   = if (n_res > 0L) mean(widths) else NA_real_,
      n_near_full_range     = sum(widths >= 0.95 * full_range_width),
      matches_eff_summary   = matches,
      stringsAsFactors      = FALSE
    )
    
    ## Replications that are not resolved ----------------------------------
    bad <- reps_df[!is_resolved, c("rep", "status", "lower", "upper"), drop = FALSE]
    if (n_missing > 0L) {
      bad <- rbind(bad, data.frame(rep = missing_ids, status = "missing",
                                   lower = NA_real_, upper = NA_real_,
                                   stringsAsFactors = FALSE))
    }
    if (nrow(bad) > 0L) {
      failed[[tag]] <- data.frame(n = n_cur, epsilon = eps_cur, bad,
                                  stringsAsFactors = FALSE)
    }
    
    cat(sprintf("%d files, %d resolved, %d unresolved, %d no accept, %d other, %d missing\n",
                n_found, n_res, n_unres, n_noacc, n_other, n_missing))
  }
}


## ----------------------------------------------------------------------------
## 4. Write the CSV outputs
## ----------------------------------------------------------------------------

by_cell <- do.call(rbind, cells)
rownames(by_cell) <- NULL
utils::write.csv(by_cell, file.path(OUT_DIR, "exp3_status_by_cell.csv"),
                 row.names = FALSE)

failed_df <- if (length(failed) > 0L) {
  do.call(rbind, failed)
} else {
  data.frame(n = integer(0), epsilon = numeric(0), rep = integer(0),
             status = character(0), lower = numeric(0), upper = numeric(0))
}
rownames(failed_df) <- NULL
utils::write.csv(failed_df, file.path(OUT_DIR, "exp3_failed_reps.csv"),
                 row.names = FALSE)


## ----------------------------------------------------------------------------
## 5. Write the LaTeX table
## ----------------------------------------------------------------------------

fmt3 <- function(x) ifelse(is.na(x), "--", sprintf("%.3f", x))

table_rows <- sprintf(
  "%d & %s & %d & %d & %d & %s & %s & %s \\\\",
  by_cell$n,
  vapply(by_cell$epsilon, eps_label, character(1)),   # one value at a time: 1 -> "1", not "1.0"
  by_cell$n_resolved,
  by_cell$n_unresolved + by_cell$n_other + by_cell$reps_missing,
  by_cell$n_no_accept,
  fmt3(by_cell$coverage_resolved),
  fmt3(by_cell$coverage_lower_all),
  fmt3(by_cell$coverage_upper_all)
)

tex <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\small",
  paste0(
    "\\caption{Experiment~3: resolution status and coverage of the Penalized Wald ",
    "intervals for \\(\\beta_1\\), with \\(1000\\) attempted replications per cell. ",
    "A replication is resolved when the interval search reached a decision at every ",
    "candidate it needed; it is unresolved when the search stopped without such a ",
    "decision, and empty when no value of \\(\\beta_1\\) was accepted. Coverage among ",
    "resolved replications is the value plotted in Figure~\\ref{fig:exp3-comparison}. ",
    "The lower and upper coverage over all \\(1000\\) replications count every ",
    "unresolved or empty replication as a miss and as a cover, respectively. The ",
    "finite-\\(R\\) bound for the exact rank rule is \\(0.90050\\).}"
  ),
  "\\label{tab:app-exp3-status}",
  "\\begin{tabular}{@{}rr rrr ccc@{}}",
  "\\toprule",
  "& & \\multicolumn{3}{c}{Replications} & \\multicolumn{3}{c}{Coverage} \\\\",
  "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}",
  "\\(n\\) & \\(\\epsilon\\) & resolved & unresolved & empty & resolved & all, lower & all, upper \\\\",
  "\\midrule",
  table_rows,
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)
writeLines(tex, file.path(OUT_DIR, "exp3_status_table.tex"))


## ----------------------------------------------------------------------------
## 6. Console report
## ----------------------------------------------------------------------------

cat("\n================ Experiment 3: status by cell ================\n")
print(by_cell[, c("n", "epsilon", "n_resolved", "n_unresolved", "n_no_accept",
                  "n_other", "reps_missing", "coverage_resolved",
                  "coverage_lower_all", "coverage_upper_all",
                  "n_near_full_range", "matches_eff_summary")],
      digits = 4, row.names = FALSE)

totals <- colSums(by_cell[, c("reps_found", "reps_missing", "n_resolved",
                              "n_unresolved", "n_no_accept", "n_other",
                              "n_failed_total", "n_covered")])

cat("\n================ Totals over the 16 cells ================\n")
cat(sprintf("Attempted replications          : %d\n", reps_expected * nrow(by_cell)))
cat(sprintf("Replication files found         : %d\n", totals[["reps_found"]]))
cat(sprintf("Resolved                        : %d\n", totals[["n_resolved"]]))
cat(sprintf("Unresolved                      : %d\n", totals[["n_unresolved"]]))
cat(sprintf("No accepted value               : %d\n", totals[["n_no_accept"]]))
cat(sprintf("Other status or unreadable      : %d\n", totals[["n_other"]]))
cat(sprintf("Missing files                   : %d\n", totals[["reps_missing"]]))
cat(sprintf("Cells with any failure          : %d of %d\n",
            sum(by_cell$n_failed_total > 0L), nrow(by_cell)))
cat(sprintf("Largest number of failures in a cell : %d\n", max(by_cell$n_failed_total)))
cat(sprintf("Smallest coverage among resolved     : %.3f\n",
            min(by_cell$coverage_resolved, na.rm = TRUE)))
cat(sprintf("Smallest coverage over all reps (failures = misses) : %.3f\n",
            min(by_cell$coverage_lower_all)))
cat(sprintf("Cells whose all-replication lower coverage >= %.5f : %d of %d\n",
            finite_R_bound, sum(by_cell$lower_all_above_bound), nrow(by_cell)))

if (any(by_cell$matches_eff_summary %in% FALSE)) {
  cat("\nWARNING: recomputed counts differ from Repro_logistic.csv in these cells:\n")
  print(by_cell[by_cell$matches_eff_summary %in% FALSE, c("n", "epsilon")], row.names = FALSE)
}
if (totals[["reps_missing"]] > 0L || totals[["n_other"]] > 0L) {
  cat("\nNOTE: some replication files are missing or unreadable; they are listed in",
      "exp3_failed_reps.csv and counted as failures in the bounds above.\n")
}

cat("\nWrote:\n",
    file.path(OUT_DIR, "exp3_status_by_cell.csv"), "\n",
    file.path(OUT_DIR, "exp3_failed_reps.csv"), "\n",
    file.path(OUT_DIR, "exp3_status_table.tex"), "\n")