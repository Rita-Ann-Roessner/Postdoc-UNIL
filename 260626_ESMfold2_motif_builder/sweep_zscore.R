# =============================================================================
# Combined two-oracle z-score sweep
#
# Sibling of sweep_threshold.R, for the two-oracle pipeline. For an ALREADY
# FOLDED step — folded by BOTH oracles — this re-runs the top-binder selection
# + motif build + TEMPO validation at several cut-offs on the COMBINED score
# (the mean of the two within-panel z-scores), so you can pick
# SCORE_THRESHOLDS[step + 1] without folding anything.
#
# Nothing is refolded and nothing in the step directories is touched: each
# cut-off gets its own directory
#     <BASE>/<epitope>/validation/step<N>_z<thr>/
# holding top_tcrs_{alpha,beta}.csv, motif_top_binders.csv, motif_{alpha,beta}/
# and the TEMPO output. A combined table is written to
#     <BASE>/zscore_sweep_step<N>.csv
#
# The cut is applied to each chain separately, exactly as enrich_one_chain
# does. Because z is PANEL-RELATIVE, a given value is roughly a fixed DEPTH
# rather than a fixed quality bar, so the pass rates come out similar across
# chains and epitopes by construction. The table therefore also reports what
# each cut corresponds to in the two oracles' own ipTM units
# (mean + z * sd of that oracle's scores on that panel), which is what tells
# you whether a depth you like is also a quality you would accept.
#
# Set BASE / STEP_INDEX / Z_THRESHOLDS in the config block below.
#
# Usage:  Rscript sweep_zscore.R
# =============================================================================

.sourced_for_benchmark <- TRUE
source("ESM_motif_builder_combined_oracles.R")   # helpers + config; main block skipped

# ---- config -----------------------------------------------------------------
BASE         <- BASE_OUTPUT_DIR   # primary oracle tree; the second is found via ORACLE_2_DIR
STEP_INDEX   <- 0L                # which folded step to select from; NULL = highest folded
Z_THRESHOLDS <- c(0.50, 0.75, 1.00, 1.25, 1.50, 1.75)

# Epitopes to sweep. NULL inherits the `epitopes` of the builder, which is
# usually NOT what you want: BASE is an already folded tree.
EPITOPES     <- c("A0201_LLWNGPMAV", "A0201_YLQPRTFLL")

if (!is.null(EPITOPES)) epitopes <- EPITOPES
have <- epitopes[dir.exists(file.path(BASE, epitopes))]
if (length(have) == 0)
  stop(sprintf("None of the requested epitopes exist under %s.\n  requested: %s\n  present:   %s",
               BASE, paste(epitopes, collapse = ", "),
               paste(list.dirs(BASE, recursive = FALSE, full.names = FALSE), collapse = ", ")))
if (length(have) < length(epitopes))
  warning(sprintf("Not in %s, skipped: %s", BASE,
                  paste(setdiff(epitopes, have), collapse = ", ")))
epitopes <- have

SUMMARY_CSV <- file.path(BASE, sprintf("zscore_sweep_step%s.csv",
                                       if (is.null(STEP_INDEX)) "last" else STEP_INDEX))

# ---- helpers ----------------------------------------------------------------

# highest step index under <BASE>/<label> that has BOTH chains folded by BOTH
# oracles (a step folded by only one of them cannot be swept).
last_folded_step <- function(label) {
  dirs <- list.files(file.path(BASE, label), pattern = "^step[0-9]+$")
  if (length(dirs) == 0) return(NA_integer_)
  idx <- sort(as.integer(sub("^step", "", dirs)), decreasing = TRUE)
  for (i in idx) {
    d  <- file.path(BASE, label, sprintf("step%d", i))
    f  <- file.path(d, sprintf("output_%s.csv", c("alpha", "beta")))
    if (all(file.exists(f)) && all(file.exists(vapply(f, oracle_2_path, character(1)))))
      return(i)
  }
  NA_integer_
}

# scored table for one chain of one step dir, with the COMBINED score in
# SCORE_COL (load_esm_scores merges the second oracle). NULL when not folded.
load_chain <- function(step_dir, chain_letter) {
  chain_name <- if (chain_letter == "A") "alpha" else "beta"
  f <- file.path(step_dir, sprintf("output_%s.csv", chain_name))
  if (!file.exists(f) || !file.exists(oracle_2_path(f))) return(NULL)
  load_esm_scores(f, meta_csv(step_dir, chain_name))
}

n_scored <- function(scored) {
  if (is.null(scored)) 0L else sum(!is.na(scored[[SCORE_COL]]))
}

# what a z cut means in one oracle's own ipTM units on this panel
iptm_at_z <- function(scored, col, z) {
  if (is.null(scored) || !col %in% names(scored)) return(NA_real_)
  x <- scored[[col]][!is.na(scored[[col]])]
  if (length(x) < 2) return(NA_real_)
  mean(x) + z * stats::sd(x)
}

# ---- sweep ------------------------------------------------------------------
rows <- list()

for (label in epitopes) {
  mhc     <- sub("_.*", "", label)
  peptide <- sub("^[^_]*_", "", label)

  step_i <- if (is.null(STEP_INDEX)) last_folded_step(label) else STEP_INDEX
  if (is.na(step_i)) {
    warning(sprintf("[%s] no step folded by BOTH oracles under %s - skipped.", label, BASE)); next
  }
  step_dir <- file.path(BASE, label, sprintf("step%d", step_i))

  sA <- load_chain(step_dir, "A")
  sB <- load_chain(step_dir, "B")
  if (is.null(sA) && is.null(sB)) {
    warning(sprintf("[%s] step%d is not folded by both oracles - skipped.", label, step_i)); next
  }
  na_tot <- n_scored(sA); nb_tot <- n_scored(sB)

  validation_file <- file.path(BASE, label, "validation.csv")
  have_val <- isTRUE(VALIDATION_AVAILABLE) && file.exists(validation_file)
  if (!have_val)
    message(sprintf("[%s] no validation.csv - motifs will be written, AUC left NA.", label))

  message(sprintf("\n===== %s  (step%d, scored by both oracles: alpha=%d beta=%d) =====",
                  label, step_i, na_tot, nb_tot))

  for (z in Z_THRESHOLDS) {
    out_dir <- file.path(BASE, label, "validation",
                         sprintf("step%d_z%+.2f", step_i, z))
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

    take <- function(scored, chain_letter) {
      if (is.null(scored)) return(NULL)
      top <- scored[!is.na(scored[[SCORE_COL]]) & scored[[SCORE_COL]] >= z, ]
      if (nrow(top) == 0) return(NULL)
      chain_name <- if (chain_letter == "A") "alpha" else "beta"
      write.csv(top, file.path(out_dir, sprintf("top_tcrs_%s.csv", chain_name)),
                row.names = FALSE)
      write_fold_input_csv(top, file.path(out_dir,
                           sprintf("top_tcrs_%s_seqs.csv", chain_name)))
      top
    }
    tA <- take(sA, "A"); tB <- take(sB, "B")
    nA <- if (is.null(tA)) 0L else nrow(tA)
    nB <- if (is.null(tB)) 0L else nrow(tB)
    pA <- if (na_tot > 0) 100 * nA / na_tot else NA_real_
    pB <- if (nb_tot > 0) 100 * nB / nb_tot else NA_real_

    # motif logos, same guard the enrichment steps use
    if (!is.null(tA) && nA >= 10) plot_step_motif(tA, "A", label, step_i, out_dir)
    if (!is.null(tB) && nB >= 10) plot_step_motif(tB, "B", label, step_i, out_dir)

    motif_df <- build_motif_df(tA, tB, paste0(mhc, "_", peptide))
    auc <- auc01 <- NA_real_
    n_motif <- 0L
    if (is.null(motif_df)) {
      warning(sprintf("[%s | z%+.2f] no top binders at this cut.", label, z))
    } else {
      n_motif    <- nrow(motif_df)
      motif_file <- file.path(out_dir, "motif_top_binders.csv")
      write.csv(motif_df, motif_file, row.names = FALSE)
      if (have_val) {
        res <- tryCatch(
          validate_motif(motif_file = motif_file, validation_file = validation_file,
                         output_dir = out_dir, peptide = peptide, mhc = mhc),
          error = function(e) { warning(sprintf("[%s | z%+.2f] TEMPO failed: %s",
                                                label, z, conditionMessage(e))); NULL })
        if (!is.null(res)) { auc <- res$auc; auc01 <- res$auc01 }
      }
    }

    # the same cut expressed in each oracle's own ipTM units (alpha panel)
    i1 <- iptm_at_z(sA, ".score_1", z)
    i2 <- iptm_at_z(sA, ".score_2", z)

    # flag cells too thin to build a PSSM from, whatever their AUC says
    thin <- (nA > 0 && nA < MIN_TCRS_PSSM) || (nB > 0 && nB < MIN_TCRS_PSSM)
    message(sprintf("  z=%+.2f  alpha=%-5d (%4.1f%%)  beta=%-5d (%4.1f%%)  motif=%-5d AUC=%s   [~%s %.3f / %s %.3f]%s",
                    z, nA, pA, nB, pB, n_motif,
                    if (is.na(auc)) "NA" else sprintf("%.4f", auc),
                    ORACLE_1_NAME, i1, ORACLE_2_NAME, i2,
                    if (thin) "   [< MIN_TCRS_PSSM]" else ""))

    rows[[length(rows) + 1]] <- data.frame(
      epitope = label, step = step_i, z = z,
      n_alpha = nA, n_scored_alpha = na_tot, pct_alpha = round(pA, 1),
      n_beta  = nB, n_scored_beta  = nb_tot, pct_beta  = round(pB, 1),
      iptm_oracle1_alpha = round(i1, 4), iptm_oracle2_alpha = round(i2, 4),
      n_motif = n_motif, thin_pssm = thin,
      auc = auc, auc01 = auc01, stringsAsFactors = FALSE)
  }
}

# ---- summary ----------------------------------------------------------------
if (length(rows) == 0)
  stop("Nothing was scored. Check that ", BASE, " and ", ORACLE_2_DIR,
       " both have folded step directories.")

summary_df <- do.call(rbind, rows)
summary_df <- summary_df[order(summary_df$epitope, summary_df$z), ]
write.csv(summary_df, SUMMARY_CSV, row.names = FALSE)

message("\n===== combined two-oracle z-score sweep =====")
print(summary_df, row.names = FALSE)

# best cut per epitope, by AUC
if (any(!is.na(summary_df$auc))) {
  message("\nBest AUC per epitope:")
  for (ep in unique(summary_df$epitope)) {
    d <- summary_df[summary_df$epitope == ep & !is.na(summary_df$auc), ]
    if (nrow(d) == 0) next
    b <- d[which.max(d$auc), ]
    message(sprintf("  %-18s z=%+.2f  AUC=%.4f  (alpha=%d, beta=%d)",
                    b$epitope, b$z, b$auc, b$n_alpha, b$n_beta))
  }
}

message(sprintf("\nWritten to: %s", SUMMARY_CSV))
message(sprintf("Per-cut motifs and TEMPO output: %s/<epitope>/validation/step%s_z<thr>/",
                BASE, if (is.null(STEP_INDEX)) "<N>" else STEP_INDEX))
