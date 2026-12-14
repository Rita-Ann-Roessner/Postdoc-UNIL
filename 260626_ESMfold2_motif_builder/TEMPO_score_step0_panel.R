# =============================================================================
# TEMPO_score_step0_panel.R — score the fixed step-0 panel with a TEMPO model
# trained on each epitope's own experimental binders.
#
# WHY. ESMFold2's iptm_pair_mean gives some V genes a near-constant share of the
# pass set whatever the peptide (TRAV12-2 most of all: its gene-level z sits at
# 2.49 to 3.04 across all six epitopes while its true share runs from 1.1% to
# 77.2%). This asks the same question of a sequence model: TEMPO is trained
# separately on each epitope's known binders and scores the SAME panel, so the
# panel is held constant and only the epitope's model changes.
#
# TRAINING SET. Each epitope's validation.csv, rows with Label == 1, in the
# convention TEMPO_train_score_experimental_data.R uses: the positives, columns
# TCR_COLS + model. These are the TCRs the pipeline validates against, so nothing
# here is out-of-sample and no AUC is computed. The output supports a composition
# comparison only: how a sequence model ranks the panel's V genes, against how
# the fold oracle does.
#
# THE DUMMY CHAIN IS NOT SCORED. Each panel varies one real chain; the partner is
# a fixed glycine dummy (TRBV20-1_dummy / CGGGGGGGGGGGGF and its alpha twin).
# Those columns are simply not written: the alpha panel is sent to TEMPO as
# TRAV / TRAJ / cdr3_TRA only, scored with chain = "A", and the beta panel as
# TRBV / TRBJ / cdr3_TRB, chain = "B". If TEMPO requires all six columns it will
# error here rather than quietly score the dummy.
#
# RAW SCORES ARE NOT COMPARABLE ACROSS EPITOPES. Training sizes run 57 to 2324
# and a TEMPO score is unbounded. Compare raw scores within an epitope only:
# gene-level z-scores across the panel's 45 TRAV / 46 TRBV, or a gene's share of
# a top-k cut. Both are scale-free.
#
# PERCENTILE RANK (perc_rank) does not have that problem, which is why PRANK is
# on. TEMPO ranks each score against its own background repertoire, the same
# reference for all six epitopes, so pranks ARE comparable across them. Two
# things to know: build.prank rebuilds that reference on every call, so this is
# the expensive part of the run, and the rank is per chain on the raw per-chain
# score, which is what is wanted here. The check at the end of each chain guards
# the one failure that would quietly destroy the comparability: a reference built
# from the query panel itself rather than from a repertoire.
#
# Run:  Rscript TEMPO_score_step0_panel.R
# =============================================================================

suppressMessages(library(TEMPOtrain))

# ============================ CONFIG =========================================
BG_DIR   <- "VJ_background_correction"   # <epitope>/validation.csv and <epitope>/<STEP>/
STEP     <- "step0"
EPITOPES <- NULL                         # NULL = every A0201_* directory in BG_DIR
OUT_DIR  <- "tempo_step0_panel"          # <OUT_DIR>/<epitope>/tempo_<chain>.csv
PRANK    <- TRUE                         # ask TEMPO for percentile ranks as well as the
                                         # raw score. FALSE is faster and gives the raw
                                         # score only, which is not cross-epitope comparable.
# =============================================================================

TCR_COLS <- c("TRAV", "TRAJ", "cdr3_TRA", "TRBV", "TRBJ", "cdr3_TRB")
CHAIN    <- list(alpha = list(ch = "A", cols = c("TRAV", "TRAJ", "cdr3_TRA")),
                 beta  = list(ch = "B", cols = c("TRBV", "TRBJ", "cdr3_TRB")))

if (is.null(EPITOPES))
  EPITOPES <- grep("^A0201_", list.dirs(BG_DIR, recursive = FALSE, full.names = FALSE), value = TRUE)
stopifnot(length(EPITOPES) > 0)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

for (ep in EPITOPES) {
  message("[", ep, "]")
  ep_out <- file.path(OUT_DIR, ep)
  dir.create(ep_out, showWarnings = FALSE, recursive = TRUE)

  # ---- training motif: this epitope's experimental positives ----------------
  v <- read.csv(file.path(BG_DIR, ep, "validation.csv"), stringsAsFactors = FALSE)
  p <- v[v$Label == 1, TCR_COLS, drop = FALSE]
  p <- p[!duplicated(do.call(paste, c(p, sep = "|"))), , drop = FALSE]   # clonotype dups
  old <- grepl("S[0-9]", do.call(paste, c(p[, c("TRAV","TRAJ","TRBV","TRBJ")], sep = "|")))
  p <- p[!old, , drop = FALSE]      # pre-2000 Arden nomenclature TEMPO cannot resolve
  p$model <- ep
  train_file <- file.path(ep_out, "train_motif.csv")
  write.csv(p, train_file, row.names = FALSE)
  message(sprintf("  train: %d positives (%d old nomenclature dropped)", nrow(p), sum(old)))

  for (chain in names(CHAIN)) {
    cols <- CHAIN[[chain]]$cols

    # ---- prediction file: the panel, this chain's columns only --------------
    m <- read.csv(file.path(BG_DIR, ep, STEP, sprintf("model_%s.csv", chain)),
                  stringsAsFactors = FALSE)
    pred <- m[, c("id", cols), drop = FALSE]
    pred$.row  <- seq_len(nrow(pred))    # restores order and proves no row was dropped
    pred$model <- "panel"
    pred_file  <- file.path(ep_out, sprintf("pred_%s.csv", chain))
    write.csv(pred, pred_file, row.names = FALSE)

    t0     <- Sys.time()
    before <- list.files(ep_out, pattern = "\\.csv$", full.names = TRUE)
    d <- TEMPOtrain(input.train = train_file, input.pred = pred_file, output.path = ep_out,
                    chain = CHAIN[[chain]]$ch,
                    build.prank = PRANK, compute.prank = PRANK,
                    write.data.pred = PRANK, write.data.train = FALSE,
                    write.predictor = FALSE, return.object = TRUE)$score

    # A silently dropped row would shift every score by one and still look
    # plausible; these scores have no reference value to eyeball against.
    if (!".row" %in% colnames(d)) stop("TEMPO's output lost the .row index")
    if (nrow(d) != nrow(pred))
      stop("TEMPO returned ", nrow(d), " rows for ", nrow(pred), " panel TCRs")

    d   <- d[order(d$.row), , drop = FALSE]
    out <- pred[, c("id", cols), drop = FALSE]
    out$tempo_score <- d$score

    # TEMPO's own name for the rank is perc_rank; the pattern stays broad so a
    # rename surfaces rather than going missing. It may be reported only in the
    # prediction table TEMPO writes, so that is the fallback, joined on .row and
    # never on position.
    if (isTRUE(PRANK)) {
      pat <- "perc.?rank|prank|percentile"
      pr  <- grep(pat, colnames(d), ignore.case = TRUE, value = TRUE)
      for (nm in pr) out[[nm]] <- d[[nm]]
      if (!length(pr)) {
        for (f in setdiff(list.files(ep_out, pattern = "\\.csv$", full.names = TRUE), before)) {
          w <- tryCatch(read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL)
          if (is.null(w) || !".row" %in% colnames(w)) next
          got <- grep(pat, colnames(w), ignore.case = TRUE, value = TRUE)
          if (!length(got)) next
          i <- match(out$.row <- pred$.row, w$.row)
          if (anyNA(i)) next
          for (nm in got) out[[nm]] <- w[[nm]][i]
          out$.row <- NULL; pr <- got
          message("    prank read from ", basename(f))
          break
        }
      }
      if (!length(pr)) warning("no percentile-rank column found for ", ep, "/", chain)

      # Ranks over a large repertoire are clustered and arbitrary. Ranks computed
      # over the n query TCRs alone are n evenly spaced multiples of 100/n, which
      # would mean the reference is this panel and the ranks are NOT comparable
      # across epitopes, the whole reason for asking for them.
      for (nm in pr) {
        u <- sort(unique(out[[nm]][!is.na(out[[nm]])]))
        if (length(u) == nrow(out) && length(u) > 2) {
          g <- diff(u)
          if (stats::sd(g) < 0.01 * mean(g))
            warning("'", nm, "' is ", length(u), " evenly spaced values (step ",
                    sprintf("%.3f", mean(g)), " ~ 100/", nrow(out),
                    "): the rank reference looks like the PANEL, not a repertoire — ",
                    "pranks are then not comparable across epitopes.")
        }
      }
    }
    write.csv(out, file.path(ep_out, sprintf("tempo_%s.csv", chain)), row.names = FALSE)

    message(sprintf("  %-5s n=%4d  NA=%3d  score %.3f to %.3f%s  [%.0fs]",
                    chain, nrow(out), sum(is.na(out$tempo_score)),
                    min(out$tempo_score, na.rm = TRUE), max(out$tempo_score, na.rm = TRUE),
                    if (isTRUE(PRANK) && length(pr))
                      sprintf("  %s %.1f to %.1f", pr[1],
                              min(out[[pr[1]]], na.rm = TRUE), max(out[[pr[1]]], na.rm = TRUE))
                    else "",
                    as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
}

message("\nPer-TCR scores in ", OUT_DIR, "/<epitope>/tempo_<chain>.csv")
message("Compare WITHIN an epitope only (gene z-scores or top-k shares), never raw across epitopes.")
