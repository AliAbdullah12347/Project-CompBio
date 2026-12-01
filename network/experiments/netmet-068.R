#!/usr/bin/env Rscript
# ===========================================================================
# netmet-068  Which connections does lithium remove?
#
# Result 1 says the lithium network has ~16% fewer edges and 4.7% weaker
# correlations, with no gene changing rank. That is a statement about totals.
# This row asks which specific connections are gone.
#
# THE DESIGN IS netmet-066's, FOR THE SAME REASON
#
# Every group is split into two DISJOINT halves of 37, so each group has its
# own within-group null. Without that there is no way to know how many edges
# "disappear" between two samples that differ in nothing, and the answer
# turns out to be a very large number: an edge is a thresholded correlation,
# and correlations near the threshold cross it on resampling alone.
#
#   ctrlA / ctrlB    two halves of the control pool   -> null
#   nolA  / nolB     two halves of bp_nolith          -> null
#   litA  / litB     two halves of bp_lith            -> null
#   nolith vs lith   the contrast
#
# WHAT COUNTS AS A LOST EDGE
#
# Presence is counted over draws, not read off one network. An edge is
# CONSISTENTLY PRESENT in a group if it clears the threshold in at least
# PRES_HI of that group's subsamples, and CONSISTENTLY ABSENT if it clears
# in at most PRES_LO. Lost = consistently present in bp_nolith and
# consistently absent in bp_lith. That is deliberately strict: an edge that
# flickers is not evidence of anything.
#
# The same rule is applied to ctrlA vs ctrlB, nolA vs nolB and litA vs litB.
# If those within-group comparisons also lose large numbers of edges, the
# lithium count means nothing, and that comparison is the point of the row.
#
# MEMORY. Six 12368 x 12368 integer counters is 3.7 GB, plus a 1.2 GB
# adjacency in flight. This row needs a big pod and does not slice: the
# counters have to see every draw, so splitting across pods would mean
# shipping 3.7 GB of partial counts per pod.
# ===========================================================================

id <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(id) || id == "") id <- "netmet-068"
stopifnot(id == "netmet-068")

now_ <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%S")
msg  <- function(...) message(sprintf("[%s] %s", now_(), paste0(..., collapse = "")))
msg("=== ", id, " starting ===")

run_dir <- file.path("network/runs", id)
dir.create(run_dir, showWarnings = FALSE, recursive = TRUE)
dir.create("network/config", showWarnings = FALSE, recursive = TRUE)

SEED_BASE <- 20261009L + 68000L
N_DRAWS   <- 20L
N_SUB     <- 37L
POWER     <- 12L
THRESH    <- 0.05          # adjacency cutoff, as every other row in this family
PRES_HI   <- 0.80          # present in >= 80% of a group's subsamples
PRES_LO   <- 0.20          # absent  in >= 80% (i.e. present in <= 20%)
TOP_EDGES <- 200000L       # cap on the per-edge output
REF_CACHE <- "network/cache/ref_control_all_bicor_signed_p12_ds4_mch00_offsetrm.rds"

SUBSET <- suppressWarnings(as.integer(Sys.getenv("NETMET_SUBSET", "0")))
if (is.na(SUBSET)) SUBSET <- 0L

if (!file.exists(REF_CACHE)) { msg("DEPENDENCY: missing ", REF_CACHE); quit(save = "no", status = 1L) }
suppressPackageStartupMessages({ library(WGCNA) })
enableWGCNAThreads(); options(stringsAsFactors = FALSE)
source("network/00_load.R")
d <- load_project(cache = TRUE, verbose = FALSE)
genes <- rownames(d$logtpm)

if (SUBSET > 0L) {
  msg("*** NETMET_SUBSET=", SUBSET, " -- TEST RUN, results are not valid ***")
  set.seed(1L); genes <- sort(sample(genes, min(SUBSET, length(genes))))
  run_dir <- paste0(run_dir, "_test"); dir.create(run_dir, showWarnings = FALSE, recursive = TRUE)
}
NG <- length(genes)

sym <- tryCatch({
  s <- read.csv("network/runs/ann-044/reference_gene_modules.csv")
  setNames(s$symbol, s$gene)[genes]
}, error = function(e) setNames(rep(NA_character_, NG), genes))
label <- ifelse(is.na(sym) | sym == "", genes, sym)

mc <- tryCatch({ r <- readRDS(REF_CACHE)$moduleColors
                 names(r) <- rownames(d$logtpm); unname(r[genes]) },
               error = function(e) rep(NA_character_, NG))

sid <- colnames(d$logtpm)
pool <- list(ctrl = sid[!is.na(d$groups) & d$groups == "control"],
             nol  = sid[!is.na(d$groups) & d$groups == "bp_nolith"],
             lit  = sid[!is.na(d$groups) & d$groups == "bp_lith"])
stopifnot(all(lengths(pool) >= 2L * N_SUB))
msg(NG, " genes | pools ", paste(sprintf("%s=%d", names(pool), lengths(pool)), collapse = " "))

if (SUBSET == 0L) {
  cp <- file.path("network/config", paste0(id, ".json"))
  if (!file.exists(cp)) {
    sha <- tryCatch(trimws(system("git rev-parse --short HEAD", intern = TRUE)[1]),
                    error = function(e) "unknown", warning = function(w) "unknown")
    writeLines(c("{", paste0('  "id": "', id, '", "family": "netmetrics",'),
      '  "spec": "which edges lithium removes, with a within-group null for every group",',
      paste0('  "n_draws": ', N_DRAWS, ', "n_sub": ', N_SUB, ', "threshold": ', THRESH, ','),
      paste0('  "present_if": ">=', PRES_HI, ' of draws", "absent_if": "<=', PRES_LO, ' of draws",'),
      paste0('  "seed_base": ', SEED_BASE, ', "git_sha": "', sha, '"'), "}"), cp)
  }
}

## ---- six counters -----------------------------------------------------------
HALVES <- c("ctrlA", "ctrlB", "nolA", "nolB", "litA", "litB")
msg("allocating ", length(HALVES), " counters of ", NG, "^2 integers (",
    round(length(HALVES) * NG * NG * 4 / 1e9, 2), " GB) ...")
CNT <- lapply(HALVES, function(x) matrix(0L, NG, NG))
names(CNT) <- HALVES

for (k in seq_len(N_DRAWS)) {
  set.seed(SEED_BASE + k)
  sel <- list()
  for (p in names(pool)) {
    x <- sample(pool[[p]], 2L * N_SUB, replace = FALSE)
    sel[[paste0(p, "A")]] <- x[seq_len(N_SUB)]
    sel[[paste0(p, "B")]] <- x[N_SUB + seq_len(N_SUB)]
  }
  names(sel) <- sub("^ctrl", "ctrl", sub("^nol", "nol", sub("^lit", "lit", names(sel))))
  for (h in HALVES) {
    Ex <- expr_samples(d, sel[[h]])[, genes, drop = FALSE]
    A  <- adjacency(Ex, power = POWER, type = "signed", corFnc = "bicor")
    CNT[[h]] <- CNT[[h]] + (A > THRESH)
    rm(A, Ex); gc(verbose = FALSE)
  }
  msg("draw ", k, " of ", N_DRAWS, " done")
}

## ---- presence calls ---------------------------------------------------------
hi <- ceiling(PRES_HI * N_DRAWS); lo <- floor(PRES_LO * N_DRAWS)
msg("present if count >= ", hi, " of ", N_DRAWS, "; absent if count <= ", lo)

# A group's edge is present if BOTH its halves agree it is. Using both halves
# rather than one is what keeps a group's own sampling noise out of the call.
pres <- function(a, b) (CNT[[a]] >= hi) & (CNT[[b]] >= hi)
abst <- function(a, b) (CNT[[a]] <= lo) & (CNT[[b]] <= lo)

contrasts <- list(
  LITHIUM   = list(from = c("nolA", "nolB"), to = c("litA", "litB")),
  NULL_ctrl = list(from = c("ctrlA", "ctrlA"), to = c("ctrlB", "ctrlB")),
  NULL_nol  = list(from = c("nolA", "nolA"),  to = c("nolB", "nolB")),
  NULL_lit  = list(from = c("litA", "litA"),  to = c("litB", "litB")))

ut <- upper.tri(matrix(0L, NG, NG))
summ <- list(); perGene <- list(); LOST <- NULL
for (cn in names(contrasts)) {
  f <- contrasts[[cn]]$from; t <- contrasts[[cn]]$to
  P <- pres(f[1], f[2]); Q <- abst(t[1], t[2])
  lost <- P & Q
  gained <- abst(f[1], f[2]) & pres(t[1], t[2])
  nl <- sum(lost & ut); ng_ <- sum(gained & ut); np <- sum(P & ut)
  summ[[cn]] <- data.frame(contrast = cn, edges_present_in_from = np,
                           edges_lost = nl, edges_gained = ng_,
                           pct_lost = 100 * nl / max(np, 1))
  perGene[[cn]] <- data.frame(gene = genes, symbol = unname(label), module = mc,
                              contrast = cn,
                              n_present = rowSums(P), n_lost = rowSums(lost),
                              n_gained = rowSums(gained))
  msg(sprintf("  %-10s present %9d | lost %9d (%.1f%%) | gained %9d",
              cn, np, nl, 100 * nl / max(np, 1), ng_))
  if (cn == "LITHIUM") {
    w <- which(lost & ut, arr.ind = TRUE)
    if (nrow(w)) {
      str <- CNT[["nolA"]][w] + CNT[["nolB"]][w] - CNT[["litA"]][w] - CNT[["litB"]][w]
      o <- order(-str)[seq_len(min(TOP_EDGES, nrow(w)))]
      LOST <- data.frame(gene1 = genes[w[o, 1]], gene2 = genes[w[o, 2]],
                         sym1 = label[w[o, 1]], sym2 = label[w[o, 2]],
                         mod1 = mc[w[o, 1]], mod2 = mc[w[o, 2]],
                         nol_count = CNT[["nolA"]][w][o] + CNT[["nolB"]][w][o],
                         lit_count = CNT[["litA"]][w][o] + CNT[["litB"]][w][o])
    }
  }
  rm(P, Q, lost, gained); gc(verbose = FALSE)
}

write.csv(do.call(rbind, summ), file.path(run_dir, "summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, perGene), file.path(run_dir, "per_gene.csv"), row.names = FALSE)
if (!is.null(LOST)) write.csv(LOST, file.path(run_dir, "lost_edges.csv"), row.names = FALSE)

msg("")
msg("=== read the LITHIUM row against the three NULL rows ===")
msg("    if the nulls also lose large numbers, the lithium count is not a result")
msg("=== ", id, " COMPLETE ===")
