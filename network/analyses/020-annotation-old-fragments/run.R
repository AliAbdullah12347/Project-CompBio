#!/usr/bin/env Rscript
# ===========================================================================
# 020-annotation-old-fragments  Supplement to ann-044: what survives of analysis 012
# (ann-044 itself ran on the cluster 2026-11-09 and compared old vs new at term level
# only. This adds the surviving old-partition fragments: full gene lists for old
# darkturquoise/darkred, top-5 hubs per old module, and term recovery in ANY new module.)
#
# Originally drafted as ann-044 on the iMac before the cluster result was known:
#
# Why: analyses/012 annotated the RETRACTED 33-module decomposition (built before
# the library-offset fix). WGCNA names colours by size rank, so the 71-module
# base-001 reference re-uses those colour names for different gene sets. Every
# 012 annotation therefore describes a module that may no longer exist.
#
# Repeats 012's test exactly:
#   Fisher exact one-sided (over-representation), BH FDR<0.05 within
#   module x namespace, universe = all 12,368 network genes, GO terms with
#   >=10 universe genes, top 3 terms per module per namespace.
# Deliberate departures from 012 (both recorded in config):
#   1. kME is computed on OFFSET-REMOVED controls via expr_for(); 012 used raw
#      d$logtpm, which the lint now forbids and which is the very artifact that
#      retired the 33-module network.
#   2. Top 10 hubs per module (spec), not 012's top 5.
#   3. The one-sided Fisher p is computed with phyper(); for a 2x2 table with
#      alternative="greater" fisher.test's p IS the hypergeometric upper tail, so
#      the numbers are identical - verified on a sample of terms at run time.
# Also writes reference_gene_modules.csv (gene, module) for base-001, and the
# overlap between each old 33-module colour and its same-named new module.
# ===========================================================================
id <- "020-annotation-old-fragments"   # supplement to queue row ann-044 (run on the cluster 2026-11-09)

now_ <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%S")
msg  <- function(...) message(sprintf("[%s] %s", now_(), paste0(..., collapse = "")))
msg("=== ", id, " starting ===")

run_dir <- "network/analyses/020-annotation-old-fragments/results"; dir.create(run_dir, showWarnings = FALSE, recursive = TRUE)
cfg_dir <- "network/analyses/020-annotation-old-fragments"

REF_CACHE_KEY <- "control_all_bicor_signed_p12_ds4_mch00_offsetrm"
REF_CACHE     <- file.path("network/cache", paste0("ref_", REF_CACHE_KEY, ".rds"))
OLD_LABELS    <- "network/runs/mod-000-resolution/labels_p12_ds4.rds"
OLD_GO        <- "network/analyses/012-full-module-annotation/results/all_go_all_modules.csv"
SEED          <- 20261014L   # 012's seed; nothing here is random, recorded for completeness
FDR_CUT       <- 0.05
MIN_TERM      <- 10L
TOP_TERMS     <- 3L
TOP_HUBS      <- 10L

for (f in c(REF_CACHE, OLD_LABELS, OLD_GO))
  if (!file.exists(f)) { msg("DEPENDENCY MISSING: ", f); quit(save = "no", status = 1L) }

suppressPackageStartupMessages({ library(WGCNA); library(AnnotationDbi); library(GO.db); library(org.Hs.eg.db) })
enableWGCNAThreads()

cfg_path <- file.path(cfg_dir, "config.json")
if (!file.exists(cfg_path)) {
  q <- function(x) paste0('"', gsub('"', '\\\\"', x), '"')
  sha <- tryCatch(trimws(system("git rev-parse --short HEAD", intern = TRUE)[1]), error = function(e) "unknown")
  kv <- c(id = q(id), family = q("geneset"),
    spec = q("Repeat analyses/012 GO over-representation on base-001 71-module reference; write reference_gene_modules.csv; old-vs-new overlap"),
    ref_cache = q(REF_CACHE_KEY), old_labels = q(OLD_LABELS), old_go = q(OLD_GO),
    test = q("Fisher exact one-sided (greater), computed as phyper upper tail"),
    correction = q("BH within module x namespace"), fdr_cut = FDR_CUT,
    universe = q("all 12368 network genes"), min_term_universe_genes = MIN_TERM,
    top_terms = TOP_TERMS, top_hubs = TOP_HUBS,
    kme_expression = q("expr_for(d, group='control') offset-removed, n=234 (012 used raw logtpm)"),
    kme_method = q("Pearson cor of gene with module eigengene (as 012)"),
    old_partition_note = q("012 33-module labels file was overwritten by the 71-module rebuild; comparison uses surviving fragments: full gene lists for old darkturquoise/darkred, top-5 hubs per old module, old GO tables"),
    survive_rule = q("old top term (FDR<0.05 in 012) is FDR<0.05 in (a) same-named new module, (b) new module holding most old hubs, (c) any new module"),
    seed = SEED, git_sha = q(sha),
    r_version = q(paste(R.version$major, R.version$minor, sep = ".")),
    wgcna_version = q(as.character(packageVersion("WGCNA"))),
    org_hs_eg_db_version = q(as.character(packageVersion("org.Hs.eg.db"))),
    go_db_version = q(as.character(packageVersion("GO.db"))))
  writeLines(c("{", paste0('  "', names(kv), '": ', kv, collapse = ",\n"), "}"), cfg_path)
  msg("config written: ", cfg_path)
}

source("network/00_load.R"); d <- load_project()
all_genes <- rownames(d$logtpm); N <- length(all_genes)
stopifnot(N == 12368L)

ref <- readRDS(REF_CACHE)
colors <- ref$moduleColors
if (!is.null(names(colors))) colors <- colors[all_genes] else names(colors) <- all_genes
stopifnot(length(colors) == N, !anyNA(colors))
# cache has no gene names: confirm sizes match the base-001 run's record before trusting order
sz <- read.csv("network/runs/base-001/reference_module_sizes.csv")
tab <- table(colors)
chk <- setNames(sz[[2]], sz[[1]])
if (!all(as.integer(tab[names(chk)]) == as.integer(chk))) stop("base-001 module sizes do not match cache")
modules <- sort(setdiff(unique(colors), "grey"))
msg(length(modules), " non-grey modules (expect 71)")
stopifnot(length(modules) == 71L)

sym <- d$sym
symv <- if (is.data.frame(sym)) setNames(sym[[2]], sym[[1]]) else sym
gm <- data.frame(gene = all_genes, symbol = unname(symv[all_genes]), module = unname(colors))
# independent check: the cluster's ann-044 wrote per-gene assignments from the same cache
cl <- read.csv("network/runs/ann-044/reference_gene_modules.csv")
cl_mod <- setNames(cl[[grep("module", names(cl), value = TRUE)[1]]], cl[[1]])
agree <- mean(cl_mod[all_genes] == colors)
msg("agreement with cluster ann-044 reference_gene_modules.csv: ", round(100 * agree, 2), "%")
if (agree < 1) stop("module assignments disagree with cluster ann-044 - stop and investigate")

# ---- GO sets ----------------------------------------------------------------
eg2go <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = all_genes,
            columns = c("GOALL", "ONTOLOGYALL"), keytype = "ENSEMBL"))
eg2go <- unique(eg2go[!is.na(eg2go$GOALL), c("ENSEMBL", "GOALL", "ONTOLOGYALL")])
msg(length(unique(eg2go$ENSEMBL)), " genes with GO annotation")
go_by_ns <- lapply(c(BP = "BP", CC = "CC", MF = "MF"), function(ns) {
  s <- eg2go[eg2go$ONTOLOGYALL == ns, ]
  t <- lapply(split(s$ENSEMBL, s$GOALL), function(g) unique(intersect(g, all_genes)))
  t[lengths(t) >= MIN_TERM]
})
term_names <- suppressMessages(Term(unique(unlist(lapply(go_by_ns, names)))))
# long (gene, term) table per namespace; counting via table() keeps memory small
# (a genes x terms logical matrix would be ~1 GB and earlier runs here were OOM-killed)
pairs <- lapply(go_by_ns, function(t) data.frame(gene = unlist(t, use.names = FALSE),
                                                 term = rep(names(t), lengths(t))))
Ksz   <- lapply(go_by_ns, lengths)

run_go <- function(mg, ns) {
  P <- pairs[[ns]]; K <- Ksz[[ns]]; n <- length(mg)
  a <- table(factor(P$term[P$gene %in% mg], levels = names(K)))
  a <- as.integer(a[names(K)])
  p <- phyper(a - 1, K, N - K, n, lower.tail = FALSE)
  r <- data.frame(go_id = names(K), n_mod = a, n_universe = as.integer(K), p_fisher = p)
  r$fdr <- p.adjust(r$p_fisher, "BH")
  r$term_name <- unname(term_names[r$go_id])
  r[order(r$p_fisher), ]
}

# verify phyper == fisher.test on a sample of terms (departure 3)
set.seed(SEED)
v <- run_go(all_genes[colors == modules[1]], "BP"); vi <- sample(nrow(v), 25)
fp <- sapply(vi, function(i) { a <- v$n_mod[i]; n <- sum(colors == modules[1]); K <- v$n_universe[i]
  fisher.test(matrix(c(a, n - a, K - a, N - n - K + a), 2), alternative = "greater")$p.value })
stopifnot(max(abs(log10(pmax(fp, 1e-300)) - log10(pmax(v$p_fisher[vi], 1e-300)))) < 1e-6)
msg("phyper matches fisher.test on 25 sampled terms")

# ---- kME on offset-removed controls ----------------------------------------
E_ctrl <- expr_for(d, group = "control")
stopifnot(nrow(E_ctrl) == 234L, identical(colnames(E_ctrl), all_genes))
MEs <- moduleEigengenes(E_ctrl, colors = colors, excludeGrey = TRUE)$eigengenes

all_go <- list(); top_go <- list(); hubs <- list()
for (m in modules) {
  mg <- all_genes[colors == m]
  me <- MEs[[paste0("ME", m)]]
  k  <- as.numeric(cor(E_ctrl[, mg, drop = FALSE], me))
  h  <- data.frame(module = m, ensembl_id = mg, symbol = unname(symv[mg]), kME = round(k, 4))
  hubs[[m]] <- head(h[order(-h$kME), ], TOP_HUBS)
  for (ns in c("BP", "CC", "MF")) {
    r <- run_go(mg, ns); r$module <- m; r$namespace <- ns; r$n_module_genes <- length(mg)
    r$n_sig_fdr05 <- sum(r$fdr < FDR_CUT)
    all_go[[paste(m, ns)]] <- r[r$p_fisher < 0.01, ]   # full table is huge; keep nominal p<0.01
    top_go[[paste(m, ns)]] <- head(r, TOP_TERMS)
  }
}
all_go <- do.call(rbind, all_go); top_go <- do.call(rbind, top_go); hubs <- do.call(rbind, hubs)
write.csv(all_go, file.path(run_dir, "go_all_modules_p01.csv"), row.names = FALSE)
write.csv(top_go, file.path(run_dir, "top3_go_per_module.csv"), row.names = FALSE)
write.csv(hubs,   file.path(run_dir, "hub_genes_top10.csv"), row.names = FALSE)

summ <- do.call(rbind, lapply(modules, function(m) {
  row <- data.frame(module = m, n_genes = sum(colors == m),
                    hub1 = hubs$symbol[hubs$module == m][1], hub1_kME = hubs$kME[hubs$module == m][1])
  for (ns in c("BP", "CC", "MF")) {
    t <- top_go[top_go$module == m & top_go$namespace == ns, ]
    row[[paste0("top_", ns)]] <- t$term_name[1]; row[[paste0("top_", ns, "_fdr")]] <- signif(t$fdr[1], 3)
    row[[paste0("nsig_", ns)]] <- t$n_sig_fdr05[1]
  }
  row
}))
summ$any_sig <- (summ$top_BP_fdr < FDR_CUT) | (summ$top_CC_fdr < FDR_CUT) | (summ$top_MF_fdr < FDR_CUT)
write.csv(summ, file.path(run_dir, "module_summary_table.csv"), row.names = FALSE)
msg(sum(summ$any_sig), "/", nrow(summ), " modules have >=1 GO term at FDR<0.05")

# ---- old (33-module, retracted) vs new (71-module) --------------------------
# The 33-module labels file named in 012 (mod-000-resolution/labels_p12_ds4.rds)
# was OVERWRITTEN when mod-000 was rebuilt on offset-removed expression; it now
# holds the 71-module partition (checked below, and a first test run of this
# script found Jaccard = 1 for every module for exactly that reason). .rds files
# are gitignored, so the old partition is gone. What survives of it:
#   - full gene lists for old darkturquoise (006) and old darkred (011)
#   - the top-5 kME hub genes of every old module (012 hub_genes_top5.csv)
#   - every old GO result (012 all_go_all_modules.csv, with old module sizes)
# So the overlap is reported three ways: full Jaccard where the gene list exists,
# where the old hubs landed, and whether each old top term is FDR<0.05 in ANY
# new module (and whether that module is the one the old hubs went to).
lab_now <- labels2colors(readRDS(OLD_LABELS))
if (length(lab_now) == N && identical(unname(lab_now), unname(colors)))
  msg("CONFIRMED: ", OLD_LABELS, " now holds the CURRENT 71-module partition; old 33-module labels are lost")
old_go   <- read.csv(OLD_GO)
old_hubs <- read.csv("network/analyses/012-full-module-annotation/results/hub_genes_top5.csv")
old_full <- list(darkturquoise = read.csv("network/analyses/006-darkturquoise-annotation/results/darkturquoise_genes.csv")$ensembl_id,
                 darkred       = read.csv("network/analyses/011-darkred-annotation/results/darkred_genes.csv")$ensembl_id)
old_mods <- sort(unique(old_go$module))
msg(length(old_mods), " old modules in 012 GO results")
jac <- function(a, b) length(intersect(a, b)) / length(union(a, b))
go_new <- lapply(c(BP = "BP", CC = "CC", MF = "MF"), function(ns)
  setNames(lapply(modules, function(k) run_go(all_genes[colors == k], ns)), modules))
fdr_in <- function(term, ns, k) { r <- go_new[[ns]][[k]]; r$fdr[r$go_id == term][1] }

ov <- do.call(rbind, lapply(old_mods, function(m) {
  ot <- old_go[old_go$module == m, ]; ot <- ot[order(ot$p_fisher), ]
  hg <- old_hubs$ensembl_id[old_hubs$module == m]
  hn <- colors[hg]; tb <- sort(table(hn), decreasing = TRUE)
  hub_major <- names(tb)[1]
  out <- data.frame(old_module = m, old_n = ot$n_module_genes[1],
    new_same_name_n = if (m %in% modules) sum(colors == m) else 0L,
    old_hubs_in_same_name = sum(hn == m), old_hub_majority_new = hub_major,
    old_hub_majority_count = as.integer(tb[1]), n_old_hubs = length(hg),
    full_list = m %in% names(old_full), jaccard_same_name = NA_real_,
    best_new = NA_character_, best_jaccard = NA_real_)
  if (m %in% names(old_full)) {
    og <- old_full[[m]]; js <- vapply(modules, function(k) jac(og, all_genes[colors == k]), 0)
    out$jaccard_same_name <- round(if (m %in% modules) jac(og, all_genes[colors == m]) else 0, 3)
    out$best_new <- names(which.max(js)); out$best_jaccard <- round(max(js), 3)
  }
  for (ns in c("BP", "CC", "MF")) {
    t1 <- ot[ot$namespace == ns, ][1, ]
    out[[paste0("old_top_", ns)]] <- t1$term_name
    out[[paste0("old_top_", ns, "_fdr")]] <- signif(t1$fdr, 3)
    f <- vapply(modules, function(k) fdr_in(t1$go_id, ns, k), 0)
    out[[paste0("new_best_module_", ns)]] <- names(which.min(f))
    out[[paste0("new_best_fdr_", ns)]] <- signif(min(f, na.rm = TRUE), 3)
    out[[paste0("same_name_fdr_", ns)]] <- if (m %in% modules) signif(f[[m]], 3) else NA
    out[[paste0("hub_major_fdr_", ns)]] <- signif(f[[hub_major]], 3)
  }
  so <- c(out$old_top_BP_fdr, out$old_top_CC_fdr, out$old_top_MF_fdr) < FDR_CUT
  out$old_had_sig        <- any(so)
  out$term_sig_same_name <- any(so & c(out$same_name_fdr_BP, out$same_name_fdr_CC, out$same_name_fdr_MF) < FDR_CUT, na.rm = TRUE)
  out$term_sig_hub_major <- any(so & c(out$hub_major_fdr_BP, out$hub_major_fdr_CC, out$hub_major_fdr_MF) < FDR_CUT, na.rm = TRUE)
  out$term_sig_anywhere  <- any(so & c(out$new_best_fdr_BP, out$new_best_fdr_CC, out$new_best_fdr_MF) < FDR_CUT, na.rm = TRUE)
  out
}))
write.csv(ov, file.path(run_dir, "old33_vs_new71_overlap.csv"), row.names = FALSE)
s <- ov[ov$old_had_sig, ]
msg("old modules with >=1 FDR<0.05 top term: ", nrow(s), "/", nrow(ov),
    "; term FDR<0.05 in same-named new module: ", sum(s$term_sig_same_name),
    "; in module holding most old hubs: ", sum(s$term_sig_hub_major),
    "; in any new module: ", sum(s$term_sig_anywhere))
msg("old hubs landing in same-named new module: ", sum(ov$old_hubs_in_same_name), "/", sum(ov$n_old_hubs))
for (m in names(old_full)) { r <- ov[ov$old_module == m, ]
  msg(m, ": old n=", r$old_n, " new same-name n=", r$new_same_name_n, " Jaccard=", r$jaccard_same_name,
      "; best new=", r$best_new, " (J=", r$best_jaccard, "); old top CC '", r$old_top_CC, "' FDR in same-name=",
      r$same_name_fdr_CC, ", best anywhere=", r$new_best_fdr_CC, " in ", r$new_best_module_CC) }
rib <- summ[grepl("ribosom|cytosolic large|translation", paste(summ$top_CC, summ$top_BP), ignore.case = TRUE), c("module", "n_genes", "hub1", "top_CC", "top_CC_fdr")]
if (nrow(rib)) { msg("modules whose top term is ribosomal/translation:"); print(rib, row.names = FALSE) }
msg("=== ", id, " DONE ===")
