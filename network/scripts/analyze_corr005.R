# corr-005 vs base-001: preservation summary + partition agreement (ARI, Jaccard). Run from repo root.
s <- function(run){
  d <- file.path("network/runs", run)
  nl <- read.csv(file.path(d,"results_nolith.csv")); ls <- read.csv(file.path(d,"results_lith_summary.csv"))
  al <- read.csv(file.path(d,"results_lith_alldraws.csv"))
  nm <- nrow(nl)-1
  g_nl <- nl[nl$module=="gold",]; g_l <- ls[ls$module=="gold",]
  real_nl <- nl[!nl$module %in% c("gold","grey"),]; real_l <- ls[!ls$module %in% c("gold","grey"),]
  # per draw: is gold last by medianRank, how many modules beat gold Z
  per <- split(al, al$draw)
  goldlast <- sum(sapply(per, function(x) x$medianRank[x$module=="gold"] == max(x$medianRank)))
  beat_all <- sum(sapply(unique(real_l$module), function(m) all(sapply(per, function(x) x$Zsummary[x$module==m] > x$Zsummary[x$module=="gold"]))))
  cat(sprintf("%s: modules=%d | nolith gold Z=%.2f rank %g/%d, %d/%d real > gold, real median Z=%.2f, min=%.2f\n",
    run, nrow(real_nl), g_nl$Zsummary, g_nl$medianRank, nrow(nl), sum(real_nl$Zsummary>g_nl$Zsummary), nrow(real_nl), median(real_nl$Zsummary), min(real_nl$Zsummary)))
  cat(sprintf("   lith draws=%d gold Z mean=%.2f sd=%.2f [%.2f,%.2f]; gold last %d/%d draws; %d real beat gold all draws; real median meanZ=%.2f; n<10=%d\n",
    length(per), g_l$Zsummary_mean, g_l$Zsummary_sd, g_l$Zsummary_min, g_l$Zsummary_max, goldlast, length(per), beat_all, median(real_l$Zsummary_mean), sum(real_l$Zsummary_mean<10)))
  m <- merge(real_nl[,c("module","Zsummary")], real_l[,c("module","Zsummary_mean")])
  cat(sprintf("   spearman(nolith Z, lith mean Z) = %.3f ; nolith-lith median diff=%.2f\n", cor(m$Zsummary,m$Zsummary_mean,method="spearman"), median(m$Zsummary-m$Zsummary_mean)))
}
for (r in c("corr-005","base-001")) s(r)
sz <- read.csv("network/runs/corr-005/reference_module_sizes.csv"); cat("grey:", sz$Freq[sz$moduleColors=="grey"], " largest:", max(sz$Freq[sz$moduleColors!="grey"]), " total:", sum(sz$Freq), "\n")
sz <- read.csv("network/runs/base-001/reference_module_sizes.csv"); cat("base-001 grey:", sz$Freq[sz[[1]]=="grey"], " largest:", max(sz$Freq[sz[[1]]!="grey"]), "\n")
sf <- read.csv("network/runs/corr-005/sft_r2_curve.csv"); r2 <- -sign(sf[,3])*sf[,2]; cat("SFT signed R2 max", round(max(r2),3), "at power", which.max(r2), "; at 12:", round(r2[12],3), "\n")
source("network/00_load.R"); d <- load_project(); a <- readRDS("network/cache/ref_control_all_bicor_signed_p12_ds4_mch00_offsetrm.rds")$moduleColors; names(a) <- rownames(d$logtpm)
b <- readRDS("network/cache/ref_control_all_pearson_signed_p12_ds4_mch00_offsetrm.rds")$moduleColors
stopifnot(identical(names(b), rownames(d$logtpm))); g <- intersect(names(a), names(b)); a <- a[g]; b <- b[g]; cat("genes", length(g), "\n")
# adjusted Rand index by hand (no new packages)
tab <- table(a,b); n <- sum(tab); c2 <- function(x) sum(choose(x,2))
idx <- c2(tab); ea <- c2(rowSums(tab)); eb <- c2(colSums(tab)); exp <- ea*eb/choose(n,2)
cat(sprintf("ARI=%.3f\n", (idx-exp)/((ea+eb)/2-exp)))
# best Jaccard match for each bicor module (non-grey)
J <- vapply(setdiff(unique(a),"grey"), function(m){ ga<-g[a==m]; max(sapply(setdiff(unique(b),"grey"), function(k){gb<-g[b==k]; length(intersect(ga,gb))/length(union(ga,gb))}))}, 0)
cat(sprintf("bicor modules best-match Jaccard: median %.2f; >=0.5: %d/%d; <0.3: %d\n", median(J), sum(J>=.5), length(J), sum(J<.3)))
cat("grey bicor", sum(a=="grey"), " grey pearson", sum(b=="grey"), " grey->both", sum(a=="grey"&b=="grey"), "\n")
