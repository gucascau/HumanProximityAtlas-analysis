#!/usr/bin/env Rscript
# Test of alternative missing-value rules for ProxLabToolkit's intensity branch (spike-in diagnosis: proteins detected
# in every bait run but in only some control runs are imputed by kNN as "missing at random", which shrinks their
# enrichment; sensitivity 0.20 vs 0.50 for SAINTexpress-int).
#
# Rules (applied per protein and group; the current rule always applies first):
#   base   current toolkit: a protein missing in an entire group -> MinProb (left-censored); all other gaps -> kNN
#   oc     + a group with some missing values while the other group is complete -> MinProb for that group's gaps
#   ocmaj  as oc, but only when at least half of that group's runs are missing
#   ocmin  as oc, but those gaps get the protein's lowest observed value in that group (censored at the minimum)
# Everything else is the toolkit's own code (sourced). Only Limma, ROTS and DEqMS use the imputed matrix, so they are
# recomputed; DEP (own imputation), proDA (no imputation) and MSstats (own model) are reloaded from the original
# run. Consensus, count branch and fusion are recomputed.
# Usage: Rscript impute_variants.R <table.tsv> <row> <rule>
# Output: Results/Benchmark/impute_test/<rule>/<dataset>/<name>/<name>__FusedInteractomeScore.csv
.hpa_code <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); if (length(f)) normalizePath(file.path(dirname(f[1]), "../..")) else Sys.getenv("HPA_CODE", getwd()) })  # repository root (code)
args <- commandArgs(trailingOnly = TRUE)
tab <- read.delim(args[1], stringsAsFactors = FALSE)
row <- tab[as.integer(args[2]), ]
rule <- args[3]
B <- Sys.getenv("HPA_ROOT", .hpa_code)
for (f in list.files(file.path(.hpa_code, "ProxLabToolkit/R"), pattern = "\\.R$", full.names = TRUE)) source(f)
out_dir <- file.path(B, "Results/Benchmark/impute_test", rule, row$dataset, row$name)
fn <- file.path(out_dir, paste0(row$name, "__FusedInteractomeScore.csv"))
if (file.exists(fn)) quit(save = "no")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

impute_variant <- function(mat, cond, rule, q = 0.01, tune_sigma = 1, seed = 1000000) {
  na <- is.na(mat)
  grp <- unique(cond)
  ng <- sapply(grp, function(g) sum(cond == g))
  nmiss <- sapply(grp, function(g) rowSums(na[, cond == g, drop = FALSE]))
  if (is.null(dim(nmiss))) nmiss <- matrix(nmiss, nrow = 1)
  mnar_protein <- classify_mnar(mat, cond)                      # current rule
  mar_knn <- impute::impute.knn(mat, colmax = 1)$data
  set.seed(seed)
  minprob <- imputeLCMD::impute.MinProb(mat, q = q, tune.sigma = tune_sigma)
  out <- mat
  out[na & !mnar_protein] <- mar_knn[na & !mnar_protein]
  out[na & mnar_protein] <- minprob[na & mnar_protein]
  if (rule != "base") {
    for (j in seq_along(grp)) {
      cols <- which(cond == grp[j])
      other_complete <- rowSums(nmiss[, -j, drop = FALSE]) == 0
      flag <- !mnar_protein & other_complete & nmiss[, j] > 0
      if (rule == "ocmaj") flag <- flag & nmiss[, j] >= ng[j] / 2
      for (i in which(flag)) {
        gaps <- cols[na[i, cols]]
        out[i, gaps] <- if (rule == "ocmin") min(mat[i, cols], na.rm = TRUE) else minprob[i, gaps]
      }
    }
  }
  attr(out, "n_flagged") <- if (rule == "base") 0L else NA
  out
}

g1 <- strsplit(row$group1_cols, ",")[[1]]
g2 <- strsplit(row$group2_cols, ",")[[1]]
spec <- comparison_spec(name = row$name, group1_name = row$group1_name, group1_cols = g1,
                        group2_name = row$group2_name, group2_cols = g2, max_na = row$max_na)
pro <- load_fragpipe_protein(file.path(row$inputs_dir, "combined_protein.csv"))
intens_raw <- extract_intensity_matrix(pro, spec)
norm <- log2_quantile_normalize(intens_raw)
cond <- c(rep(spec$group1_label, length(g1)), rep(spec$group2_label, length(g2)))
dat <- impute_variant(norm$intens_tran_normalized, cond, rule)

res <- list()
res$Limma <- run_limma(dat, spec)
res$ROTS <- run_rots(dat, spec, B = 10000, K = 500, seed = 1234)
orig <- row$out_dir
rd <- function(m) {
  f <- file.path(orig, m, paste0(row$name, "__", m, "_results.csv"))
  if (file.exists(f)) read.csv(f, check.names = FALSE) else NULL
}
res$DEP <- rd("DEP")
res$proDA <- rd("proDA")
gene_map <- pro[, c("Protein", "Gene")]
labels <- c(g1, g2)
psm <- min_psm_for_comparison(load_psm_counts(row$psm_dir, labels), labels) %>% left_join(gene_map, by = "Protein")
med <- setNames(apply(as.data.frame(psm)[, paste0(labels, "_psm"), drop = FALSE], 1,
                      function(x) median(as.numeric(x))), psm$Gene)
res$DEqMS <- run_deqms(dat, spec, setNames(psm$min_psm, psm$Gene), med)
res$MSstats <- rd("MSstats")
res <- res[!sapply(res, is.null)]
combined <- combine_pvalues(res)
cnt <- run_count_branch(pro_file_update = pro, spec = spec)
fused <- fuse_branches(cnt, combined)
write.csv(fused, fn, row.names = FALSE)
message(rule, " ", row$dataset, " ", row$name, ": ", length(res), " methods")
