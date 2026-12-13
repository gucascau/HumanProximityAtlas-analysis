#!/usr/bin/env Rscript
# Re-run ProxLabToolkit with the final statistics (robust dependence correction, defaults of run_pl_interactome) but a
# different missing-value rule, for one comparison of a benchmark table (null.tsv or spike.tsv). Used to compare the
# default rule (partial_mnar, published run in Results/Rerun_robust/) with kNN-only and MinProb-only imputation.
# Exactly the samples of the published run are used (same swap handling as rerun_consensus.R). Only Limma, ROTS and
# DEqMS use the imputed matrix, so they are recomputed; DEP (own imputation), proDA (no imputation) and MSstats (own
# model) are symlinked from the published run. Consensus, count branch and fusion are redone.
# The published run is not touched: output goes to Results/Rerun_final_<tag>/<same path below Results/>
# (tag = rule unless RERUN_TAG is set).
# Usage: Rscript rerun_impute_final.R <table.tsv> <row> <rule: knn | minprob | partial_mnar | mixed>
.hpa_code <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); if (length(f)) normalizePath(file.path(dirname(f[1]), "../..")) else Sys.getenv("HPA_CODE", getwd()) })  # repository root (code)
args <- commandArgs(trailingOnly = TRUE)
tab <- read.delim(args[1], stringsAsFactors = FALSE, na.strings = character(0))
row <- tab[as.integer(args[2]), ]
rule <- args[3]
B <- Sys.getenv("HPA_ROOT", .hpa_code)
for (f in list.files(file.path(.hpa_code, "ProxLabToolkit/R"), pattern = "\\.R$", full.names = TRUE)) source(f)

src <- sub(file.path(B, "Results/"), file.path(B, "Results/Rerun_robust/"), row$out_dir, fixed = TRUE)
tag <- Sys.getenv("RERUN_TAG", rule)
out_dir <- sub(file.path(B, "Results/"), file.path(B, paste0("Results/Rerun_final_", tag, "/")), row$out_dir,
               fixed = TRUE)
stopifnot(src != row$out_dir, out_dir != row$out_dir, out_dir != src)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
status <- function(state, msg) {
  writeLines(paste(state, format(Sys.time(), "%F %T"), msg, sep = "\t"), file.path(out_dir, "STATUS"))
  message(state, ": ", msg)
}
if (file.exists(file.path(out_dir, "STATUS")) && startsWith(readLines(file.path(out_dir, "STATUS"))[1], "DONE"))
  quit(save = "no")
sst <- file.path(src, "STATUS")
if (!file.exists(sst) || !startsWith(readLines(sst)[1], "DONE")) { status("SKIPPED", "published run not DONE"); quit(save = "no") }

reuse <- c()
for (m in c("DEP", "proDA", "MSstats")) {
  f <- file.path(src, m, paste0(row$name, "__", m, "_results.csv"))
  if (file.exists(f)) {
    if (!file.exists(file.path(out_dir, m))) file.symlink(normalizePath(file.path(src, m)), file.path(out_dir, m))
    reuse <- c(reuse, m)
  }
}
g1 <- strsplit(row$group1_cols, ",")[[1]]
g2 <- strsplit(row$group2_cols, ",")[[1]]
# samples of the published run (see rerun_consensus.R)
nm <- file.path(src, paste0(row$name, "__normalized_imputed_matrix.csv"))
if (file.exists(nm)) {
  used <- setdiff(colnames(read.csv(nm, nrows = 1, check.names = FALSE)), "Gene")
  tab_only <- setdiff(c(g1, g2), used)
  run_only <- setdiff(used, c(g1, g2))
  if (length(tab_only) || length(run_only)) {
    for (i in seq_along(tab_only)) {
      new <- if (i <= length(run_only)) run_only[i] else NA
      if (tab_only[i] %in% g1) g1 <- na.omit(replace(g1, g1 == tab_only[i], new)) else
        g2 <- na.omit(replace(g2, g2 == tab_only[i], new))
    }
    stopifnot(setequal(c(g1, g2), used))
    message("samples taken from the published run: ", paste(tab_only, collapse = ","), " -> ",
            paste(run_only, collapse = ","))
  }
}
g1 <- as.character(g1)
g2 <- as.character(g2)
spec <- comparison_spec(name = row$name, group1_name = row$group1_name, group1_cols = g1,
                        group2_name = row$group2_name, group2_cols = g2, max_na = row$max_na)
pep <- file.path(row$inputs_dir, "combined_peptide.tsv")
paths <- list(combined_protein_path = file.path(row$inputs_dir, "combined_protein.csv"),
              psm_dir = row$psm_dir, msstats_path = NULL,
              combined_peptide_path = if (file.exists(pep)) pep else NULL,
              contaminant_list_path = NULL, out_dir = out_dir)
status("RUNNING", paste("rule", rule, "; reused:", paste(reuse, collapse = ",")))
out <- tryCatch(run_pl_interactome(spec, paths, options = list(impute_rule = rule, reuse_methods = reuse,
                                                               fisher_correction = "robust")),
                error = function(e) e)
if (inherits(out, "error")) { status("FAILED", conditionMessage(out)); quit(save = "no", status = 1) }
status("DONE", sprintf("%d proteins tested, %d methods, %d DEPs (%d high-confidence); rule %s",
                       nrow(out$combined), length(out$results), nrow(out$deps),
                       sum(out$deps$Confidence == "High", na.rm = TRUE), rule))
