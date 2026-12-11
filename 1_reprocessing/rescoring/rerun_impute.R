#!/usr/bin/env Rscript
# Re-run ProxLabToolkit with a different missing-value rule (impute_mixed(rule = ...)) for one comparison of a
# benchmark table (null.tsv, spike.tsv or real.tsv). Only Limma, ROTS and DEqMS use the imputed matrix, so DEP,
# proDA and MSstats are reloaded from the original run (symlinked); consensus, count branch and fusion are redone.
# The original results are not touched: output goes to Results/Rerun_<rule>/<same path below Results/>.
# Usage: Rscript rerun_impute.R <table.tsv> <row> [rule = partial_mnar]
# Output: <new out_dir>/ (toolkit outputs + STATUS)
.hpa_code <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); if (length(f)) normalizePath(file.path(dirname(f[1]), "../..")) else Sys.getenv("HPA_CODE", getwd()) })  # repository root (code)
args <- commandArgs(trailingOnly = TRUE)
tab <- read.delim(args[1], stringsAsFactors = FALSE, na.strings = character(0))
row <- tab[as.integer(args[2]), ]
rule <- if (length(args) >= 3) args[3] else "partial_mnar"
B <- Sys.getenv("HPA_ROOT", .hpa_code)
for (f in list.files(file.path(.hpa_code, "ProxLabToolkit/R"), pattern = "\\.R$", full.names = TRUE)) source(f)

orig <- row$out_dir
out_dir <- sub(file.path(B, "Results/"), file.path(B, paste0("Results/Rerun_", rule, "/")), orig, fixed = TRUE)
stopifnot(out_dir != orig)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
status <- function(state, msg) {
  writeLines(paste(state, format(Sys.time(), "%F %T"), msg, sep = "\t"), file.path(out_dir, "STATUS"))
  message(state, ": ", msg)
}
if (file.exists(file.path(out_dir, "STATUS")) && startsWith(readLines(file.path(out_dir, "STATUS"))[1], "DONE"))
  quit(save = "no")
ost <- file.path(orig, "STATUS")
if (!file.exists(ost) || !startsWith(readLines(ost)[1], "DONE")) { status("SKIPPED", "original not DONE"); quit(save = "no") }

reuse <- c()
for (m in c("DEP", "proDA", "MSstats")) {
  f <- file.path(orig, m, paste0(row$name, "__", m, "_results.csv"))
  if (file.exists(f)) {
    if (!file.exists(file.path(out_dir, m))) file.symlink(file.path(orig, m), file.path(out_dir, m))
    reuse <- c(reuse, m)
  }
}
g1 <- strsplit(row$group1_cols, ",")[[1]]
g2 <- strsplit(row$group2_cols, ",")[[1]]
spec <- comparison_spec(name = row$name, group1_name = row$group1_name, group1_cols = g1,
                        group2_name = row$group2_name, group2_cols = g2, max_na = row$max_na)
pep <- file.path(row$inputs_dir, "combined_peptide.tsv")
paths <- list(combined_protein_path = file.path(row$inputs_dir, "combined_protein.csv"),
              psm_dir = row$psm_dir, msstats_path = NULL,
              combined_peptide_path = if (file.exists(pep)) pep else NULL,
              contaminant_list_path = NULL, out_dir = out_dir)
status("RUNNING", paste("rule", rule, "; reused:", paste(reuse, collapse = ",")))
out <- tryCatch(run_pl_interactome(spec, paths, options = list(impute_rule = rule, reuse_methods = reuse)),
                error = function(e) e)
if (inherits(out, "error")) { status("FAILED", conditionMessage(out)); quit(save = "no", status = 1) }
status("DONE", sprintf("%d proteins tested, %d methods, %d DEPs (%d high-confidence); rule %s",
                       nrow(out$combined), length(out$results), nrow(out$deps),
                       sum(out$deps$Confidence == "High", na.rm = TRUE), rule))
