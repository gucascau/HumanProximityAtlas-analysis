#!/usr/bin/env Rscript
# Redo consensus, count branch and fusion for one comparison with the current ProxLabToolkit statistics
# (robust dependence correction, adjusted P <= 0.10, intensity posterior from raw p-values, enriched-only calls), reusing every
# per-method table of the impute_rule = "partial_mnar" run (Results/Rerun_partial_mnar/, see rerun_impute.R).
# Method tables are symlinked, not recomputed; the source run is not touched.
# Output goes to Results/Rerun_<RERUN_TAG>/<same path below Results/> (RERUN_TAG default robust; Rerun_brown = earlier run).
# Usage: Rscript rerun_consensus.R <table.tsv> <row>
# Output: <new out_dir>/ (toolkit outputs + STATUS)
.hpa_code <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); if (length(f)) normalizePath(file.path(dirname(f[1]), "../..")) else Sys.getenv("HPA_CODE", getwd()) })  # repository root (code)
args <- commandArgs(trailingOnly = TRUE)
tab <- read.delim(args[1], stringsAsFactors = FALSE, na.strings = character(0))
row <- tab[as.integer(args[2]), ]
B <- Sys.getenv("HPA_ROOT", .hpa_code)
for (f in list.files(file.path(.hpa_code, "ProxLabToolkit/R"), pattern = "\\.R$", full.names = TRUE)) source(f)

src <- sub(file.path(B, "Results/"), file.path(B, "Results/Rerun_partial_mnar/"), row$out_dir, fixed = TRUE)
tag <- Sys.getenv("RERUN_TAG", "robust")                 # output tree Results/Rerun_<tag>/
out_dir <- sub(file.path(B, "Results/"), file.path(B, paste0("Results/Rerun_", tag, "/")), row$out_dir, fixed = TRUE)
stopifnot(src != row$out_dir, out_dir != row$out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
status <- function(state, msg) {
  writeLines(paste(state, format(Sys.time(), "%F %T"), msg, sep = "\t"), file.path(out_dir, "STATUS"))
  message(state, ": ", msg)
}
if (file.exists(file.path(out_dir, "STATUS")) && startsWith(readLines(file.path(out_dir, "STATUS"))[1], "DONE"))
  quit(save = "no")
sst <- file.path(src, "STATUS")
if (!file.exists(sst) || !startsWith(readLines(sst)[1], "DONE")) { status("SKIPPED", "source run not DONE"); quit(save = "no") }

reuse <- c()
for (m in c("Limma", "ROTS", "DEP", "proDA", "DEqMS", "MSstats")) {
  f <- file.path(src, m, paste0(row$name, "__", m, "_results.csv"))
  if (file.exists(f)) {
    # symlink to the real directory (the partial_mnar run itself symlinks DEP/proDA/MSstats to the original)
    if (!file.exists(file.path(out_dir, m))) file.symlink(normalizePath(file.path(src, m)), file.path(out_dir, m))
    reuse <- c(reuse, m)
  }
}
g1 <- strsplit(row$group1_cols, ",")[[1]]
g2 <- strsplit(row$group2_cols, ",")[[1]]
# Use exactly the samples of the source run, whose method tables are reused: a few table rows were edited after the
# source runs (e.g. a control swapped). A sample only in the table is replaced, within its group, by the sample only
# in the source run (paired in order); without a replacement it is dropped.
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
    message("samples taken from the source run: ", paste(tab_only, collapse = ","), " -> ",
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
status("RUNNING", paste(tag, "; correction:", Sys.getenv("FISHER_CORRECTION", "robust"), "; reused:", paste(reuse, collapse = ",")))
fc <- Sys.getenv("FISHER_CORRECTION", "robust")          # dependence correction: robust (default), brown or kost
out <- tryCatch(run_pl_interactome(spec, paths, options = list(impute_rule = "partial_mnar", reuse_methods = reuse,
                                                               fisher_correction = fc)),
                error = function(e) e)
if (inherits(out, "error")) { status("FAILED", conditionMessage(out)); quit(save = "no", status = 1) }
status("DONE", sprintf("%d proteins tested, %d methods, %d DEPs (%d high-confidence); %s",
                       nrow(out$combined), length(out$results), nrow(out$deps),
                       sum(out$deps$Confidence == "High", na.rm = TRUE), tag))
