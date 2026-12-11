#!/usr/bin/env Rscript
# Run ProxLabToolkit (run_pl_interactome: Limma/ROTS/DEP/proDA/DEqMS/MSstats consensus + count
# branch, fused) for one bait-vs-control comparison of the ProxLabelTest datasets.
# Usage: Rscript run_toolkit_comparison.R <comparisons.tsv> <row number (1-based)>
# Output: Results/ProxLabelTest/ProxLabToolkit/<dataset>/<comparison>/ (+ STATUS file)

.hpa_code <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); if (length(f)) normalizePath(file.path(dirname(f[1]), "../..")) else Sys.getenv("HPA_CODE", getwd()) })  # repository root (code)
args <- commandArgs(trailingOnly = TRUE)
comparisons <- read.delim(args[1], stringsAsFactors = FALSE)
row <- comparisons[as.integer(args[2]), ]

toolkit_dir <- file.path(.hpa_code, "ProxLabToolkit")
fp_dir <- file.path(Sys.getenv("HPA_ROOT", .hpa_code), "Results/ProxLabelTest/FragPipe")
out_root <- file.path(Sys.getenv("HPA_ROOT", .hpa_code), "Results/ProxLabelTest/ProxLabToolkit")
for (f in list.files(file.path(toolkit_dir, "R"), pattern = "\\.R$", full.names = TRUE)) source(f)

inp <- file.path(out_root, row$dataset, "inputs")
out_dir <- file.path(out_root, row$dataset, row$name)
# PLStream comparisons (prepare_pl_toolkit.py) carry their own paths
if ("inputs_dir" %in% names(row)) inp <- row$inputs_dir
if ("out_dir" %in% names(row)) out_dir <- row$out_dir
psm_path <- if ("psm_dir" %in% names(row)) row$psm_dir else file.path(fp_dir, row$dataset)   # <sample>/psm.tsv
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
status <- function(state, msg) {
  writeLines(paste(state, format(Sys.time(), "%F %T"), msg, sep = "\t"), file.path(out_dir, "STATUS"))
  message(state, ": ", msg)
}
g1 <- strsplit(row$group1_cols, ",")[[1]]
g2 <- strsplit(row$group2_cols, ",")[[1]]
spec <- comparison_spec(name = row$name,
                        group1_name = row$group1_name, group1_cols = g1,
                        group2_name = row$group2_name, group2_cols = g2,
                        max_na = row$max_na)

# RECONSENSUS=1: redo only consensus + count branch + fusion of a DONE comparison from its saved
# per-method tables (after the inner_join -> left_join fix in join_method_results())
if (Sys.getenv("RECONSENSUS") == "1") {
  old <- strsplit(readLines(file.path(out_dir, "STATUS"))[1], "\t")[[1]]
  if (old[1] != "DONE") { message("not DONE, nothing to redo: ", out_dir); quit(save = "no") }
  n_old <- as.integer(sub(".* (\\d) methods.*", "\\1", old[3]))
  methods <- c("Limma", "ROTS", "DEP", "proDA", "DEqMS", "MSstats")
  if (grepl("MSstats skipped", old[3])) methods <- setdiff(methods, "MSstats")
  methods <- methods[file.exists(file.path(out_dir, methods, paste0(row$name, "__", methods, "_results.csv")))]
  if (length(methods) != n_old) {
    status("FAILED", sprintf("reconsensus: %d method tables found, STATUS had %d", length(methods), n_old))
    quit(save = "no", status = 1)
  }
  bak <- file.path(out_dir, "pre_leftjoin")
  dir.create(bak, showWarnings = FALSE)
  for (f in paste0(row$name, c("__FinalCombinedPvalue_IntegratedMethods.csv", "__FusedInteractomeScore.csv", "__DEPs.csv")))
    if (file.exists(file.path(out_dir, f)) && !file.exists(file.path(bak, f))) file.copy(file.path(out_dir, f), bak)
  writeLines(paste(old, collapse = "\t"), file.path(bak, "STATUS"))
  paths <- list(combined_protein_path = file.path(inp, "combined_protein.csv"), psm_dir = psm_path,
                msstats_path = NULL, combined_peptide_path = file.path(inp, "combined_peptide.tsv"),
                contaminant_list_path = NULL, out_dir = out_dir)
  out <- tryCatch(run_pl_interactome(spec, paths, options = list(reuse_methods = methods)),
                  error = function(e) e)
  if (inherits(out, "error")) { status("FAILED", paste("reconsensus:", conditionMessage(out))); quit(save = "no", status = 1) }
  note <- if (grepl("; ", old[3])) sub("^[^;]*; ", "", old[3]) else ""
  status("DONE", sprintf("%d proteins tested, %d methods, %d DEPs (%d high-confidence); left-join consensus%s",
                         nrow(out$combined), length(out$results), nrow(out$deps),
                         sum(out$deps$Confidence == "High", na.rm = TRUE),
                         if (nzchar(note)) paste0("; ", note) else ""))
  quit(save = "no")
}

if (file.exists(file.path(out_dir, "STATUS")) &&
    startsWith(readLines(file.path(out_dir, "STATUS"))[1], "DONE")) {
  message("already done: ", out_dir); quit(save = "no")
}

# MSstats input for just this comparison's samples, from the per-sample split
msstats_tmp <- file.path(Sys.getenv("TMPDIR", tempdir()), paste0(row$name, "_msstats.csv"))
ms_files <- file.path(inp, "msstats", paste0(c(g1, g2), ".csv"))
if (!all(file.exists(ms_files))) message("no MSstats rows for: ", paste(basename(ms_files[!file.exists(ms_files)]), collapse = ", "))
ms <- data.table::rbindlist(lapply(ms_files[file.exists(ms_files)], data.table::fread))
data.table::fwrite(ms, msstats_tmp)
rm(ms); invisible(gc())

paths <- list(
  combined_protein_path = file.path(inp, "combined_protein.csv"),
  psm_dir               = psm_path,
  msstats_path          = msstats_tmp,
  combined_peptide_path = file.path(inp, "combined_peptide.tsv"),
  contaminant_list_path = NULL,
  out_dir               = out_dir
)

status("RUNNING", sprintf("%d bait vs %d control samples", length(g1), length(g2)))
note <- ""
out <- tryCatch(run_pl_interactome(spec, paths), error = function(e) e)
if (inherits(out, "error")) {
  # MSstats is the most fragile method (e.g. too few features); retry without it
  note <- paste0("MSstats skipped (", conditionMessage(out), ")")
  message("first attempt failed: ", conditionMessage(out), " -- retrying without MSstats")
  paths$msstats_path <- NULL
  out <- tryCatch(run_pl_interactome(spec, paths), error = function(e) e)
}
unlink(msstats_tmp)
if (inherits(out, "error")) {
  status("FAILED", conditionMessage(out)); quit(save = "no", status = 1)
}
n_high <- sum(out$deps$Confidence == "High", na.rm = TRUE)
status("DONE", sprintf("%d proteins tested, %d methods, %d DEPs (%d high-confidence)%s",
                       nrow(out$combined), length(out$results), nrow(out$deps), n_high,
                       if (nzchar(note)) paste0("; ", note) else ""))
