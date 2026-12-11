#!/usr/bin/env Rscript
# ProxLabToolkit (6 intensity methods + count branch, fused) on the FragPipe output in Results/WT1Proximity/PreProcessed.
#  1-5   each WT1 construct vs the induced Mock control (Mock_Ind_1-3)
#  6-10  direct comparisons between constructs (isoform, variants vs WT(-KTS), variant vs variant, induction)
# Usage: Rscript run_wt1_vs_mock.R <comparison number 1-10> [impute rule: partial_mnar (default) | mixed]
# Output: Results/WT1Proximity/ProxLabToolkit/<rule>/<comparison>/ (toolkit tables + STATUS)
.hpa_code <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); if (length(f)) normalizePath(file.path(dirname(f[1]), "../..")) else Sys.getenv("HPA_CODE", getwd()) })  # repository root (code)
args <- commandArgs(trailingOnly = TRUE)
i <- as.integer(args[1])
rule <- if (length(args) >= 2) args[2] else "partial_mnar"
B <- Sys.getenv("HPA_ROOT", .hpa_code)
PP <- file.path(B, "Results/WT1Proximity/PreProcessed")
for (f in list.files(file.path(.hpa_code, "ProxLabToolkit/R"), pattern = "\\.R$", full.names = TRUE)) source(f)

comps <- list(
  c("NegKTSwt_vs_Mock",       "NegKTSwt_Ind",        "Mock_Ind"),
  c("PostKTSwt_vs_Mock",      "PostKTSwt_Ind",       "Mock_Ind"),
  c("R467W_vs_Mock",          "negtKTSwt_R467W_Ind", "Mock_Ind"),
  c("V167D_vs_Mock",          "negtKTSwt_V167D_Ind", "Mock_Ind"),
  c("NegKTSwt_noInd_vs_Mock", "NegKTSwt_no_Ind",     "Mock_Ind"),
  c("PostKTSwt_vs_NegKTSwt",  "PostKTSwt_Ind",       "NegKTSwt_Ind"),
  c("R467W_vs_NegKTSwt",      "negtKTSwt_R467W_Ind", "NegKTSwt_Ind"),
  c("V167D_vs_NegKTSwt",      "negtKTSwt_V167D_Ind", "NegKTSwt_Ind"),
  c("R467W_vs_V167D",         "negtKTSwt_R467W_Ind", "negtKTSwt_V167D_Ind"),
  c("NegKTSwt_vs_noInd",      "NegKTSwt_Ind",        "NegKTSwt_no_Ind")
)
cmp <- comps[[i]]
spec <- comparison_spec(name = cmp[1], group1_name = cmp[2], group1_cols = paste0(cmp[2], "_", 1:3),
                        group2_name = cmp[3], group2_cols = paste0(cmp[3], "_", 1:3), max_na = 3)
out_dir <- file.path(B, "Results/WT1Proximity/ProxLabToolkit", rule, cmp[1])
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
status <- function(state, msg) {
  writeLines(paste(state, format(Sys.time(), "%F %T"), msg, sep = "\t"), file.path(out_dir, "STATUS"))
  message(state, ": ", msg)
}
paths <- list(combined_protein_path = file.path(PP, "combined_protein.csv"), psm_dir = PP,
              msstats_path = file.path(PP, "msstats.csv"), combined_peptide_path = file.path(PP, "combined_peptide.tsv"),
              contaminant_list_path = NULL, out_dir = out_dir)
status("RUNNING", paste(cmp[2], "vs", cmp[3], "; rule", rule))
out <- tryCatch(run_pl_interactome(spec, paths, options = list(impute_rule = rule)), error = function(e) e)
note <- ""
if (inherits(out, "error")) {
  note <- paste0("; MSstats skipped (", conditionMessage(out), ")")
  paths$msstats_path <- NULL
  out <- tryCatch(run_pl_interactome(spec, paths, options = list(impute_rule = rule)), error = function(e) e)
}
if (inherits(out, "error")) { status("FAILED", conditionMessage(out)); quit(save = "no", status = 1) }
w <- out$fused[out$fused$Gene == "WT1", , drop = FALSE]
status("DONE", sprintf("%d proteins tested, %d methods, %d DEPs (%d high-confidence); rule %s; WT1 max_logFC %s, adjP %s%s",
                       nrow(out$combined), length(out$results), nrow(out$deps),
                       sum(out$deps$Confidence == "High", na.rm = TRUE), rule,
                       if (nrow(w)) signif(w$max_logFC[1], 3) else "NA",
                       if (nrow(w) && "FinaladjP_FisherCorrected" %in% names(w)) signif(w$FinaladjP_FisherCorrected[1], 3) else "NA",
                       note))
