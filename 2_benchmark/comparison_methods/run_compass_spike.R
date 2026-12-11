#!/usr/bin/env Rscript
# CompPASS (WD-score, SMAD) on the spike-in comparisons (Results/Benchmark/spike.tsv), set up as for the null splits
# in run_multibait_benchmark.R: the project's real baits, the pseudo-bait runs as 'PSEUDO' and the pseudo-control
# runs as 'CTRL', with spectral counts read from the spiked combined_protein.csv.
# Output: Results/Benchmark/CompPASS/spike/<dataset>_<name>.tsv
# Usage: Rscript run_compass_spike.R <task_index> <task_count>
.hpa_code <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); if (length(f)) normalizePath(file.path(dirname(f[1]), "../..")) else Sys.getenv("HPA_CODE", getwd()) })  # repository root (code)
suppressMessages({library(SMAD); library(data.table)})
B <- Sys.getenv("HPA_ROOT", .hpa_code)
BM <- file.path(B, "Results/Benchmark")
args <- commandArgs(trailingOnly = TRUE)
task <- if (length(args)) as.integer(args[1]) else 0L
ntask <- if (length(args) > 1) as.integer(args[2]) else 1L
safe <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", x)
dir.create(file.path(BM, "CompPASS", "spike"), FALSE, TRUE)
real <- fread(file.path(BM, "real.tsv"))
null <- fread(file.path(BM, "null.tsv"))
spike <- fread(file.path(BM, "spike.tsv"))
spike <- spike[seq_len(nrow(spike)) %% ntask == task]

spc_long <- function(cp, groups) {
  rows <- rbindlist(lapply(names(groups), function(b) {
    rbindlist(lapply(groups[[b]], function(s) {
      data.table(idRun = paste(b, s, sep = "::"), idBait = b, idPrey = cp$gene,
                 countPrey = cp[[paste0(s, " Spectral Count")]], lenPrey = cp$len)
    }))
  }))
  as.data.frame(rows[countPrey > 0, .(countPrey = sum(countPrey), lenPrey = max(lenPrey)),
                     by = .(idRun, idBait, idPrey)])
}

for (i in seq_len(nrow(spike))) {
  s <- spike[i]
  key <- paste0(s$dataset, "|", s$name)
  fn <- file.path(BM, "CompPASS", "spike", paste0(safe(key), ".tsv"))
  if (file.exists(fn)) next
  orig <- null[dataset == s$dataset & name == s$source_null, inputs_dir]
  cpr <- fread(file.path(s$inputs_dir, "combined_protein.csv"), showProgress = FALSE)
  cpr[, gene := ifelse(is.na(Gene) | Gene == "", `Protein ID`, Gene)]
  cpr[, len := ifelse(is.na(`Protein Length`), 500L, as.integer(`Protein Length`))]
  have <- function(r) r[paste0(r, " Spectral Count") %in% names(cpr)]
  rr <- real[inputs_dir == orig]
  ids <- unique(sapply(strsplit(rr$group1_cols, ","), function(x) paste(sort(x), collapse = ",")))
  bait_runs <- setNames(lapply(ids, function(x) have(strsplit(x, ",")[[1]])), paste0("B", seq_along(ids)))
  bait_runs <- bait_runs[lengths(bait_runs) > 0]
  g1 <- have(strsplit(s$group1_cols, ",")[[1]]); g2 <- have(strsplit(s$group2_cols, ",")[[1]])
  dat <- spc_long(cpr, c(bait_runs, list(PSEUDO = g1, CTRL = g2)))
  res <- tryCatch(as.data.table(CompPASS(dat)), error = function(e) { message(key, ": ", conditionMessage(e)); NULL })
  if (!is.null(res)) fwrite(res[idBait == "PSEUDO", .(prey = idPrey, score = scoreWD)], fn, sep = "\t")
  message(key)
}
