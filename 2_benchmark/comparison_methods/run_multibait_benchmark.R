#!/usr/bin/env Rscript
# Multi-bait AP-MS scoring tools on the benchmark comparisons, one project (toolkit inputs folder) at a time:
#   CompPASS (WD-score) and HGScore   -- Bioconductor SMAD (Sowa et al. 2009; Guruharsha et al. 2011)
#   SFINX                             -- CRAN sfinx (Titeca et al. 2016), default parameters
# These methods score a bait against the other baits of a dataset, so each project's matrix holds every
# bait of that project (one pseudo-bait per distinct set of bait runs) plus the pooled control runs as one
# 'CTRL' bait. Spectral counts ('<sample> Spectral Count') per gene (summed over protein groups).
# Null comparisons: the pseudo-bait runs are added as bait 'PSEUDO' and the remaining controls form 'CTRL'
# (with the project's real baits kept). HGScore scores protein pairs co-occurring in runs, so a bait is queried by
# its bait protein (bait gene ~ prey); like SFINX it needs the bait protein, so neither is run on nulls.
# Output: Results/Benchmark/{CompPASS,HGScore,SFINX}/{real,null}/<key>.tsv  (prey, score)
# Usage: Rscript run_multibait_benchmark.R <task_index> <task_count> [real|all]   (projects split over tasks;
#        all = all.tsv, every bait of a project QC-passed or not; no nulls)
.hpa_code <- local({ f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); if (length(f)) normalizePath(file.path(dirname(f[1]), "../..")) else Sys.getenv("HPA_CODE", getwd()) })  # repository root (code)
suppressMessages({library(SMAD); library(sfinx); library(data.table)})
B <- Sys.getenv("HPA_ROOT", .hpa_code)
BM <- file.path(B, "Results/Benchmark")
args <- commandArgs(trailingOnly = TRUE)
task <- if (length(args)) as.integer(args[1]) else 0L
ntask <- if (length(args) > 1) as.integer(args[2]) else 1L
kind <- if (length(args) > 2) args[3] else "real"
safe <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", x)
for (m in c("CompPASS", "HGScore", "SFINX")) for (k in c(kind, "null")) dir.create(file.path(BM, m, k), FALSE, TRUE)

real <- fread(file.path(BM, paste0(kind, ".tsv")))
null <- fread(file.path(BM, "null.tsv"))
projects <- sort(unique(real$inputs_dir))
projects <- projects[seq_along(projects) %% ntask == task]

spc_long <- function(cp, groups) {
  # groups: named list bait_id -> runs ; returns SMAD input table
  rows <- rbindlist(lapply(names(groups), function(b) {
    rbindlist(lapply(groups[[b]], function(s) {
      v <- cp[[paste0(s, " Spectral Count")]]
      data.table(idRun = paste(b, s, sep = "::"), idBait = b, idPrey = cp$gene, countPrey = v, lenPrey = cp$len)
    }))
  }))
  rows <- rows[countPrey > 0, .(countPrey = sum(countPrey), lenPrey = max(lenPrey)), by = .(idRun, idBait, idPrey)]
  as.data.frame(rows)
}

score_smad <- function(dat, bait_ids, bait_genes = NULL) {
  out <- list()
  cp_res <- tryCatch(as.data.table(CompPASS(dat)), error = function(e) { message("CompPASS: ", conditionMessage(e)); NULL })
  hg_res <- if (!is.null(bait_genes))
    tryCatch(as.data.table(HG(dat)), error = function(e) { message("HG: ", conditionMessage(e)); NULL }) else NULL
  for (b in bait_ids) {
    g <- if (!is.null(bait_genes)) bait_genes[[b]] else NA
    out[[b]] <- list(
      CompPASS = if (!is.null(cp_res)) cp_res[idBait == b, .(prey = idPrey, score = scoreWD)] else NULL,
      HGScore = if (!is.null(hg_res) && !is.na(g)) rbind(hg_res[InteractorA == g, .(prey = InteractorB, score = HG)],
                                                         hg_res[InteractorB == g, .(prey = InteractorA, score = HG)])
                else NULL)
  }
  out
}

for (inp in projects) {
  t0 <- Sys.time()
  cpr <- fread(file.path(inp, "combined_protein.csv"), showProgress = FALSE)
  cpr[, gene := ifelse(is.na(Gene) | Gene == "", `Protein ID`, Gene)]
  cpr[, len := ifelse(is.na(`Protein Length`), 500L, as.integer(`Protein Length`))]
  rr <- real[inputs_dir == inp]
  # distinct bait-run sets -> pseudo-bait ids
  rr[, runs := sapply(strsplit(group1_cols, ","), function(x) paste(sort(x), collapse = ","))]
  ids <- unique(rr$runs)
  rr[, bait_id := paste0("B", match(runs, ids))]
  bait_runs <- setNames(lapply(ids, function(x) strsplit(x, ",")[[1]]), paste0("B", seq_along(ids)))
  ctrl_runs <- setdiff(unique(unlist(strsplit(rr$group2_cols, ","))), unlist(bait_runs))
  have <- function(r) r[paste0(r, " Spectral Count") %in% names(cpr)]
  bait_runs <- lapply(bait_runs, have)
  ctrl_runs <- have(ctrl_runs)
  if (!length(ctrl_runs)) { message(inp, ": no control runs found, skipped"); next }

  # --- real comparisons: CompPASS + HG
  todo <- rr[!file.exists(file.path(BM, "CompPASS", kind, paste0(safe(comparison_id), ".tsv")))]
  if (nrow(todo)) {
    dat <- spc_long(cpr, c(bait_runs, list(CTRL = ctrl_runs)))
    bg <- setNames(as.list(todo$bait_gene), todo$bait_id)
    res <- score_smad(dat, unique(todo$bait_id), bg[unique(todo$bait_id)])
    for (i in seq_len(nrow(todo))) {
      r <- res[[todo$bait_id[i]]]
      for (m in c("CompPASS", "HGScore")) if (!is.null(r[[m]]))
        fwrite(r[[m]], file.path(BM, m, kind, paste0(safe(todo$comparison_id[i]), ".tsv")), sep = "\t")
    }
  }
  # --- real comparisons: SFINX (bait proteins identify their own runs)
  todo <- rr[!file.exists(file.path(BM, "SFINX", kind, paste0(safe(comparison_id), ".tsv")))]
  if (nrow(todo)) {
    runs_all <- unique(c(unlist(bait_runs), ctrl_runs))
    mat <- cpr[, c("gene", paste0(runs_all, " Spectral Count")), with = FALSE]
    mat <- mat[, lapply(.SD, function(x) sum(x, na.rm = TRUE)), by = gene]
    m <- as.matrix(mat[, -1]); rownames(m) <- mat$gene; colnames(m) <- runs_all
    m[is.na(m)] <- 0
    baits <- intersect(unique(todo$bait_gene), rownames(m))
    sf <- if (length(baits)) tryCatch(sfinx(m, baits)[[1]], error = function(e) { message("sfinx: ", conditionMessage(e)); NULL }) else NULL
    for (i in seq_len(nrow(todo))) {
      g <- todo$bait_gene[i]
      o <- if (!is.null(sf)) as.data.table(sf)[Baits == g, .(prey = Preys, score = -log10(pmax(pValues, 1e-300)))]
           else data.table(prey = character(), score = numeric())
      fwrite(o, file.path(BM, "SFINX", kind, paste0(safe(todo$comparison_id[i]), ".tsv")), sep = "\t")
    }
  }
  # --- null comparisons of this project: CompPASS + HG with a PSEUDO bait
  nn <- if (kind == "real") null[inputs_dir == inp] else null[0]
  for (i in seq_len(nrow(nn))) {
    key <- paste0(nn$dataset[i], "|", nn$name[i])
    if (file.exists(file.path(BM, "CompPASS", "null", paste0(safe(key), ".tsv")))) next
    g1 <- have(strsplit(nn$group1_cols[i], ",")[[1]]); g2 <- have(strsplit(nn$group2_cols[i], ",")[[1]])
    dat <- spc_long(cpr, c(bait_runs, list(PSEUDO = g1, CTRL = g2)))
    r <- score_smad(dat, "PSEUDO")[["PSEUDO"]]
    for (m in c("CompPASS", "HGScore")) if (!is.null(r[[m]]))
      fwrite(r[[m]], file.path(BM, m, "null", paste0(safe(key), ".tsv")), sep = "\t")
  }
  message(sprintf("%s: %d real, %d null, %.1f min", basename(dirname(inp)), nrow(rr), nrow(nn),
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
