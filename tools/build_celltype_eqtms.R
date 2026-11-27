#!/usr/bin/env Rscript
# Within-cell-type eQTM pairs for blood (BLUEPRINT monocytes, neutrophils, naive CD4 T cells; Chen et al. 2016),
# one row per CpG x gene pair, for cpg_gene_pairs(celltype = TRUE).
#
# PI ruling of 25 Nov 2026: BLUEPRINT moves from yardstick to source. This is the first step, an opt-in reported
# layer: the columns say in how many purified adult cell types the pair is a significant cis eQTM and with which
# sign. Nothing here votes; best_direction, rungs and accuracies are unchanged.
#
# Input : tools/out/blueprint_eqtm_pooled.csv.gz  (tools/build_blueprint_yardstick.py; one row per cell type and
#         pair: kept at BH 5% under either of the two pre-specified adjustments, sign from the smaller p)
# Output: inst/extdata/celltype_eqtms_blood.csv.gz (cpg_id, target_gene, celltype_n, celltype_direction,
#         celltype_cells, celltype_conflict) and tools/reports/build_celltype_eqtms.md
#
# Usage: Rscript tools/build_celltype_eqtms.R [--in tools/out/blueprint_eqtm_pooled.csv.gz] [--out inst/extdata]

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default) { i <- match(flag, args); if (is.na(i) || i == length(args)) default else args[i + 1L] }
f_in  <- get_arg("--in", "tools/out/blueprint_eqtm_pooled.csv.gz")
d_out <- get_arg("--out", "inst/extdata")
d_rep <- get_arg("--report-dir", "tools/reports")
stopifnot(file.exists(f_in))
rd <- function(f) { tmp <- tempfile(fileext = ".csv"); on.exit(unlink(tmp)); con <- gzfile(f, "rb"); out <- file(tmp, "wb")
  while (length(ch <- readBin(con, "raw", 8L * 1024L * 1024L))) writeBin(ch, out); close(con); close(out); fread(tmp, showProgress = FALSE) }
K <- rd(f_in)
stopifnot(all(c("cell", "cpg_id", "target_gene", "direction") %in% names(K)), all(K$direction %in% c(-1L, 1L)))
K[, target_gene := toupper(trimws(as.character(target_gene)))]
lab <- c(mono = "monocytes", neut = "neutrophils", tcel = "T_cells")
stopifnot(all(K$cell %in% names(lab)), !anyDuplicated(K[, .(cell, cpg_id, target_gene)]))
K[, cell_label := lab[cell]]
setorder(K, cpg_id, target_gene, cell_label)
U <- K[, { cf <- uniqueN(direction) > 1L
           .(celltype_n = .N, celltype_direction = if (cf) NA_integer_ else as.integer(direction[1L]),
             celltype_cells = paste(cell_label, collapse = "|"), celltype_conflict = cf) }, by = .(cpg_id, target_gene)]
setorder(U, cpg_id, target_gene)
dir.create(d_out, recursive = TRUE, showWarnings = FALSE)
f_out <- file.path(d_out, "celltype_eqtms_blood.csv.gz")
con <- gzfile(f_out, "wb"); write.csv(U, con, row.names = FALSE, quote = FALSE); close(con)
L <- c("# Within-cell-type eQTM pairs for blood (BLUEPRINT)", "", sprintf("Run %s.", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
       sprintf("Input rows (cell type x pair): %s. Distinct pairs: %s; CpGs %s; genes %s.", format(nrow(K), big.mark = ","), format(nrow(U), big.mark = ","),
               format(uniqueN(U$cpg_id), big.mark = ","), format(uniqueN(U$target_gene), big.mark = ",")), "",
       "| cell types holding the pair | pairs | sign conflicts | negative among the rest |", "|---|---|---|---|",
       U[, sprintf("| %d | %s | %s | %.3f |", celltype_n[1L], format(.N, big.mark = ","), format(sum(celltype_conflict), big.mark = ","), mean(celltype_direction[!celltype_conflict] == -1L)), by = celltype_n][order(celltype_n)]$V1,
       "", "| cell type | pairs |", "|---|---|", K[, sprintf("| %s | %s |", cell_label[1L], format(.N, big.mark = ",")), by = cell_label]$V1, "",
       sprintf("Written: %s (%s bytes).", f_out, format(file.size(f_out), big.mark = ",")))
dir.create(d_rep, recursive = TRUE, showWarnings = FALSE)
writeLines(L, file.path(d_rep, "build_celltype_eqtms.md")); cat(L, sep = "\n")
