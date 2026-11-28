#!/usr/bin/env Rscript
# Two adult-blood eQTM sources prepared for the measured layer (PI rulings of 25 and 28 Nov 2026). Nothing in
# the package is changed here: the script writes one add file that tools/build_bios_blueprint_extdata.R folds in.
#
#   BIOS whole blood   Li et al. 2021 (bioRxiv, doi:10.1101/2021.12.17.473125), Supplementary Table 2: significant
#                      cis eQTMs (FDR < 0.05) meta-analysed over six Dutch cohorts of the BIOS consortium (CODAM,
#                      LLS x2, Rotterdam Study, LifeLines, NTR; 2,905 people; 450K, RNA-seq). One cohort name,
#                      BIOS_2021_blood, one donor group: the six cohorts were analysed as one meta-analysis and
#                      the table gives one Z per pair. Sign = sign of the meta-analysis Z. Source bios_li2021.
#   BLUEPRINT          Chen et al. 2016 (Cell, doi:10.1016/j.cell.2016.10.026): purified monocytes (192 donors),
#                      neutrophils (193) and naive CD4 T cells (127), the pairs of tools/build_blueprint_yardstick.py
#                      (pooled union of two adjustments, one FDR pass per cell type). One cohort per cell type
#                      (BLUEPRINT_monocytes, BLUEPRINT_neutrophils, BLUEPRINT_Tcells), one donor group. A pair's
#                      sign is the majority of its cell types; a tie is dropped. Source blueprint_chen2016.
#
# Evidence bar (sign agreement >= 0.85 with the pairs the package already measures): BIOS 0.964 against measured
# blood (n = 5,456); BLUEPRINT 0.971 / 0.948 / 0.974 by cell type (tools/reports/build_blueprint_yardstick.md)
# and 0.949 to 0.975 leave-one-cell-type-out.
#
# Genes: BIOS gives Ensembl identifiers; they are placed with the same gene table the BLUEPRINT scan used (one
# TSS per gene, build 37). A pair is kept when CpG and TSS are on one chromosome within the window;
# tss_dist = TSS - CpG, as in the measured table. BIOS CpG positions are the table's own (build 37).
#
# Usage (package root):
#   Rscript tools/ingest_bios_blueprint_measured.R --bios <bios_li2021_s2.csv.gz> --genes <ref_gene_grch37.tsv.gz>
#     [--blueprint tools/out/blueprint_eqtm_pooled.csv.gz] [--out tools/out] [--window 250000]
# Writes tools/out/measured_eqtms_add_bios_blueprint.csv.gz and tools/reports/ingest_bios_blueprint_measured.md.

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) { i <- match(flag, args); if (is.na(i) || i == length(args)) return(default); args[i + 1L] }
bios_f <- path.expand(get_arg("--bios", "~/Library/CloudStorage/Dropbox/Claude_handoff/lead_bios_eqtm/bios_li2021_s2.csv.gz"))
gene_f <- path.expand(get_arg("--genes", "~/Downloads/leads_nov/blueprint/ref_gene_grch37.tsv.gz"))
bp_f   <- path.expand(get_arg("--blueprint", "tools/out/blueprint_eqtm_pooled.csv.gz"))
out_d  <- get_arg("--out", "tools/out"); window <- as.numeric(get_arg("--window", "250000"))
stopifnot(file.exists("DESCRIPTION"), grepl("^Package: cpgdirection", readLines("DESCRIPTION", 1)), file.exists(bios_f), file.exists(gene_f), file.exists(bp_f))
big <- function(x) format(x, big.mark = ",")
md <- function(d) { d <- as.data.frame(d); c(paste0("| ", paste(names(d), collapse = " | "), " |"),
  paste0("|", paste(rep("---", ncol(d)), collapse = "|"), "|"), apply(d, 1, function(x) paste0("| ", paste(trimws(x), collapse = " | "), " |"))) }
G <- unique(fread(cmd = sprintf("gunzip -c %s", shQuote(gene_f))), by = "ensgene")
stopifnot(all(c("ensgene", "display", "chr", "tss", "strand") %in% names(G)))
G[, `:=`(target_gene = toupper(trimws(display)), gchr = paste0("chr", sub("^chr", "", as.character(chr))))]

# ---- BIOS ----------------------------------------------------------------------------------------
B <- fread(cmd = sprintf("gunzip -c %s", shQuote(bios_f)))
need <- c("Methylation probe", "Methylation probe chr", "Methylation Probe position", "Gene", "Z-scores", "FDR")
stopifnot(all(need %in% names(B)))
B <- B[, .(cpg_id = as.character(`Methylation probe`), chr = paste0("chr", `Methylation probe chr`), pos = as.numeric(`Methylation Probe position`),
           ensgene = sub("\\..*$", "", as.character(Gene)), z = as.numeric(`Z-scores`), fdr = as.numeric(FDR))]
n_raw <- nrow(B); stopifnot(all(B$fdr < 0.05), all(is.finite(B$z)), all(B$z != 0))
B <- merge(B, G[, .(ensgene, target_gene, gchr, tss = as.numeric(tss))], by = "ensgene", all.x = TRUE)
n_nogene <- sum(is.na(B$target_gene) | !nzchar(B$target_gene)); B <- B[!is.na(target_gene) & nzchar(target_gene)]
n_otherchr <- sum(B$chr != B$gchr); B <- B[chr == gchr]; B[, tss_dist := as.integer(round(tss - pos))]
n_beyond <- sum(abs(B$tss_dist) > window); B <- B[abs(tss_dist) <= window]
B <- B[order(-abs(z))]; n_dup <- sum(duplicated(B[, .(cpg_id, target_gene)])); B <- unique(B, by = c("cpg_id", "target_gene"))
bios <- B[, .(cpg_id, target_gene, tissue = "blood", direction = as.integer(sign(z)), tss_dist, n_cohorts = 1L, cohort_agreement = 1,
              cohorts = "BIOS_2021_blood", source = "bios_li2021")]

# ---- BLUEPRINT -------------------------------------------------------------------------------------
P <- fread(cmd = sprintf("gunzip -c %s", shQuote(bp_f)))
stopifnot(all(c("cell", "cpg_id", "target_gene", "ensembl_id", "direction", "tss_dist") %in% names(P)), all(P$cell %in% c("mono", "neut", "tcel")))
coh <- c(mono = "BLUEPRINT_monocytes", neut = "BLUEPRINT_neutrophils", tcel = "BLUEPRINT_Tcells")
P[, `:=`(target_gene = toupper(trimws(target_gene)), cohort = unname(coh[cell]), d = sign(as.numeric(direction)))]
# the scan's distance is CpG - TSS in the gene's reading direction; the measured table keeps TSS - CpG on the genome
P <- merge(P, G[, .(ensembl_id = ensgene, strand = as.numeric(strand))], by = "ensembl_id", all.x = TRUE); stopifnot(!anyNA(P$strand))
P[, td := as.integer(-as.numeric(tss_dist) * fifelse(strand >= 0, 1, -1))]
stopifnot(all(abs(P$td) <= window), !anyDuplicated(P[, .(cell, cpg_id, target_gene)]))
bp <- P[, .(plus = sum(d > 0), minus = sum(d < 0), tss_dist = td[1], cohorts = paste(coh[coh %in% cohort], collapse = "|")), by = .(cpg_id, target_gene)]
n_bp_tie <- sum(bp$plus == bp$minus); bp <- bp[plus != minus]
bp <- bp[, .(cpg_id, target_gene, tissue = "blood", direction = as.integer(sign(plus - minus)), tss_dist, n_cohorts = as.integer(plus + minus),
             cohort_agreement = round(pmax(plus, minus) / (plus + minus), 3), cohorts, source = "blueprint_chen2016")]

add <- rbind(bios, bp); setorder(add, source, cpg_id, target_gene)
stopifnot(!anyDuplicated(add[, .(source, cpg_id, target_gene)]), all(add$direction %in% c(-1L, 1L)))
dir.create(out_d, showWarnings = FALSE, recursive = TRUE); out_f <- file.path(out_d, "measured_eqtms_add_bios_blueprint.csv.gz"); fwrite(add, out_f, compress = "gzip")

# ---- report: agreement with what the package already measures --------------------------------------
E <- fread("inst/extdata/measured_eqtms.csv.gz"); E[, target_gene := toupper(trimws(target_gene))]
ci <- function(k, n) if (n) { p <- k / n; s <- sqrt(p * (1 - p) / n); sprintf("%.3f [%.3f, %.3f] (n = %s)", p, p - 1.96 * s, p + 1.96 * s, big(n)) } else "no shared pairs"
agree <- function(a, e) { m <- merge(a[, .(cpg_id, target_gene, d = direction)], e[, .(cpg_id, target_gene, o = direction)], by = c("cpg_id", "target_gene")); ci(sum(m$d == m$o), nrow(m)) }
any_t <- E[, .(direction = { s <- sum(direction); if (s == 0) NA_integer_ else as.integer(sign(s)) }), by = .(cpg_id, target_gene)][!is.na(direction)]
tab <- rbindlist(lapply(split(add, by = "source"), function(a) data.table(source = a$source[1], pairs = big(nrow(a)), CpGs = big(uniqueN(a$cpg_id)), genes = big(uniqueN(a$target_gene)),
  negative = sprintf("%.3f", mean(a$direction < 0)), within_10kb = big(sum(abs(a$tss_dist) <= 1e4)), median_abs_dist = big(as.integer(median(abs(a$tss_dist)))),
  vs_measured_blood = agree(a, E[tissue == "blood"]), vs_any_measured = agree(a, any_t), new_to_blood = big(nrow(a) - nrow(merge(a, E[tissue == "blood", .(cpg_id, target_gene)], by = c("cpg_id", "target_gene")))))))
x <- merge(bios[, .(cpg_id, target_gene, a = direction, ta = tss_dist)], bp[, .(cpg_id, target_gene, b = direction, tb = tss_dist)], by = c("cpg_id", "target_gene"))
ee <- merge(bios[, .(cpg_id, target_gene, ta = tss_dist)], E[tissue == "blood" & !is.na(tss_dist), .(cpg_id, target_gene, te = tss_dist)], by = c("cpg_id", "target_gene"))
rep <- c("# BIOS whole blood and BLUEPRINT purified cells prepared for the measured layer", "",
  sprintf("Run %s. Nothing in the package is changed. Window %s bp; tss_dist = TSS - CpG. Add file: `%s` (%s rows).", format(Sys.time(), "%Y-%m-%d %H:%M"), big(window), out_f, big(nrow(add))), "",
  md(tab), "",
  sprintf("- BIOS rows read: %s. Gene not in the gene table: %s. CpG and TSS on different chromosomes: %s. Beyond the window: %s. Second Ensembl gene of the same name for a CpG (weaker Z dropped): %s.",
          big(n_raw), big(n_nogene), big(n_otherchr), big(n_beyond), big(n_dup)),
  sprintf("- BLUEPRINT: %s cell-type rows, %s pairs; %s dropped as ties between cell types; held by one / two / three cell types: %s.", big(nrow(P)), big(nrow(bp) + n_bp_tie), big(n_bp_tie),
          paste(big(as.integer(table(factor(bp$n_cohorts, 1:3)))), collapse = " / ")),
  sprintf("- BIOS against BLUEPRINT on shared pairs: %s. Their tss_dist differs by more than 1 kb on %s of %s shared pairs.", ci(sum(x$a == x$b), nrow(x)), big(sum(abs(x$ta - x$tb) > 1000)), big(nrow(x))),
  sprintf("- BIOS tss_dist against the measured table's on shared blood pairs: within 1 kb on %s of %s.", big(sum(abs(ee$ta - ee$te) <= 1000)), big(nrow(ee))), "")
dir.create("tools/reports", showWarnings = FALSE); writeLines(rep, "tools/reports/ingest_bios_blueprint_measured.md"); cat(paste(rep, collapse = "\n"), "\n")
