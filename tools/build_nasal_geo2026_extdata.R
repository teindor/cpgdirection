#!/usr/bin/env Rscript
# Fold two nasal-epithelium sources into the bundled measured layer (PI rulings of 2 Dec 2026). Their cis eQTMs
# were rebuilt from the public GEO matrices by tools/nasal_eqtm_cis.py (the recipe of the BLUEPRINT build: 250 kb,
# residual correlation with and without five components of each data type, one Benjamini-Hochberg pass at 5%);
# tools/build_nasal_geo_add_file.py keeps the pairs that survive the component adjustment, with the sign of the
# adjusted correlation. Each cleared the evidence bar (sign agreement >= 0.85 with the pairs the package already
# measures in nasal epithelium: CAAPA 0.947 on 2,686 shared pairs, URECA 0.946 on 1,790).
#
#   inst/extdata/measured_eqtms.csv.gz  + CAAPA (Szczesny 2024; GSE250513 + GSE240567, n = 308)            nasal_epithelium  CAAPA_nasal  caapa_nasal_geo
#                                       + URECA (Morin 2023, Altman 2021; GSE217337 + GSE145505, n = 257)  nasal_epithelium  URECA_nasal  ureca_nasal_geo
#
# Cohort rule as in tools/build_bios_blueprint_extdata.R: one vote per cohort per pair, sign by majority, ties
# dropped; n_cohorts / cohort_agreement / cohorts recomputed. CAAPA and URECA are one cohort and one donor group
# each, independent of each other and of EVA-PR, so two of the three agreeing make a nasal pair "replicated".
# A pair already in the table keeps its `source` and `tss_dist`.
#
# Usage (package root):
#   Rscript tools/build_nasal_geo2026_extdata.R [--add tools/out/measured_eqtms_add_nasal_geo2026.csv.gz]
# Writes inst/extdata/measured_eqtms.csv.gz and tools/reports/build_nasal_geo2026_extdata.md.

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) { i <- match(flag, args); if (is.na(i) || i == length(args)) return(default); args[i + 1L] }
add_f <- get_arg("--add", "tools/out/measured_eqtms_add_nasal_geo2026.csv.gz")
stopifnot(file.exists("DESCRIPTION"), grepl("^Package: cpgdirection", readLines("DESCRIPTION", 1)), file.exists(add_f))
big <- function(x) format(x, big.mark = ",")
md <- function(d) { d <- as.data.frame(d); c(paste0("| ", paste(names(d), collapse = " | "), " |"),
  paste0("|", paste(rep("---", ncol(d)), collapse = "|"), "|"), apply(d, 1, function(x) paste0("| ", paste(trimws(x), collapse = " | "), " |"))) }
new_src <- c(caapa_nasal_geo = "nasal_epithelium", ureca_nasal_geo = "nasal_epithelium")

E0 <- fread("inst/extdata/measured_eqtms.csv.gz")
cols <- names(E0)
if (any(E0$source %in% names(new_src)) || any(grepl("CAAPA_nasal|URECA_nasal", E0$cohorts)))
  stop("the measured table already holds these sources; restore the previous table before rebuilding")
E <- copy(E0); E[, target_gene := toupper(trimws(target_gene))]
stopifnot(!anyDuplicated(E[, .(cpg_id, target_gene, tissue)]))
K <- fread(add_f); K[, target_gene := toupper(trimws(target_gene))]
setorder(K, source, cpg_id, target_gene)
stopifnot(all(K$source %in% names(new_src)), all(K$tissue == new_src[K$source]), all(K$direction %in% c(-1L, 1L)), all(K$n_cohorts == 1L), all(K$cohort_agreement == 1), all(K$cohorts %in% c("CAAPA_nasal", "URECA_nasal")),
          all(abs(K$tss_dist) <= 250000), !anyDuplicated(K[, .(source, cpg_id, target_gene)]))
votes <- function(D, existing) {
  D <- copy(D)
  D[, n := as.integer(n_cohorts)]
  D[, k := as.integer(round(n * cohort_agreement))]
  D[, `:=`(plus = fifelse(direction > 0, k, n - k), minus = fifelse(direction > 0, n - k, k))]
  D[, .(cpg_id, target_gene, tissue, plus, minus, tss_dist, cohorts, source, existing = existing)]
}
V <- rbindlist(list(votes(E, TRUE), votes(K, FALSE)), use.names = TRUE)
setorder(V, cpg_id, target_gene, tissue, -existing)
old <- E[, .(cpg_id, target_gene, tissue, old = direction)]
M <- V[, .(plus = sum(plus), minus = sum(minus), tss_dist = tss_dist[!is.na(tss_dist)][1],
           cohorts = paste(unique(unlist(strsplit(cohorts, "|", fixed = TRUE))), collapse = "|"),
           source = source[1], had = any(existing)),
       by = .(cpg_id, target_gene, tissue)]
M[, n_cohorts := plus + minus]
n_tie <- M[plus == minus, .N, by = tissue]
M <- M[plus != minus]
M[, direction := as.integer(sign(plus - minus))]
M[, cohort_agreement := round(pmax(plus, minus) / n_cohorts, 3)]
chk <- merge(M[, .(cpg_id, target_gene, tissue, direction)], old, by = c("cpg_id", "target_gene", "tissue"))
flips <- chk[direction != old, .N, by = tissue]
per <- rbindlist(lapply(names(new_src), function(s) {
  k <- K[source == s]; x <- merge(k[, .(cpg_id, target_gene, tissue, kd = direction)], old, by = c("cpg_id", "target_gene", "tissue"))
  data.table(source = s, tissue = unname(new_src[s]), pairs = big(nrow(k)), already_measured_in_tissue = big(nrow(x)),
             same_sign = big(sum(x$kd == x$old)), opposite = big(sum(x$kd != x$old)), new_to_tissue = big(nrow(k) - nrow(x))) }))
grp <- function(x) vapply(strsplit(x, "|", fixed = TRUE), function(v) {
  g <- ifelse(startsWith(v, "GTEx"), "GTEx", ifelse(startsWith(v, "Kreitmaier2026"), "Kreitmaier2026", ifelse(startsWith(v, "EVA-PR"), "EVAPR",
       ifelse(startsWith(v, "MESA"), "MESA", ifelse(startsWith(v, "HELIX"), "HELIX", ifelse(startsWith(v, "BLUEPRINT"), "BLUEPRINT", v)))))); length(unique(g)) }, integer(1))
rep2 <- function(D) D[, .(n = sum(grp(cohorts) >= 2L & cohort_agreement >= 0.99)), by = tissue]
r0 <- rep2(E); M <- M[, cols, with = FALSE]
setorder(M, tissue, cpg_id, target_gene)
stopifnot(!anyDuplicated(M[, .(cpg_id, target_gene, tissue)]), all(M$direction %in% c(-1L, 1L)), nrow(M) >= nrow(E0) - sum(n_tie$N))
r1 <- rep2(M)
fwrite(M, "inst/extdata/measured_eqtms.csv.gz", compress = "gzip")
tab <- merge(E0[, .(before = .N), by = tissue], M[, .(after = .N, multi_cohort = sum(n_cohorts > 1)), by = tissue], by = "tissue", all = TRUE)
tab <- merge(tab, merge(r0[, .(tissue, two_groups_agree_before = n)], r1[, .(tissue, two_groups_agree_after = n)], by = "tissue"), by = "tissue", all.x = TRUE)
message("measured table:"); print(tab); print(per)
one <- function(d) if (nrow(d)) paste(sprintf("%s %s", d$tissue, big(d$N)), collapse = "; ") else "none"
rep <- c("# CAAPA and URECA nasal-epithelium eQTMs folded into the measured layer", "",
         sprintf("Run %s. Add file: `%s` (%s rows, %s CpGs, %s genes).", format(Sys.time(), "%Y-%m-%d %H:%M"), add_f,
                 big(nrow(K)), big(uniqueN(K$cpg_id)), big(uniqueN(K$target_gene))), "", md(tab), "",
         "`two_groups_agree`: pairs seen in two or more donor groups with every cohort agreeing.", "", md(per), "",
         sprintf("- pairs dropped as cohort ties: %s", one(n_tie)),
         sprintf("- existing pairs whose sign changed: %s", one(flips)),
         sprintf("- sources after: %s", paste(sprintf("%s %s", names(table(M$source)), trimws(big(as.integer(table(M$source))))), collapse = "; ")), "")
dir.create("tools/reports", showWarnings = FALSE)
writeLines(rep, "tools/reports/build_nasal_geo2026_extdata.md")
cat(paste(rep, collapse = "\n"), "\n")
