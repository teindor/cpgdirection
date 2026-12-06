#!/usr/bin/env Rscript
## Builds contrast_accuracy_blood.csv.gz: for every called blood pair, the
## probability that the ladder's sign matches the direction a CpG and its gene
## moved between two groups, net of the contrast's own share of positive and
## negative pairs. Read by cpg_gene_pairs(accuracy = "contrast").
##
## Why a second accuracy. best_accuracy ("lower", "median") is validated on
## variation across people: given that a pair is coupled, is the sign right.
## A group contrast asks something else. Between purified blood cell types
## (GSE110554 methylation, GSE107011 expression; different donors) the sign
## of the across-people evidence is right for 58% of the co-significant
## measured pairs and 50% of the co-significant SMR pairs, against the 0.82 to
## 0.98 the ladder quotes for coupled pairs.
##
## Data. 15 pairwise contrasts among six purified classes (B, CD4 T, CD8 T,
## monocytes, NK, neutrophils). Methylation: limma on M values, group plus sex
## where sex is not aliased. Expression: paired within-donor differences,
## limma. A pair enters a contrast when its CpG and its gene are both at
## FDR < .05 there.
##
## Model. Logistic regression of "the two moved the same way" on the ladder
## sign times the pair's features, one coefficient set for positive and one
## for negative calls, with the contrast's expected share of same-way pairs
## (from the margins of the two signs) as offset. Features: rung (measured
## split by tissue and replication, SMR by accuracy band, catalogue, onco,
## distance), coupling score band, CpG-to-TSS distance band, within-cell-type
## eQTM (none / one cell type / two or more / opposite to the ladder), number
## of genes the CpG is paired with. The fitted probability at a neutral base
## rate is the contrast accuracy. Values below 0.5 are kept in the table; the
## package floors them at 0.5, so a weight never reverses a sign.
## Dec 2026: the stepwise blood ladder also answers with pairs measured in two
## or more nasal donor groups (measured_nasal_replicated). The two nasal rungs
## are one level here (measured_nasal), as the two solid-tissue rungs are.
##
## Check. Each contrast is predicted from a fit on the six contrasts that
## share neither of its cell types; the report gives predicted against
## observed. The lupus case-control series of the DMSA benchmark is the
## external check and is not used here.
##
## Usage (Mac):
##   Rscript tools/build_contrast_accuracy.R
## Environment (defaults in brackets):
##   CPGD_CA_PAIRS    saved cpg_gene_pairs(tissue = "blood") table for the array's probes, .rds
##                    [~/Library/CloudStorage/Dropbox/.../bench_2026-11/lupus/live_pairs_cache_v2.rds]
##   CPGD_CA_COUPLING coupling_scores_blood.csv.gz   [options(cpgdirection.data_dir) or ~/cpgd_local]
##   CPGD_CA_CELLTYPE celltype_eqtms_blood.csv.gz    [inst/extdata]
##   CPGD_CA_DL       folder with GSE110554_series_matrix.txt.gz and GSE107011_Processed_data_TPM.txt.gz [~/Downloads/dmsa_bench]
##   CPGD_CA_ENS2SYM  optional csv (ensgene, symbol); default org.Hs.eg.db
##   CPGD_CA_OUT      output folder [tools/out]

suppressMessages({library(data.table); library(limma)})
pe <- function(k, d) path.expand(Sys.getenv(k, d))
F_PAIRS <- pe("CPGD_CA_PAIRS", "~/Library/CloudStorage/Dropbox/מאמרים בעבודה/new stat method/external/bench_2026-11/lupus/live_pairs_cache_v2.rds")
F_COUP  <- pe("CPGD_CA_COUPLING", file.path(getOption("cpgdirection.data_dir", "~/cpgd_local"), "coupling_scores_blood.csv.gz"))
F_CELL  <- pe("CPGD_CA_CELLTYPE", "inst/extdata/celltype_eqtms_blood.csv.gz")
DL      <- pe("CPGD_CA_DL", "~/Downloads/dmsa_bench")
F_E2S   <- Sys.getenv("CPGD_CA_ENS2SYM", "")
OUT     <- pe("CPGD_CA_OUT", "tools/out"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
F_METH  <- file.path(DL, "GSE110554_series_matrix.txt.gz"); F_TPM <- file.path(DL, "GSE107011_Processed_data_TPM.txt.gz")
for (f in c(F_PAIRS, F_COUP, F_CELL, F_METH, F_TPM)) if (!file.exists(f)) stop("missing input: ", f)
t_start <- Sys.time()

## ---- 1. the called pairs and their features ---------------------------------------
lp <- as.data.table(readRDS(F_PAIRS))
a <- lp[usable %in% TRUE & !is.na(best_direction) & best_direction != 0 & !is.na(best_accuracy),
        .(probe = as.character(cpg_id), gene = as.character(target_gene), d = as.numeric(best_direction), acc = as.numeric(best_accuracy),
          tier = as.character(best_evidence), rung = as.character(best_rung), abs_dist = as.numeric(abs_dist), ntc = as.numeric(n_targets_for_cpg))]
a <- unique(a, by = c("probe", "gene")); rm(lp); invisible(gc())
cs <- fread(F_COUP)[, .(probe = cpg_id, gene = target_gene, score = coupling_score)]
ct <- fread(F_CELL)[, .(probe = cpg_id, gene = target_gene, bp_n = celltype_n, d_bp = as.numeric(celltype_direction))]
a <- merge(a, cs, by = c("probe", "gene"), all.x = TRUE); a <- merge(a, ct, by = c("probe", "gene"), all.x = TRUE)
a[is.na(bp_n), bp_n := 0L][, pid := .I]
cat("called blood pairs:", nrow(a), "| with a coupling score:", sum(!is.na(a$score)), "| held inside a purified cell type:", sum(a$bp_n > 0), "\n")
a[, rg := rung][grepl("^catalogue_single", rung), rg := "catalogue_single"][grepl("^catalogue_consensus", rung), rg := "catalogue_consensus"][
  grepl("^distance_only", rung), rg := "distance_only"][grepl("^measured_solid", rung), rg := "measured_solid"][
  grepl("^measured_nasal", rung), rg := "measured_nasal"]
RG <- c("smr_acc_80", "measured_blood_replicated", "measured_blood_single", "measured_nasal", "measured_solid", "onco_consensus",
        "smr_acc_95", "smr_acc_90", "smr_acc_65", "smr_acc_55", "catalogue_consensus", "catalogue_single", "distance_only")
if (length(new <- setdiff(unique(a$rg), RG))) stop("rung(s) this script does not know: ", paste(new, collapse = ", "), ". Add them to RG and refit.")
a[, tr := factor(rg, levels = RG)]
a[, sb := cut(fifelse(is.na(score), 0, score), c(-Inf, .03, .1, .3, Inf), labels = c("s1", "s2", "s3", "s4"), right = FALSE)]
a[, db := as.character(cut(abs_dist, c(-1, 500, 1500, 5000, 50000, Inf), labels = c("d1", "d2", "d3", "d4", "d5")))][is.na(db), db := "dNA"]
a[, db := factor(db, levels = c("d5", "d1", "d2", "d3", "d4", "dNA"))]
a[, bps := factor(fifelse(bp_n == 0, "none", fifelse(d_bp != d, "disagree", fifelse(bp_n == 1, "agree1", "agree2"), na = "none"), na = "none"), levels = c("none", "agree1", "agree2", "disagree"))]
a[, meas := as.integer(grepl("^measured", rg))][, near := as.integer(db %in% c("d1", "d2", "d3"))]
a[, nt := cut(fifelse(is.na(ntc), 1, ntc), c(0, 1, 3, 7, Inf), labels = c("n1", "n2", "n3", "n4"))]

## ---- 2. the fifteen contrasts ---------------------------------------------------------
con <- gzfile(F_METH, "rt"); hd <- character()
repeat { l <- readLines(con, n = 1L, warn = FALSE); if (!length(l) || startsWith(l, "!series_matrix_table_begin")) break; if (startsWith(l, "!Sample_")) hd <- c(hd, l) }
close(con)
sp <- strsplit(hd, "\t", fixed = TRUE); tag <- vapply(sp, `[`, "", 1L); val <- lapply(sp, function(z) gsub('^"|"$', "", z[-1L]))
pdm <- data.table(gsm = val[[which(tag == "!Sample_geo_accession")[1L]]]); chr <- do.call(cbind, val[tag == "!Sample_characteristics_ch1"])
getk <- function(key) vapply(seq_len(nrow(chr)), function(i) { v <- chr[i, ]; h <- v[tolower(trimws(sub(":.*$", "", v))) == tolower(key)]
  if (length(h)) trimws(sub("^[^:]*:\\s*", "", h[1L])) else NA_character_ }, "")
pdm[, cls := getk("cell type")][, sex := getk("Sex")]
CLASSES <- c("Bcell", "CD4T", "CD8T", "Mono", "NK", "Neu"); pdm <- pdm[cls %in% CLASSES]
X0 <- fread(cmd = sprintf("gunzip -c %s | grep -v -e '^!' -e '^$'", shQuote(F_METH)), sep = "\t", header = TRUE, quote = "\"", showProgress = FALSE)
keep_p <- as.character(X0[[1L]]) %in% unique(a$probe)
Mb <- as.matrix(X0[keep_p, pdm$gsm, with = FALSE]); rownames(Mb) <- as.character(X0[[1L]])[keep_p]; storage.mode(Mb) <- "double"; rm(X0); invisible(gc())
Mb <- Mb[rowMeans(is.na(Mb)) <= .1, , drop = FALSE]
if (anyNA(Mb)) { i <- which(is.na(Mb), arr.ind = TRUE); Mb[i] <- rowMeans(Mb, na.rm = TRUE)[i[, 1L]] }
Mb <- pmin(pmax(Mb, 1e-4), 1 - 1e-4); Mv <- log2(Mb / (1 - Mb)); rm(Mb); invisible(gc())
T0 <- fread(cmd = sprintf("gunzip -c %s", shQuote(F_TPM)), sep = "\t", header = TRUE, showProgress = FALSE)
ens <- sub("\\..*$", "", as.character(T0[[1L]])); TP <- as.matrix(T0[, -1L]); rm(T0)
cn <- colnames(TP); donor <- sub("_.*$", "", cn); sub_ <- sub("^[^_]*_", "", cn)
SUBMAP <- list(Bcell = c("B_naive", "B_NSM", "B_Ex", "B_SM"), CD4T = c("CD4_naive", "CD4_TE", "TFH", "Treg", "Th1", "Th1/Th17", "Th17", "Th2"),
               CD8T = c("CD8_naive", "CD8_CM", "CD8_EM", "CD8_TE"), Mono = c("C_mono", "I_mono", "NC_mono"), NK = "NK", Neu = "Neutrophils")
sym <- if (nzchar(F_E2S)) { m <- fread(path.expand(F_E2S)); setNames(as.character(m$symbol), as.character(m$ensgene))[ens] } else {
  suppressMessages(library(org.Hs.eg.db)); k <- unique(ens[grepl("^ENSG", ens)])
  mp <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db, keys = k, keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")); unname(mp[match(ens, k)]) }
L <- log2(TP + 1); rm(TP); donors <- sort(unique(donor[sub_ %in% unlist(SUBMAP)]))
EC <- do.call(cbind, lapply(names(SUBMAP), function(k) { mm <- vapply(donors, function(dn) { j <- which(donor == dn & sub_ %in% SUBMAP[[k]])
  if (length(j)) rowMeans(L[, j, drop = FALSE]) else rep(NA_real_, nrow(L)) }, numeric(nrow(L))); colnames(mm) <- paste(k, donors, sep = "|"); mm }))
okg <- !is.na(sym) & nzchar(sym); EC <- EC[okg, , drop = FALSE]; sym <- sym[okg]
o <- order(-rowMeans(EC, na.rm = TRUE)); EC <- EC[o, , drop = FALSE]; sym <- sym[o]; dupl <- duplicated(sym); EC <- EC[!dupl, , drop = FALSE]; rownames(EC) <- sym[!dupl]; rm(L)
cat("probes:", nrow(Mv), "| genes with a symbol:", nrow(EC), "\n")
cmb <- utils::combn(CLASSES, 2)
co <- rbindlist(lapply(seq_len(ncol(cmb)), function(k) { A <- cmb[1, k]; Bc <- cmb[2, k]; cname <- paste0(A, "_vs_", Bc)
  dn <- donors[!is.na(EC[1L, paste(A, donors, sep = "|")]) & !is.na(EC[1L, paste(Bc, donors, sep = "|")])]
  EA <- EC[, paste(A, dn, sep = "|"), drop = FALSE]; EB <- EC[, paste(Bc, dn, sep = "|"), drop = FALSE]
  D <- (EA - EB)[pmax(rowMeans(EA), rowMeans(EB)) >= 1, , drop = FALSE]; fe <- eBayes(lmFit(D, matrix(1, ncol(D), 1)))
  tt_e <- data.table(gene = rownames(D), t = fe$t[, 1L], fdr = p.adjust(fe$p.value[, 1L], "BH"))
  sm <- pdm[cls %in% c(A, Bc)]; x <- as.integer(sm$cls == A); fem <- as.integer(grepl("^f", sm$sex, ignore.case = TRUE))
  use_sex <- !anyNA(sm$sex) && min(table(fem)) >= 2 && length(unique(fem)) == 2 && abs(cor(fem, x)) < .9
  Cm <- if (use_sex) matrix(scale(fem)[, 1L], ncol = 1, dimnames = list(NULL, "female")) else NULL
  Mc <- Mv[, sm$gsm, drop = FALSE]; Mc <- Mc[apply(Mc, 1L, sd) > 0, , drop = FALSE]; fmm <- eBayes(lmFit(Mc, cbind(Intercept = 1, grp = x, Cm)))
  tt_m <- data.table(probe = rownames(Mc), t = fmm$t[, "grp"], fdr = p.adjust(fmm$p.value[, "grp"], "BH"))
  i <- match(a$probe, tt_m$probe); j <- match(a$gene, tt_e$gene); ok <- !is.na(i) & !is.na(j); ok[ok] <- tt_m$fdr[i[ok]] < .05 & tt_e$fdr[j[ok]] < .05
  cat(sprintf("%-14s CpGs FDR<.05 %6d | genes FDR<.05 %5d | co-significant pairs %6d\n", cname, sum(tt_m$fdr < .05), sum(tt_e$fdr < .05), sum(ok)))
  data.table(contrast = cname, pid = a$pid[ok], sm = sign(tt_m$t[i[ok]]), se = sign(tt_e$t[j[ok]])) }))
co[, prod := sm * se]
mar <- co[, .(pm = mean(sm > 0), pe = mean(se > 0)), by = contrast][, e0 := pm * pe + (1 - pm) * (1 - pe)]
co <- merge(co, mar[, .(contrast, e0)], by = "contrast"); co <- merge(co, a[, .(pid, d, tr, sb, db, bps, meas, near, nt, rg)], by = "pid")

## ---- 3. the model -------------------------------------------------------------------------
FORM <- ~ tr + sb + db + bps + nt + meas:near + meas:sb
design <- function(x) { X <- model.matrix(FORM, x); Xp <- X * (x$d > 0); Xn <- -X * (x$d < 0)
  colnames(Xp) <- paste0("P.", colnames(X)); colnames(Xn) <- paste0("N.", colnames(X)); cbind(Xp, Xn) }
G <- co[, .(n = .N, k = sum(prod > 0)), by = .(contrast, e0, d, tr, sb, db, bps, meas, near, nt)]
fit1 <- function(g) { D <- design(g); keep <- colSums(abs(D)) > 0; keep[colnames(D) == "P.trdistance_only"] <- FALSE; D <- D[, keep, drop = FALSE]
  b <- suppressWarnings(glm.fit(D, g$k / g$n, weights = g$n, family = binomial(), offset = qlogis(g$e0)))$coefficients; b[is.na(b)] <- 0; b }
pred_acc <- function(b, x) { X <- model.matrix(FORM, x); bp <- b[paste0("P.", colnames(X))]; bn <- b[paste0("N.", colnames(X))]; bp[is.na(bp)] <- 0; bn[is.na(bn)] <- 0
  plogis(ifelse(x$d > 0, as.numeric(X %*% bp), as.numeric(X %*% bn))) }
b_full <- fit1(G); a[, contrast_accuracy := round(pred_acc(b_full, a), 4)]
## cross-fit: a contrast is predicted from the contrasts that share neither of its cell types
cnm <- unique(co$contrast); cl <- do.call(rbind, strsplit(cnm, "_vs_")); co[, cv := NA_real_]
CV <- a[, .(probe, gene, d, tier, rg, acc, score, cacc = contrast_accuracy)]
for (k in seq_along(cnm)) { use <- cnm[!(cl[, 1] %in% cl[k, ] | cl[, 2] %in% cl[k, ])]; bk <- fit1(G[contrast %in% use])
  i <- which(co$contrast == cnm[k]); set(co, i, "cv", pred_acc(bk, co[i])); set(CV, j = paste0("cv_", cnm[k]), value = round(pred_acc(bk, a), 4)) }
co[, agree := prod == d][, exp0 := ifelse(d > 0, e0, 1 - e0)][, pb := cut(cv, c(0, .47, .49, .51, .53, .56, .60, .65, 1))]
cal <- co[, .(pair_contrasts = .N, predicted = round(mean(cv), 3), observed_net = round(.5 + mean(agree - exp0), 3), observed_raw = round(mean(agree), 3)), by = pb][order(pb)]
by_rg <- co[, .(pair_contrasts = .N, observed_raw = round(mean(agree), 3), observed_net = round(.5 + mean(agree - exp0), 3), predicted_held_out = round(mean(cv), 3)), by = .(rung = rg, sign = d)][order(rung, sign)]
tab <- a[, .(pairs = .N, package_lower = round(mean(acc), 3), contrast = round(mean(contrast_accuracy), 3), share_at_or_below_half = round(mean(contrast_accuracy <= .5), 3),
             at_55 = sum(contrast_accuracy >= .55), at_60 = sum(contrast_accuracy >= .60)), by = .(rung = rg, sign = d)][order(rung, sign)]
cf <- data.table(term = sub("^[PN]\\.", "", names(b_full)), call = ifelse(startsWith(names(b_full), "P."), "positive", "negative"), log_odds = round(b_full, 3))

## ---- 4. write -----------------------------------------------------------------------------------
fwrite(a[, .(cpg_id = probe, target_gene = gene, contrast_accuracy)], file.path(OUT, "contrast_accuracy_blood.csv.gz"))
saveRDS(CV, file.path(OUT, "contrast_accuracy_crossfit.rds"))
md <- function(x) { x <- as.data.frame(x); c(paste0("| ", paste(names(x), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(x)), collapse = "|"), "|"),
  apply(x, 1L, function(r) paste0("| ", paste(trimws(format(r, scientific = FALSE)), collapse = " | "), " |"))) }
rep_lines <- c("# Contrast accuracy for blood pairs (tools/build_contrast_accuracy.R)", "",
  sprintf("Built %s. Called blood pairs: %s. Co-significant pair-by-contrast rows over 15 contrasts: %s.", format(Sys.Date()), format(nrow(a), big.mark = ","), format(nrow(co), big.mark = ",")), "",
  "Net figures remove the contrast's own share of positive and negative pairs (0.5 = no information in the sign).", "",
  "## Held-out calibration", "", "Each contrast predicted from the six contrasts that share neither of its cell types.", "", md(cal), "",
  "## By rung and ladder sign (co-significant pairs, all contrasts)", "", md(by_rg), "",
  "## What the table holds, by rung and ladder sign", "", md(tab), "",
  "## Coefficients", "", "Log-odds that the ladder sign is right at a neutral base rate; one set for negative and one for positive calls.", "", md(dcast(cf, term ~ call, value.var = "log_odds")), "")
writeLines(rep_lines, file.path(OUT, "build_contrast_accuracy.md"))
print(cal); print(tab)
cat("quantiles of the contrast accuracy:", paste(names(q <- round(quantile(a$contrast_accuracy, c(.01, .25, .5, .75, .9, .99)), 3)), q, collapse = "  "), "\n")
cat("written to", OUT, "| minutes:", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), "\n")
if (requireNamespace("beepr", quietly = TRUE)) beepr::beep(sound = 8)
cat("DONE-BUILD-CONTRAST-ACCURACY\n")
