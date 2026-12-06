#!/usr/bin/env Rscript
## Builds coupling_scores_blood.csv.gz for the cpgdirection 1.1.0 release (6 Dec 2026): for every usable blood
## pair of the ladder, the modelled probability that a child-blood scan of HELIX's size detects the pair
## (coupling_score), and the share of truly coupled pairs at that score (coupled_share).
##
## Same model as the builds of 25 and 28 Nov 2026: a random forest on the full HELIX scan, genes held out in
## five folds, no feature derived from a case-control data set. What is new is the input: the blood calls of
## the December ladder (the tree that is released) and its measured table.
##
## Usage (package root):
##   Rscript tools/build_coupling_scores_blood.R <pair table .rds> inst/extdata/measured_eqtms.csv.gz <helix_tested_all.csv.gz> <out folder> [threads]
##
## <pair table .rds>         cpg_gene_pairs(tissue = "blood") for the 450K probes, all columns
## <helix_tested_all.csv.gz> every pair the HELIX scan tested (Ruiz-Arenas et al. 2022, Dryad fxpnvx0t0, cell-adjusted
##                           file), one row per pair: cpg_id, target_gene, helix_p, helix_z, helix_sig, tss_dist
## Writes <out folder>/coupling_scores_blood.csv.gz, coupling_cv.rds and build_coupling_scores_blood.md.
suppressPackageStartupMessages({library(data.table); library(ranger)})
a <- commandArgs(TRUE)
if (length(a) < 4) stop("needs: <pair table .rds> <measured_eqtms.csv.gz> <helix_tested_all.csv.gz> <out folder> [threads]", call. = FALSE)
F_PAIRS <- a[1]; F_MEAS <- a[2]; F_HELIX <- a[3]; OUT <- a[4]; NT <- if (length(a) >= 5) as.integer(a[5]) else 2L
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
setDTthreads(NT); t0 <- Sys.time(); L <- character()
say <- function(...) { s <- paste0(...); cat(s, "\n", sep = ""); L <<- c(L, s) }
big <- function(x) format(x, big.mark = ",", trim = TRUE)
num <- function(v) suppressWarnings(as.numeric(v))
md <- function(x) { x <- as.data.frame(x, stringsAsFactors = FALSE)
  for (j in seq_along(x)) x[[j]] <- ifelse(is.na(x[[j]]), "", trimws(format(x[[j]], big.mark = ",", scientific = FALSE)))
  say("| ", paste(names(x), collapse = " | "), " |"); say("|", paste(rep("---", ncol(x)), collapse = "|"), "|")
  for (i in seq_len(nrow(x))) say("| ", paste(unlist(x[i, ]), collapse = " | "), " |"); say("") }

say("# Coupling scores for blood, rebuilt on the December ladder"); say("")
say("Built ", format(t0, "%Y-%m-%d %H:%M"), ". ", R.version.string, ", ranger ", as.character(packageVersion("ranger")),
    ", data.table ", as.character(packageVersion("data.table")), ". Threads ", NT, "."); say("")

## ---- 1. features of every ladder pair ------------------------------------------------------------------------------
lp <- as.data.table(readRDS(F_PAIRS))
need <- c("cpg_id", "target_gene", "usable", "best_direction", "best_accuracy", "best_evidence", "best_rung", "abs_dist", "smr_rung", "p_SMR", "n_instruments",
          "instrument_agreement", "heidi_status", "smr_replication", "smr_outcome", "has_manifest", "has_lookup", "has_smr", "has_distal", "has_onco",
          "onco_n_cancers", "onco_median_r", "n_targets_for_cpg", "n_tissues_calling", "p_universal", "probe_masked_partial")
miss <- setdiff(need, names(lp)); if (length(miss)) stop("the pair table lacks: ", paste(miss, collapse = ", "), call. = FALSE)
X <- lp[, .(cpg_id = as.character(cpg_id), target_gene = toupper(trimws(as.character(target_gene))), usable = usable %in% TRUE, d = num(best_direction), acc = num(best_accuracy),
            ev = as.character(best_evidence), rung = as.character(best_rung),
            abs_dist = num(abs_dist), smr_rung = as.character(smr_rung), p_SMR = num(p_SMR), n_instruments = num(n_instruments), instrument_agreement = num(instrument_agreement),
            heidi_status = as.character(heidi_status), smr_replication = as.character(smr_replication), smr_outcome = as.character(smr_outcome),
            has_manifest = has_manifest %in% TRUE, has_lookup = has_lookup %in% TRUE, has_smr = has_smr %in% TRUE, has_distal = has_distal %in% TRUE, has_onco = has_onco %in% TRUE,
            onco_n = num(onco_n_cancers), onco_r = abs(num(onco_median_r)), n_targets = num(n_targets_for_cpg), n_tissues_calling = num(n_tissues_calling),
            p_universal = num(p_universal), masked_partial = probe_masked_partial %in% TRUE)]
n_rows <- nrow(lp); rm(lp); invisible(gc())
X <- unique(X, by = c("cpg_id", "target_gene"))
## measured in cohorts other than HELIX (HELIX is the training outcome)
m <- fread(F_MEAS); m[, target_gene := toupper(trimws(target_gene))]
cnt <- function(s) vapply(strsplit(s, "|", fixed = TRUE), function(z) sum(!grepl("HELIX", z)), integer(1))
m[, n_other := cnt(cohorts)]
mb <- m[tissue == "blood", .(meas_blood_other = max(n_other)), by = .(cpg_id, target_gene)]
mo <- m[tissue != "blood", .(meas_nonblood = .N), by = .(cpg_id, target_gene)]
X <- merge(X, mb, by = c("cpg_id", "target_gene"), all.x = TRUE); X <- merge(X, mo, by = c("cpg_id", "target_gene"), all.x = TRUE)
X[is.na(meas_blood_other), meas_blood_other := 0L][is.na(meas_nonblood), meas_nonblood := 0L]
X[, n_pairs_cpg := .N, by = cpg_id]
X[, called := usable & !is.na(d) & d != 0 & !is.na(acc)]
say("## Input"); say("")
say("- pair table: ", big(n_rows), " rows, ", big(nrow(X)), " distinct pairs, ", big(sum(X$usable)), " usable, ", big(sum(X$called)), " called (a sign and an accuracy)")
say("- measured table: ", big(nrow(m)), " rows; blood pairs measured outside HELIX: ", big(sum(mb$meas_blood_other > 0)), "; pairs measured outside blood: ", big(nrow(mo)))

## ---- 2. the outcome: the full HELIX scan --------------------------------------------------------------------------------
H <- fread(F_HELIX, select = c("cpg_id", "target_gene", "helix_sig", "helix_p", "helix_z", "tss_dist"))
H[, target_gene := toupper(trimws(target_gene))]; H <- unique(H, by = c("cpg_id", "target_gene"))
say("- HELIX scan: ", big(nrow(H)), " tested pairs, ", big(sum(H$helix_sig)), " significant")
D <- merge(X, H[, .(cpg_id, target_gene, y = as.integer(helix_sig), helix_p, helix_z, helix_dist = abs(tss_dist))], by = c("cpg_id", "target_gene"))
rm(H); invisible(gc())
say("- ladder pairs tested by HELIX: ", big(nrow(D)), " of ", big(nrow(X)), "; significant ", big(sum(D$y)), sprintf(" (%.4f)", mean(D$y))); say("")

## ---- 3. the model -------------------------------------------------------------------------------------------------------------
prepf <- function(D) {
  D[, ldist := log10(pmax(abs_dist, 1))][is.na(ldist), ldist := 6]
  D[, lsmr := pmin(-log10(pmax(p_SMR, 1e-300)), 300)][is.na(lsmr), lsmr := 0]
  for (v in c("n_instruments", "instrument_agreement", "onco_n", "onco_r", "n_targets")) set(D, which(is.na(D[[v]])), v, -1)
  for (v in c("smr_rung", "heidi_status", "smr_replication", "smr_outcome")) { z <- D[[v]]; z[is.na(z) | !nzchar(z)] <- "none"; set(D, j = v, value = factor(z)) }
  D
}
D[is.na(abs_dist), abs_dist := helix_dist]
D <- prepf(D)
FEAT <- c("ldist", "smr_rung", "lsmr", "n_instruments", "instrument_agreement", "heidi_status", "smr_replication", "smr_outcome", "has_smr", "has_manifest", "has_distal", "has_onco",
          "onco_n", "onco_r", "n_targets", "masked_partial", "meas_blood_other", "meas_nonblood", "n_pairs_cpg")
set.seed(1); g <- unique(D$target_gene); fold <- setNames(sample(rep(1:5, length.out = length(g))), g); D[, fold := fold[target_gene]]
auc <- function(p, y) { r <- rank(p); n1 <- as.numeric(sum(y == 1)); n0 <- as.numeric(sum(y == 0)); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
feat_df <- function(d) as.data.frame(d[, FEAT, with = FALSE])
fit <- function(tr, seed, trees = 150, imp = "none") ranger(x = feat_df(tr), y = factor(tr$y), probability = TRUE, num.trees = trees, min.node.size = 100,
                                                            sample.fraction = .25, num.threads = NT, seed = seed, importance = imp, verbose = FALSE)
D[, p_cv := NA_real_]
for (k in 1:5) { rf <- fit(D[fold != k], k); te <- D$fold == k; set(D, which(te), "p_cv", predict(rf, feat_df(D[te]), num.threads = NT)$predictions[, "1"]); cat("fold", k, "done", format(Sys.time(), "%H:%M"), "\n") }
nm <- D$meas_blood_other == 0 & D$meas_nonblood == 0
say("## Model: is the pair detected in HELIX (n = 823), genes held out in five folds"); say("")
md(data.table(` ` = c("all ladder pairs tested by HELIX", "pairs not measured in another cohort", "no genetic evidence and not measured elsewhere"),
              pairs = big(c(nrow(D), sum(nm), sum(nm & !D$has_smr))), significant = big(c(sum(D$y), sum(D$y[nm]), sum(D$y[nm & !D$has_smr]))),
              AUC = sprintf("%.3f", c(auc(D$p_cv, D$y), auc(D$p_cv[nm], D$y[nm]), auc(D$p_cv[nm & !D$has_smr], D$y[nm & !D$has_smr])))))
D[, bin := cut(p_cv, c(0, .001, .003, .01, .03, .1, .3, 1), include.lowest = TRUE)]
say("Calibration of the held-out score (storey: share of non-null pairs, 1 - 2 x share of HELIX p above .5):"); say("")
md(D[, .(pairs = .N, predicted = round(mean(p_cv), 4), observed = round(mean(y), 4), nominal_p05 = round(mean(helix_p < .05), 3), storey = round(1 - mean(helix_p > .5) / .5, 3)), by = bin][order(bin)])
rf <- fit(D, 9, trees = 200, imp = "impurity")
imp <- sort(rf$variable.importance, decreasing = TRUE)
say("Variable importance (share of the total): ", paste(sprintf("%s %.3f", names(imp)[1:8], imp[1:8] / sum(imp)), collapse = "; ")); say("")
CV <- D[, .(cpg_id, target_gene, y, helix_p, helix_z, p_cv, fold)]
saveRDS(CV, file.path(OUT, "coupling_cv.rds"))

## ---- 4. a score for every usable pair ---------------------------------------------------------------------------------------
S <- prepf(X[usable == TRUE])
for (v in c("smr_rung", "heidi_status", "smr_replication", "smr_outcome")) { lv <- rf$forest$covariate.levels[[v]]; if (!is.null(lv)) set(S, j = v, value = factor(as.character(S[[v]]), levels = lv)) }
n_usable <- nrow(S); S <- S[stats::complete.cases(S[, FEAT, with = FALSE])]
S[, p_new := predict(rf, feat_df(S), num.threads = NT)$predictions[, "1"]]
S <- merge(S, CV[, .(cpg_id, target_gene, p_cv)], by = c("cpg_id", "target_gene"), all.x = TRUE)
S[, p_cpl := fifelse(is.na(p_cv), p_new, p_cv)]
CV[, q := cut(p_cv, unique(quantile(p_cv, seq(0, 1, .02))), include.lowest = TRUE)]
cal <- CV[, .(s = mean(p_cv), pi1 = 1 - mean(helix_p > .5) / .5), by = q][order(s)]; iso <- isoreg(cal$s, pmax(cal$pi1, 0))
share <- approxfun(cal$s, iso$yf, rule = 2); S[, cshare := share(p_cpl)]
say("## The table"); say("")
say("- usable pairs: ", big(n_usable), "; scored: ", big(nrow(S)), " (", big(n_usable - nrow(S)), " dropped for a feature level the model never saw); called pairs scored: ", big(sum(S$called)), " of ", big(sum(X$called)))
say("- score from the held-out fold (pair tested by HELIX): ", big(sum(!is.na(S$p_cv))), "; from the full model (never tested by HELIX): ", big(sum(is.na(S$p_cv))))
say("- coupled share, isotonic in the score: ", sprintf("%.3f", min(iso$yf)), " to ", sprintf("%.3f", max(iso$yf)))
say("- pairs with a score of .10 or more: ", big(sum(S$p_cpl >= .10)), "; of .30 or more: ", big(sum(S$p_cpl >= .30))); say("")
say("By evidence class (usable pairs):"); say("")
md(S[, .(pairs = .N, median_accuracy = round(median(acc, na.rm = TRUE), 2), median_score = round(median(p_cpl), 4), mean_coupled_share = round(mean(cshare), 3), share_score_ge_.10 = round(mean(p_cpl >= .1), 3)), by = ev][order(-mean_coupled_share)])
say("By answering source (called pairs):"); say("")
md(S[called == TRUE, .(pairs = .N, median_score = round(median(p_cpl), 4), mean_coupled_share = round(mean(cshare), 3)), by = rung][order(-mean_coupled_share)])
say("HELIX detection by genetic rung (pairs tested by HELIX; detected: HELIX p < .05):"); say("")
md(D[!is.na(smr_rung) & smr_rung != "none", .(pairs = .N, detected_p05 = round(mean(helix_p < .05), 3), significant = round(mean(y), 4), storey = round(1 - mean(helix_p > .5) / .5, 3)), by = smr_rung][order(-detected_p05)])
out <- S[, .(cpg_id, target_gene, coupling_score = round(p_cpl, 5), coupled_share = round(cshare, 4))]
setorder(out, cpg_id, target_gene)
fwrite(out, file.path(OUT, "coupling_scores_blood.csv.gz"))
say("Written: coupling_scores_blood.csv.gz, ", big(nrow(out)), " rows (cpg_id, target_gene, coupling_score, coupled_share). Minutes: ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), ".")
writeLines(L, file.path(OUT, "build_coupling_scores_blood.md"))
cat("COUPLING-BUILD-DONE\n")
