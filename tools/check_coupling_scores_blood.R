#!/usr/bin/env Rscript
## Checks of the rebuilt coupling table (6 Dec 2026): the figures the paper and NEWS quote, recomputed, and the new
## table against the table of 29 Nov.
##   Rscript tools/check_coupling_scores_blood.R <pair table .rds> <helix_tested_all.csv.gz> <new table> <old table> <coupling_cv.rds> <out .md>
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); stopifnot(length(a) == 6); setDTthreads(2L); L <- character()
say <- function(...) { s <- paste0(...); cat(s, "\n", sep = ""); L <<- c(L, s) }
big <- function(x) format(x, big.mark = ",", trim = TRUE)
md <- function(x) { x <- as.data.frame(x, stringsAsFactors = FALSE)
  for (j in seq_along(x)) x[[j]] <- ifelse(is.na(x[[j]]), "", trimws(format(x[[j]], big.mark = ",", scientific = FALSE)))
  say("| ", paste(names(x), collapse = " | "), " |"); say("|", paste(rep("---", ncol(x)), collapse = "|"), "|")
  for (i in seq_len(nrow(x))) say("| ", paste(unlist(x[i, ]), collapse = " | "), " |"); say("") }
storey <- function(p) 1 - mean(p > .5) / .5
auc <- function(p, y) { r <- rank(p); n1 <- as.numeric(sum(y == 1)); n0 <- as.numeric(sum(y == 0)); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }

lp <- as.data.table(readRDS(a[1]))
X <- lp[, .(cpg_id = as.character(cpg_id), target_gene = toupper(trimws(as.character(target_gene))), usable = usable %in% TRUE, d = suppressWarnings(as.numeric(best_direction)),
            acc = suppressWarnings(as.numeric(best_accuracy)), ev = as.character(best_evidence), rung = as.character(best_rung), smr_rung = as.character(smr_rung))]
rm(lp); invisible(gc()); X <- unique(X, by = c("cpg_id", "target_gene")); X[, called := usable & !is.na(d) & d != 0 & !is.na(acc)]
H <- fread(a[2], select = c("cpg_id", "target_gene", "helix_sig", "helix_p", "helix_z")); H[, target_gene := toupper(trimws(target_gene))]; H <- unique(H, by = c("cpg_id", "target_gene"))
D <- merge(X, H, by = c("cpg_id", "target_gene")); rm(H); invisible(gc())
N <- fread(a[3]); O <- fread(a[4]); CV <- as.data.table(readRDS(a[5]))
N[, target_gene := toupper(trimws(target_gene))]; O[, target_gene := toupper(trimws(target_gene))]

say("# Checks of the rebuilt coupling table (", format(Sys.time(), "%Y-%m-%d %H:%M"), ")"); say("")
say("## Ladder pairs tested by HELIX (n = 823 children): detection and coupled share by evidence class"); say("")
say("All ladder pairs HELIX tested: ", big(nrow(D)), ". Detected: HELIX p < .05. Coupled share: Storey estimate, 1 - 2 x share of p above .5."); say("")
md(D[, .(pairs = .N, detected_p05 = round(mean(helix_p < .05), 3), significant = round(mean(helix_sig), 4), coupled_share = round(storey(helix_p), 3),
         sign_agree_when_significant = round(mean((sign(helix_z) == d)[helix_sig & !is.na(d) & d != 0]), 3)), by = ev][order(-coupled_share)])
say("By genetic rung (pairs with a genetic record):"); say("")
md(D[!is.na(smr_rung) & nzchar(smr_rung), .(pairs = .N, detected_p05 = round(mean(helix_p < .05), 3), coupled_share = round(storey(helix_p), 3)), by = smr_rung][order(-coupled_share)])
say("By answering source (called pairs):"); say("")
md(D[called == TRUE, .(pairs = .N, detected_p05 = round(mean(helix_p < .05), 3), coupled_share = round(storey(helix_p), 3)), by = rung][order(-coupled_share)])

say("## The held-out score"); say("")
say("- AUC, genes held out, all ladder pairs HELIX tested: ", sprintf("%.3f", auc(CV$p_cv, CV$y)), " (", big(nrow(CV)), " pairs, ", big(sum(CV$y)), " significant)")
CV[, bin := cut(p_cv, c(0, .03, .1, .3, 1), include.lowest = TRUE)]
md(CV[, .(pairs = .N, predicted = round(mean(p_cv), 3), observed = round(mean(y), 3), coupled_share = round(storey(helix_p), 3)), by = bin][order(bin)])

say("## New table against the table of 29 Nov"); say("")
M <- merge(N, O, by = c("cpg_id", "target_gene"), all = TRUE, suffixes = c("_new", "_old"))
both <- M[!is.na(coupling_score_new) & !is.na(coupling_score_old)]
say("- rows: new ", big(nrow(N)), ", old ", big(nrow(O)), "; in both ", big(nrow(both)), "; new only ", big(sum(is.na(M$coupling_score_old))), "; old only ", big(sum(is.na(M$coupling_score_new))))
say("- rank correlation of the score on shared pairs: ", sprintf("%.3f", cor(both$coupling_score_new, both$coupling_score_old, method = "spearman")),
    "; of the coupled share: ", sprintf("%.3f", cor(both$coupled_share_new, both$coupled_share_old, method = "spearman")))
say("- median absolute change of the score on shared pairs: ", signif(median(abs(both$coupling_score_new - both$coupling_score_old)), 3),
    "; share of shared pairs that stay on the same side of .10: ", sprintf("%.3f", mean((both$coupling_score_new >= .1) == (both$coupling_score_old >= .1))))
say("- pairs at .10 or more: new ", big(sum(N$coupling_score >= .1)), ", old ", big(sum(O$coupling_score >= .1)), "; at .30 or more: new ", big(sum(N$coupling_score >= .3)), ", old ", big(sum(O$coupling_score >= .3)))
cl <- merge(X[called == TRUE, .(cpg_id, target_gene, rung)], N, by = c("cpg_id", "target_gene"), all.x = TRUE)
say("- called pairs of the December ladder: ", big(nrow(cl)), "; with a score in the new table: ", big(sum(!is.na(cl$coupling_score))), "; in the old table: ",
    big(nrow(merge(X[called == TRUE, .(cpg_id, target_gene)], O, by = c("cpg_id", "target_gene")))))
writeLines(L, a[6]); cat("COUPLING-CHECK-DONE\n")
