# accuracy = "contrast": best_accuracy read per pair from the contrast table
# (blood only, off by default). The rule under test: only best_accuracy
# changes. Direction, rung, usability, the text of the across-people accuracy
# and the pair set are those of accuracy = "lower"; the default object is
# untouched; an explicit request that cannot be honoured stops.
#
# Hermetic: every source, the contrast table included, is injected through
# `sources`.

library(data.table)

CA1 <- "cg20000001"
CA2 <- "cg20000002"

fx_ca_manifest <- function(cpg_id, target_gene) {
  data.table(cpg_id = cpg_id, target_gene = target_gene, array = "EPICv2",
             annotation_source = "Illumina_EPICv2", refgene_group = "TSS200")
}

fx_ca_measured <- function(cpg, gene, direction = 1) {
  data.table(cpg_id = cpg, target_gene = gene, tissue = "blood",
             direction = direction, tss_dist = 500)
}

fx_ca_sources <- function(table = NULL, with_table = TRUE) {
  s <- list(
    manifest = fx_ca_manifest(c(CA1, CA1, CA2), c("GENEA", "GENEB", "GENEC")),
    lookup   = NULL,
    measured = rbind(fx_ca_measured(CA1, "GENEA", 1),
                     fx_ca_measured(CA2, "GENEC", -1)),
    smr      = NULL,
    probe_qc = NULL)
  if (with_table) s["contrast_accuracy"] <- list(table)
  s
}

fx_ca_table <- function() {
  data.table(cpg_id = c(CA1, CA2),
             target_gene = c("genea", "GENEC"),
             contrast_accuracy = c(0.44, 0.66))
}

run_ca <- function(acc, table = fx_ca_table(), tissue = "blood", ...) {
  cpg_gene_pairs(c(CA1, CA2), tissue = tissue, universal = FALSE,
                 verbose = FALSE, accuracy = acc,
                 sources = fx_ca_sources(table), ...)
}

test_that("the default stays \"lower\" and never reads the contrast table", {
  p <- cpg_gene_pairs(c(CA1, CA2), tissue = "blood", universal = FALSE,
                      verbose = FALSE, sources = fx_ca_sources(with_table = FALSE))
  expect_identical(attr(p, "accuracy"), "lower")
  p2 <- run_ca("lower")
  expect_equal(p$best_accuracy, p2$best_accuracy)
})

test_that("accuracy = \"contrast\" changes best_accuracy and nothing else", {
  p0 <- run_ca("lower")
  p1 <- run_ca("contrast")
  expect_identical(attr(p1, "accuracy"), "contrast")
  expect_identical(names(p0), names(p1))
  same <- setdiff(names(p0), "best_accuracy")
  expect_equal(as.data.frame(p0)[same], as.data.frame(p1)[same])
  expect_identical(is.na(p0$best_accuracy), is.na(p1$best_accuracy))
})

test_that("the figure is read per pair, case-insensitively, and never below 0.5", {
  p <- run_ca("contrast")
  a <- p[cpg_id == CA1 & target_gene == "GENEA"]
  c2 <- p[cpg_id == CA2 & target_gene == "GENEC"]
  expect_equal(a$best_accuracy, 0.5)      # 0.44 in the table: floored, no reversal
  expect_equal(c2$best_accuracy, 0.66)
  expect_true(all(p$best_accuracy[!is.na(p$best_accuracy)] >= 0.5))
})

test_that("a called pair with no row in the table carries 0.5, an abstaining pair stays NA", {
  tb <- fx_ca_table()[cpg_id == CA2]
  p <- run_ca("contrast", table = tb)
  p0 <- run_ca("lower")
  called <- !is.na(p0$best_accuracy)
  expect_true(any(called) && any(!called))
  expect_true(all(is.na(p$best_accuracy[!called])))
  expect_equal(p[cpg_id == CA1 & target_gene == "GENEA"]$best_accuracy, 0.5)
  expect_equal(p[cpg_id == CA2 & target_gene == "GENEC"]$best_accuracy, 0.66)
})

test_that("a missing table stops an explicit request", {
  expect_error(run_ca("contrast", table = NULL), "contrast_accuracy_blood")
  expect_error(run_ca("contrast", table = data.table(cpg_id = CA1)), "contrast_accuracy_blood")
})

test_that("another tissue falls back to \"lower\" and says so", {
  expect_message(p <- run_ca("contrast", tissue = "nasal_epithelium"), "blood only")
  p0 <- run_ca("lower", tissue = "nasal_epithelium")
  expect_identical(attr(p, "accuracy"), "lower")
  expect_equal(p$best_accuracy, p0$best_accuracy)
})

test_that("\"contrast\" is refused outside cpg_gene_pairs() and bad values still stop", {
  expect_error(cpgdirection:::.cpgd_accuracy_arg("contrast"), "cpg_gene_pairs")
  expect_identical(cpgdirection:::.cpgd_accuracy_arg("contrast", contrast = TRUE), "contrast")
  expect_error(run_ca("upper"), "accuracy")
})

test_that("coupling and celltype columns ride along unchanged", {
  p <- run_ca("contrast", coupling = TRUE, celltype = TRUE)
  expect_true(all(c("coupling_score", "celltype_n") %in% names(p)))
  expect_identical(attr(p, "accuracy"), "contrast")
})
