# coupling = TRUE: two reported columns (coupling_score, coupled_share) joined
# strictly within cpg_id + target_gene. The rule under test: asking for them
# changes nothing else. Direction, rung, accuracy, usability and the pair set
# are those of coupling = FALSE, and the default object carries neither the
# columns nor the attribute.
#
# Hermetic: every source, the coupling table included, is injected through
# `sources`.

library(data.table)

CGA <- "cg10000001"
CGB <- "cg10000002"

fx_cp_manifest <- function(cpg_id, target_gene) {
  data.table(cpg_id = cpg_id, target_gene = target_gene, array = "EPICv2",
             annotation_source = "Illumina_EPICv2", refgene_group = "TSS200")
}

fx_cp_measured <- function(cpg, gene, direction = 1) {
  data.table(cpg_id = cpg, target_gene = gene, tissue = "blood",
             direction = direction, tss_dist = 500)
}

fx_cp_sources <- function(coupling = NULL) {
  s <- list(
    manifest = fx_cp_manifest(c(CGA, CGA, CGB), c("GENEA", "GENEB", "GENEC")),
    lookup   = NULL,
    measured = rbind(fx_cp_measured(CGA, "GENEA", 1),
                     fx_cp_measured(CGB, "GENEC", -1)),
    smr      = NULL,
    probe_qc = NULL)
  s["coupling"] <- list(coupling)
  s
}

fx_cp_table <- function() {
  data.table(cpg_id = c(CGA, CGA, CGB),
             target_gene = c("GENEA", "GENEB", "GENEC"),
             coupling_score = c(0.40, 0.90, 0.02),
             coupled_share = c(0.80, 0.95, 0.20))
}

run_cp <- function(coupling, table = fx_cp_table(), tissue = "blood") {
  cpg_gene_pairs(c(CGA, CGB), tissue = tissue, universal = FALSE,
                 verbose = FALSE, coupling = coupling,
                 sources = fx_cp_sources(table))
}

test_that("the default object carries no coupling column and no attribute", {
  p <- run_cp(FALSE)
  expect_false(any(c("coupling_score", "coupled_share") %in% names(p)))
  expect_null(attr(p, "coupling"))
})

test_that("coupling = TRUE adds two columns and changes nothing else", {
  p0 <- run_cp(FALSE)
  p1 <- run_cp(TRUE)
  expect_true(all(c("coupling_score", "coupled_share") %in% names(p1)))
  expect_true(isTRUE(attr(p1, "coupling")))
  expect_identical(nrow(p0), nrow(p1))
  shared <- names(p0)
  expect_identical(setdiff(names(p1), shared),
                   c("coupling_score", "coupled_share"))
  expect_equal(as.data.frame(p1)[, shared], as.data.frame(p0)[, shared])
  # the new columns sit right after best_accuracy
  i <- match("best_accuracy", names(p1))
  expect_identical(names(p1)[i + 1:2], c("coupling_score", "coupled_share"))
})

test_that("values are matched on the pair, and abstaining pairs get NA", {
  p <- run_cp(TRUE)
  a <- p[p$target_gene == "GENEA", ]
  cc <- p[p$target_gene == "GENEC", ]
  b <- p[p$target_gene == "GENEB", ]
  expect_true(a$usable)
  expect_equal(a$coupling_score, 0.40)
  expect_equal(a$coupled_share, 0.80)
  expect_equal(cc$coupling_score, 0.02)
  expect_equal(cc$coupled_share, 0.20)
  # GENEB has a manifest row only: with universal = FALSE it abstains, so it
  # is not scored even though the table holds a value for it
  expect_false(b$usable)
  expect_true(is.na(b$coupling_score))
  expect_true(is.na(b$coupled_share))
})

test_that("a pair the table does not hold gets NA", {
  p <- run_cp(TRUE, table = fx_cp_table()[1])
  cc <- p[p$target_gene == "GENEC", ]
  expect_true(cc$usable)
  expect_true(is.na(cc$coupling_score))
  expect_equal(p[p$target_gene == "GENEA", ]$coupled_share, 0.80)
})

test_that("a missing table gives NA columns and a message, not an error", {
  old <- options(cpgdirection.data_dir = tempfile("no_such_dir_"))
  on.exit(options(old), add = TRUE)
  expect_message(
    p <- cpg_gene_pairs(c(CGA, CGB), universal = FALSE, verbose = TRUE,
                        coupling = TRUE, sources = fx_cp_sources(NULL)),
    "coupling_scores_blood is not available")
  expect_true(all(is.na(p$coupling_score)))
  expect_true(all(is.na(p$coupled_share)))
})

test_that("the table is read from options(cpgdirection.data_dir = )", {
  d <- tempfile("cpgd_coupling_")
  dir.create(d)
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  fwrite(fx_cp_table(), file.path(d, "coupling_scores_blood.csv"))
  old <- options(cpgdirection.data_dir = d)
  on.exit(options(old), add = TRUE)
  s <- fx_cp_sources(NULL)
  s$coupling <- NULL            # not injected: the loader must find the file
  p <- cpg_gene_pairs(c(CGA, CGB), universal = FALSE, verbose = FALSE,
                      coupling = TRUE, sources = s)
  expect_equal(p[p$target_gene == "GENEA", ]$coupling_score, 0.40)
})

test_that("other tissues get NA: the scores are for blood", {
  p <- run_cp(TRUE, tissue = "solid_tissue")
  expect_true(all(c("coupling_score", "coupled_share") %in% names(p)))
  expect_true(all(is.na(p$coupling_score)))
})
