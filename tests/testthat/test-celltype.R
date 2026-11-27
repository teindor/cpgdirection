# celltype = TRUE: four reported columns (celltype_n, celltype_direction,
# celltype_cells, celltype_conflict) from the within-cell-type eQTM table,
# joined strictly within cpg_id + target_gene. The rule under test: asking for
# them changes nothing else, and the default object carries neither the
# columns nor the attribute.
#
# Hermetic: every source, the cell-type table included, is injected through
# `sources`. The last block reads the shipped table.

library(data.table)

CTA <- "cg10000001"
CTB <- "cg10000002"
CT_COLS <- c("celltype_n", "celltype_direction", "celltype_cells",
             "celltype_conflict")

fx_ct_manifest <- function(cpg_id, target_gene) {
  data.table(cpg_id = cpg_id, target_gene = target_gene, array = "EPICv2",
             annotation_source = "Illumina_EPICv2", refgene_group = "TSS200")
}

fx_ct_measured <- function(cpg, gene, direction = 1) {
  data.table(cpg_id = cpg, target_gene = gene, tissue = "blood",
             direction = direction, tss_dist = 500)
}

fx_ct_table <- function() {
  data.table(cpg_id = c(CTA, CTA, CTB),
             target_gene = c("GENEA", "GENEB", "GENEC"),
             celltype_n = c(2L, 1L, 3L),
             celltype_direction = c(1L, -1L, NA_integer_),
             celltype_cells = c("T_cells|monocytes", "neutrophils",
                                "T_cells|monocytes|neutrophils"),
             celltype_conflict = c(FALSE, FALSE, TRUE))
}

fx_ct_sources <- function(celltype = fx_ct_table(), coupling = NULL) {
  s <- list(
    manifest = fx_ct_manifest(c(CTA, CTA, CTB, CTB),
                              c("GENEA", "GENEB", "GENEC", "GENED")),
    lookup   = NULL,
    measured = rbind(fx_ct_measured(CTA, "GENEA", 1),
                     fx_ct_measured(CTB, "GENEC", -1)),
    smr      = NULL,
    probe_qc = NULL)
  s["celltype"] <- list(celltype)
  s["coupling"] <- list(coupling)
  s
}

run_ct <- function(on, tissue = "blood", table = fx_ct_table()) {
  cpg_gene_pairs(c(CTA, CTB), tissue = tissue, universal = FALSE,
                 verbose = FALSE, celltype = on,
                 sources = fx_ct_sources(celltype = table))
}

test_that("the default object carries no celltype column and no attribute", {
  p <- run_ct(FALSE)
  expect_false(any(CT_COLS %in% names(p)))
  expect_null(attr(p, "celltype"))
})

test_that("celltype = TRUE adds four columns and changes nothing else", {
  p0 <- run_ct(FALSE)
  p1 <- run_ct(TRUE)
  expect_true(isTRUE(attr(p1, "celltype")))
  expect_identical(nrow(p0), nrow(p1))
  shared <- names(p0)
  expect_identical(setdiff(names(p1), shared), CT_COLS)
  expect_equal(as.data.frame(p1)[, shared], as.data.frame(p0)[, shared])
  i <- match("best_accuracy", names(p1))
  expect_identical(names(p1)[i + 1:4], CT_COLS)
})

test_that("values are matched on the pair, for usable and abstaining pairs", {
  p <- run_ct(TRUE)
  a <- p[p$target_gene == "GENEA", ]
  b <- p[p$target_gene == "GENEB", ]
  cc <- p[p$target_gene == "GENEC", ]
  d <- p[p$target_gene == "GENED", ]
  expect_true(a$usable)
  expect_identical(a$celltype_n, 2L)
  expect_identical(a$celltype_direction, 1L)
  expect_identical(a$celltype_cells, "T_cells|monocytes")
  expect_false(a$celltype_conflict)
  # GENEB has a manifest row only and abstains; the observation is still shown
  expect_false(b$usable)
  expect_identical(b$celltype_n, 1L)
  expect_identical(b$celltype_direction, -1L)
  # cell types disagree: no direction, conflict flagged
  expect_identical(cc$celltype_n, 3L)
  expect_true(is.na(cc$celltype_direction))
  expect_true(cc$celltype_conflict)
  # a pair the table does not hold
  expect_true(is.na(d$celltype_n))
  expect_true(is.na(d$celltype_direction))
  expect_true(is.na(d$celltype_cells))
  expect_true(is.na(d$celltype_conflict))
})

test_that("the cell-type sign never reaches best_direction", {
  # GENEA is measured +1; a table that says -1 must not move it
  tb <- fx_ct_table()
  tb[cpg_id == CTA & target_gene == "GENEA", celltype_direction := -1L]
  p <- run_ct(TRUE, table = tb)
  a <- p[p$target_gene == "GENEA", ]
  expect_identical(a$celltype_direction, -1L)
  expect_equal(a$best_direction, 1)
  expect_identical(a$best_evidence, run_ct(FALSE)[target_gene == "GENEA"]$best_evidence)
})

test_that("coupling and celltype can be asked for together", {
  cp <- data.table(cpg_id = CTA, target_gene = "GENEA",
                   coupling_score = 0.4, coupled_share = 0.8)
  p <- cpg_gene_pairs(c(CTA, CTB), universal = FALSE, verbose = FALSE,
                      coupling = TRUE, celltype = TRUE,
                      sources = fx_ct_sources(coupling = cp))
  i <- match("best_accuracy", names(p))
  expect_identical(names(p)[i + 1:6],
                   c("coupling_score", "coupled_share", CT_COLS))
  expect_equal(p[p$target_gene == "GENEA", ]$coupled_share, 0.8)
  expect_identical(p[p$target_gene == "GENEA", ]$celltype_n, 2L)
})

test_that("a missing table gives NA columns and a message, not an error", {
  expect_message(
    p <- cpg_gene_pairs(c(CTA, CTB), universal = FALSE, verbose = TRUE,
                        celltype = TRUE,
                        sources = fx_ct_sources(celltype = data.table())),
    "celltype_eqtms_blood is not available")
  expect_true(all(is.na(p$celltype_n)))
})

test_that("other tissues get NA: the table is for blood", {
  p <- run_ct(TRUE, tissue = "solid_tissue")
  expect_true(all(CT_COLS %in% names(p)))
  expect_true(all(is.na(p$celltype_n)))
})

test_that("the shipped table has the documented shape", {
  ct <- cpgdirection:::.cpgd_celltype_table()
  skip_if(is.null(ct), "celltype_eqtms_blood not available")
  expect_true(all(c("cpg_id", "target_gene", CT_COLS) %in% names(ct)))
  expect_identical(nrow(ct), 43086L)
  expect_false(anyDuplicated(ct[, c("cpg_id", "target_gene")]) > 0)
  expect_true(all(ct$celltype_n %in% 1:3))
  expect_identical(as.integer(table(ct$celltype_n)), c(34712L, 6465L, 1909L))
  expect_identical(sum(as.logical(ct$celltype_conflict)), 368L)
  expect_true(all(is.na(ct$celltype_direction) == as.logical(ct$celltype_conflict)))
  expect_true(all(ct$celltype_direction[!as.logical(ct$celltype_conflict)] %in% c(-1L, 1L)))
})
