# Pair-preserving API (2.4.0): automatic CpG -> gene target discovery and one
# direction/evidence record per CpG x gene pair.
#
# The package separates two questions that the one-row-per-CpG interfaces
# partly couple:
#   A. target discovery -- which gene or genes are plausible targets of this
#      CpG?
#   B. direction -- for a specific CpG x gene pair, what direction of
#      methylation-expression association is supported?
# cpg_gene_pairs() answers A by taking the UNION of every configured mapping
# source, then answers B separately for every resulting pair via
# .cpgd_resolve_pair_direction(). Nothing here collapses by cpg_id alone: the
# biological key is cpg_id + target_gene.

# priority used for choosing a pair's canonical spelling and mapping_primary;
# smaller is stronger biological meaning
.CPGD_MAPPING_PRIORITY <- c(
  measured_eQTM    = 1L,
  SMR              = 2L,
  tissue_lookup    = 3L,
  EPICv2_manifest  = 4L,
  distal_link      = 5L,
  brain_SMR        = 6L,
  tumour_eQTM      = 7L,
  input_annotation = 8L,
  requested_pair   = 9L)


#' All supported target genes and pair-specific directions for a set of CpGs
#'
#' The pair-preserving interface. Give it bare CpG identifiers and it first
#' discovers every plausible target gene automatically -- from the packaged
#' EPIC v2 manifest annotation, the tissue catalogue, directly measured eQTMs
#' and SMR (plus the brain layer on request, and any gene parsed from the
#' input) -- and then resolves direction and evidence separately for every
#' resulting CpG x gene pair. One row per supported pair.
#'
#' \strong{You do not have to supply genes.} \code{genes = NULL} means
#' auto-discover all supported targets; it never means "cannot calculate
#' direction" and it never forces a nearest-gene fallback. Supplying
#' \code{genes} is an optional restriction (\code{gene_mode = "filter"}) or an
#' explicit pair request (\code{gene_mode = "pairwise"}), never a requirement.
#'
#' @param cpgs Character vector of CpG identifiers, with or without suffixes
#'   (\code{"cg26261055"}, \code{"cg00645497_BC21_T1_CD38"}), a data.frame, or
#'   a file path -- the same input forms as
#'   \code{\link{cpg_expression_direction}}. Every input row is preserved:
#'   nothing is deduplicated by \code{cpg_id} alone.
#' @param genes Optional character vector of gene symbols. With the default
#'   \code{gene_mode = "filter"} it is a set: targets are auto-discovered
#'   first and then restricted to genes in this set (any length). With
#'   \code{gene_mode = "pairwise"} it must be the same length as \code{cpgs}
#'   and \code{cpgs[i]} x \code{genes[i]} are evaluated as explicit pairs.
#' @param tissue The tissue the question is about: it sets the order of the
#'   evidence ladder (sources ranked by their accuracy in that tissue; see
#'   \code{\link{cpg_expression_direction}}), the figures each call carries,
#'   the catalogue mapping layer and the \code{lookup_*} audit columns.
#'   Direction resolution still consults all three packaged catalogues.
#' @param gene_mode \code{"filter"} (default) or \code{"pairwise"}; see
#'   \code{genes}. The mode is never inferred from vector lengths -- state
#'   \code{"pairwise"} explicitly when you mean it.
#' @param annotation_mode How a gene parsed from an input suffix is used.
#'   \code{"augment"} (default): it is one more candidate target alongside the
#'   auto-discovered ones. \code{"strict"}: inputs that carry a suffix gene
#'   are restricted to their annotated gene(s); bare inputs still
#'   auto-discover.
#' @param include Which mapping sources contribute candidate targets. Any
#'   subset of \code{c("manifest", "lookup", "measured", "smr", "distal")};
#'   default the first four. \code{"distal"} is opt-in: it adds targets from
#'   the \code{\link{cpgd_distal_links}} layer (ENCODE-rE2G / scE2G
#'   enhancer-gene predictions and Human Cell Epigenome Atlas loops), which
#'   propose a gene on regulatory-element evidence rather than proximity. A
#'   distal link is a TARGET proposal with no sign; the pair's direction is
#'   still resolved by the evidence ladder, and the link's provenance is
#'   reported in \code{distal_sources}, \code{distal_n_biosamples},
#'   \code{distal_score_max} and \code{distal_biosamples}. The biosamples
#'   consulted follow \code{tissue}: blood-class biosamples for
#'   \code{tissue = "blood"}, all biosamples otherwise.
#' @param probe_qc How to treat CpGs whose probes are flagged as unreliable by
#'   the packaged QC table (\code{\link{cpgd_probe_qc}}: cross-hybridizing or
#'   degenerate mapping, SNP-contaminated extension base, unverified hg19
#'   position). \code{"exclude"} (default) drops CpGs whose \emph{every}
#'   replicate probe carries the general mask -- a probe that reads the wrong
#'   locus assigns methylation to the wrong gene, and no direction evidence
#'   can repair that. \code{"flag"} keeps them, marked in
#'   \code{probe_masked}/\code{probe_mask_reasons}. \code{"ignore"} skips QC
#'   entirely. Exclusions are reported and listed in
#'   \code{attr(result, "qc_excluded_cpgs")}.
#' @param include_brain Add brain SMR targets (\code{\link{cpgd_brain_directions}})
#'   to candidate discovery and report \code{brain_direction}/\code{brain_tier}
#'   per pair. Default \code{FALSE}: brain evidence is context-specific and is
#'   never mixed into a default peripheral run. Even when included, brain
#'   directions are reported alongside and never enter \code{best_direction},
#'   which is peripheral; use \code{\link{cpg_brain_bridge}} for the brain
#'   question.
#' @param include_onco Add the tumour eQTM consensus
#'   (\code{\link{cpgd_onco_eqtm}}; Onco-eQTM, 27 TCGA cancer types) as a
#'   candidate-discovery source, so that genes known only to the tumour
#'   layer become pairs (\code{mapping_source = "tumour_eQTM"}). Default
#'   \code{FALSE}. Independently of this switch, every pair reports
#'   \code{onco_direction}, \code{onco_tier}, \code{onco_n_cancers},
#'   \code{onco_sign_agreement}, \code{onco_median_r} and
#'   \code{onco_agreement} (tumour sign equals the peripheral
#'   \code{best_direction}; \code{NA} where either is missing or where the
#'   tumour sign IS the best direction), and tier O1 supplies
#'   \code{best_direction} as evidence \code{"onco_consensus"} when no
#'   measured, SMR S1/S2 or catalogue call exists for the pair -- see
#'   \code{\link{cpgd_onco_eqtm}} for the validation behind that rung.
#' @param direction_policy \code{"best"} (default) returns the pair-level
#'   best-evidence record with the standard audit columns.
#'   \code{"all_evidence"} additionally keeps every per-tissue catalogue and
#'   distance column.
#' @param universal Include the distance layer in pair-level resolution.
#'   Default \code{TRUE}; requires the Bioconductor annotation packages on
#'   first use, and degrades gracefully when unavailable.
#' @param sources Advanced/testing: a named list overriding packaged
#'   resources -- any of \code{manifest}, \code{lookup} (named list by tissue,
#'   or one table for \code{tissue}), \code{measured}, \code{smr},
#'   \code{brain}, \code{cpg_pos}, \code{gene_tss}, \code{distance_curves}.
#' @param verbose Emit the discovery summary with \code{message()}. Default
#'   \code{TRUE}.
#' @param age_group \code{"adult"} (default), \code{"child"} or \code{"any"}:
#'   which population the blood figures in \code{best_expected_accuracy}
#'   refer to (every source HELIX scores on 100+ pairs, not only SMR), as in
#'   \code{\link{cpg_expression_direction}}. \code{"child"} and
#'   \code{"any"} add \code{smr_child_blood_helix}. Directions, rungs and the
#'   pair set never change; \code{"adult"} equals the default.
#' @param require_detected With \code{age_group = "child"} only: SMR pairs
#'   whose \code{child_blood_helix} is not \code{"sig"} or \code{"nominal"}
#'   are removed before discovery and resolution, so they neither propose a
#'   target nor supply a direction; measured, catalogue, manifest and
#'   distance evidence are untouched. A message reports how many pairs were
#'   dropped. Ignored, with a warning, for any other \code{age_group}.
#' @param accuracy \code{"lower"} (default), \code{"median"} or
#'   \code{"contrast"}: which single number \code{best_accuracy} carries.
#'   \code{"lower"} and \code{"median"} are the lower bound of the source's
#'   95\% interval in the tissue (never below 0.5) or its point estimate, as
#'   in \code{\link{cpg_expression_direction}}: the probability that the sign
#'   is right for a pair that is coupled across people. \code{"contrast"}
#'   (blood only, off by default) answers a different question: when a CpG
#'   and its gene both differ between two groups, how often does the called
#'   sign match the direction the two moved, net of the contrast's own share
#'   of positive and negative pairs. It is read per pair from the table
#'   \code{contrast_accuracy_blood} (a file of the cpgdirectionData Zenodo
#'   record, doi:10.5281/zenodo.22225163, read from the directory named by
#'   \code{options(cpgdirection.data_dir = )}), is never below 0.5, and is
#'   0.5 (no weight) for a called pair the table does not hold. Directions,
#'   rungs, usability and the pair set are those of \code{"lower"}; only
#'   \code{best_accuracy} changes, and \code{best_expected_accuracy} keeps
#'   describing the across-people validation. For any other tissue the
#'   call falls back to \code{"lower"} with a message. Defaults to
#'   \code{getOption("cpgdirection.accuracy", "lower")}. See
#'   \code{\link{cpgd_accuracy_values}}.
#' @param coupling \code{FALSE} (default) or \code{TRUE}: add the reported
#'   columns \code{coupling_score} and \code{coupled_share}, which say how
#'   likely the pair is to be coupled at all. \code{best_accuracy} is the
#'   probability the sign is right given coupling; it says nothing about
#'   whether the CpG and the gene move together in the first place, and in
#'   most evidence classes most pairs do not. Blood only; every other tissue
#'   gets \code{NA}. Directions, rungs, accuracies and the pair set never
#'   change, and \code{FALSE} returns the object as before. Needs the table
#'   \code{coupling_scores_blood} (a file of the cpgdirectionData Zenodo
#'   record, doi:10.5281/zenodo.22225163) in the directory named by
#'   \code{options(cpgdirection.data_dir = )}; without it the columns are
#'   \code{NA} and a message says so.
#' @param celltype \code{FALSE} (default) or \code{TRUE}: add the reported
#'   columns \code{celltype_n}, \code{celltype_direction},
#'   \code{celltype_cells} and \code{celltype_conflict}, which say whether
#'   the pair is a significant cis eQTM inside purified adult blood cell
#'   types (BLUEPRINT monocytes, neutrophils and naive CD4 T cells) and with
#'   which sign. Whole-blood eQTMs mix regulation inside cells with
#'   differences in cell composition; a pair that holds inside a purified
#'   cell type is free of the second. Blood only; every other tissue gets
#'   \code{NA}. Directions, rungs, accuracies and the pair set never change,
#'   and \code{FALSE} returns the object as before.
#'
#' @return A \code{data.table} of class \code{cpgd_pairs}, one row per
#'   CpG x gene pair, with (among others):
#'   \describe{
#'     \item{input_id, input}{which submitted row(s) the CpG came from
#'       (\code{input_ids}/\code{inputs} collapse several)}
#'     \item{cpg_id, target_gene, pair_id}{the biological key}
#'     \item{mapping_sources, mapping_primary, mapping_strength}{how the gene
#'       entered the candidate set: \code{EPICv2_manifest},
#'       \code{tissue_lookup}, \code{measured_eQTM}, \code{SMR},
#'       \code{distal_link}, \code{brain_SMR}, \code{tumour_eQTM},
#'       \code{input_annotation}, \code{requested_pair} --
#'       plus \code{has_*} flags. Mapping provenance is deliberately distinct
#'       from direction evidence: manifest annotation says "Illumina annotates
#'       this CpG to this gene", not "this CpG regulates this gene"}
#'     \item{best_direction, best_evidence, best_confidence, direction_tier,
#'       probability_plus1}{the pair's direction record, resolved by the same
#'       evidence ladder as \code{cpg_expression_direction()}, strictly within
#'       \code{cpg_id + target_gene}}
#'     \item{best_expected_accuracy, best_accuracy}{what the direction is
#'       worth, in words and as one number: the probability the sign is right
#'       given coupling, by default the conservative end of its validation.
#'       A weighting engine (e.g. DMSA's expected-sign estimator) can use
#'       \code{best_direction * (2 * best_accuracy - 1)}; \code{NA} where the
#'       pair abstains. \code{attr(result, "accuracy")} records the choice}
#'     \item{coupling_score, coupled_share}{with \code{coupling = TRUE}, blood:
#'       \code{coupling_score} is the modelled probability that a child-blood
#'       scan of the size of HELIX finds the pair significant, from evidence
#'       that does not come from HELIX (SMR, distance to the gene start,
#'       measurement in other cohorts), cross-validated with whole genes
#'       held out. \code{coupled_share} is the estimated share of
#'       pairs at that score that carry a real association (Storey estimate,
#'       monotone in the score). A weighting engine can use
#'       \code{best_direction * (2 * best_accuracy - 1) * coupled_share}.
#'       Reported only: neither column enters the ladder. \code{NA} where the
#'       pair abstains or was not scored}
#'     \item{celltype_n, celltype_direction, celltype_cells,
#'       celltype_conflict}{with \code{celltype = TRUE}, blood:
#'       \code{celltype_n} is the number of purified adult cell types (1 to 3;
#'       monocytes, neutrophils, naive CD4 T cells of BLUEPRINT, 127 to 193
#'       donors each) in which the pair is a significant cis eQTM within
#'       250 kb, \code{celltype_cells} names them, and
#'       \code{celltype_direction} is the sign of the association there
#'       (\code{NA}, with \code{celltype_conflict = TRUE}, when cell types
#'       disagree). \code{NA} in \code{celltype_n} means the pair was not
#'       significant in any of the three or was not tested (beyond 250 kb, or
#'       the CpG or gene is absent from those data). Reported only: none of
#'       these columns enters the ladder, and they are filled whether or not
#'       the pair is usable}
#'     \item{usable, abstain_reason}{pair-specific: one gene of a CpG can be
#'       usable while another abstains. Where a pair is held only by a source
#'       that is not in the tissue's ladder, \code{abstain_reason} names that
#'       source (\code{best_evidence} keeps its class)}
#'     \item{n_targets_for_cpg, is_coeffect}{co-effect accounting}
#'     \item{smr_child_blood_helix}{with \code{age_group = "child"} or
#'       \code{"any"}: HELIX child-blood detection of the pair's SMR row
#'       (\code{sig}, \code{nominal}, \code{null}, \code{untested}; \code{NA}
#'       where the pair has no SMR row)}
#'   }
#'
#' @section Pair invariance:
#' For a fixed pair the direction record does not depend on how the gene
#' entered the candidate set. \code{cpg_gene_pairs("cg26261055")} (manifest
#' discovers CRHBP), \code{cpg_gene_pairs("cg26261055_CRHBP")} (suffix
#' supplies it) and \code{cpg_gene_pairs("cg26261055", genes = "CRHBP",
#' gene_mode = "pairwise")} return the same \code{best_direction},
#' \code{best_evidence} and confidence for cg26261055 x CRHBP; only the
#' mapping provenance differs.
#'
#' @section Co-effects:
#' A CpG may legitimately have opposite directions for different target genes;
#' both rows are retained and there is no single CpG-level direction.
#' Abstention is likewise pair-specific.
#'
#' @examples
#' # hermetic demonstration with injected fixture sources (fast, no data):
#' fx <- data.frame(cpg_id = "cg10000001", target_gene = "GENEA",
#'                  array = "EPICv2", annotation_source = "Illumina_EPICv2",
#'                  refgene_group = "TSS200")
#' p <- cpg_gene_pairs("cg10000001", universal = FALSE, verbose = FALSE,
#'                     sources = list(manifest = fx, lookup = NULL,
#'                                    measured = NULL, smr = NULL,
#'                                    probe_qc = NULL))
#' p[, c("cpg_id", "target_gene", "mapping_primary", "best_evidence"),
#'   with = FALSE]
#'
#' if (cpgd_has_data("lookup_blood_hg19")) {
#' # real resources: bare CpGs, targets discovered automatically
#' p <- cpg_gene_pairs(c("cg26261055", "cg06495038", "cg26196496"))
#'
#' # DMSA-style use: discovered targets restricted to a gene set
#' p <- cpg_gene_pairs(c("cg26261055", "cg06495038"),
#'                     genes = c("CRHBP", "F2RL1"),
#'                     gene_mode = "filter")
#' }
#' @export
cpg_gene_pairs <- function(cpgs,
                           genes = NULL,
                           tissue = c("blood", "nasal_epithelium", "solid_tissue"),
                           gene_mode = c("filter", "pairwise"),
                           annotation_mode = c("augment", "strict"),
                           include = c("manifest", "lookup", "measured", "smr"),
                           include_brain = FALSE,
                           include_onco = FALSE,
                           probe_qc = c("exclude", "flag", "ignore"),
                           direction_policy = c("best", "all_evidence"),
                           universal = TRUE,
                           sources = NULL,
                           verbose = TRUE,
                           age_group = c("adult", "child", "any"),
                           require_detected = FALSE,
                           accuracy = getOption("cpgdirection.accuracy", "lower"),
                           coupling = FALSE,
                           celltype = FALSE) {

  tissue <- match.arg(tissue, CPGD_TISSUES)
  age_group <- match.arg(age_group)
  require_detected <- .cpgd_require_detected(age_group, require_detected)
  accuracy <- .cpgd_accuracy_arg(accuracy, contrast = TRUE)
  # "contrast" resolves exactly as "lower" does and replaces the one number
  # at the end, so nothing upstream can depend on it
  want_contrast <- identical(accuracy, "contrast")
  if (want_contrast) accuracy <- "lower"
  gene_mode <- match.arg(gene_mode)
  annotation_mode <- match.arg(annotation_mode)
  probe_qc <- match.arg(probe_qc)
  direction_policy <- match.arg(direction_policy)
  include <- match.arg(include,
                       c("manifest", "lookup", "measured", "smr", "distal"),
                       several.ok = TRUE)

  if (gene_mode == "pairwise" && is.null(genes)) {
    stop("gene_mode = \"pairwise\" needs `genes`, one per element of `cpgs`.",
         call. = FALSE)
  }

  # Every parsed row survives: the pair workflow never deduplicates by cpg_id
  # alone (that would fold cg123_GENE_A and cg123_GENE_B into one row).
  q <- .cpgd_parse_input(cpgs,
                         genes = if (gene_mode == "pairwise") genes else NULL,
                         dedupe = FALSE)
  if (!nrow(q)) {
    stop("No valid CpG identifiers found in the input. Identifiers must ",
         "contain 'cg' followed by at least six digits. ",
         "Use cpgd_parse_check() to see what the parser extracted.",
         call. = FALSE)
  }
  n_submitted <- attr(q, "n_raw")
  u <- unique(q$cpg_id)

  # ---- probe QC: a probe that reads the wrong locus assigns methylation to
  # the wrong gene entirely, a failure no downstream direction evidence can
  # repair. By default CpGs whose EVERY replicate probe carries the general
  # mask are excluded; probe_qc = "flag" keeps them marked instead. ---------
  QC <- NULL
  qc_excluded <- character(0)
  if (probe_qc != "ignore") {
    QC <- .cpgd_source_table(sources, "probe_qc", cpgd_probe_qc)
    if (!is.null(QC) && nrow(QC)) {
      # qc_exclude (present from 2.5.0 tables that integrate the Garvan
      # cross-hybridization evidence) is the combined exclusion criterion;
      # older tables fall back to the Zhou mask alone
      bad <- if ("qc_exclude" %in% names(QC)) {
        unique(QC$cpg_id[QC$qc_exclude %in% TRUE])
      } else {
        unique(QC$cpg_id[QC$masked_general %in% TRUE])
      }
      if (probe_qc == "exclude") {
        qc_excluded <- intersect(u, bad)
        if (length(qc_excluded)) {
          u <- setdiff(u, qc_excluded)
          q <- q[!q$cpg_id %chin% qc_excluded, ]
          message(length(qc_excluded), " CpG(s) excluded as unreliable ",
                  "probes (all replicates flagged by the probe QC mask: ",
                  "cross-hybridizing/degenerate mapping/SNP-contaminated). ",
                  "Use probe_qc = \"flag\" to keep them, marked.")
        }
        if (!nrow(q)) {
          warning("Every submitted CpG was excluded by probe QC. ",
                  "Re-run with probe_qc = \"flag\" to inspect them.",
                  call. = FALSE)
          empty <- data.table::data.table(cpg_id = character(0),
                                          target_gene = character(0))
          data.table::setattr(empty, "qc_excluded_cpgs", qc_excluded)
          data.table::setattr(empty, "class", c("cpgd_pairs", class(empty)))
          return(invisible(empty))
        }
      }
    } else if (verbose) {
      message("probe QC table unavailable; probe reliability not checked.")
    }
  }

  # ---- age_group = "child", require_detected = TRUE: only SMR pairs that
  # HELIX child blood detected (sig or nominal) stay in the SMR layer. The
  # filtered table is handed to discovery AND to the pair resolver through
  # `sources`, so a dropped pair can neither propose a target nor supply a
  # direction. Nothing but the SMR layer is filtered. -----------------------
  if (!identical(age_group, "adult")) {
    S0 <- .cpgd_source_table(sources, "smr", .cpgd_smr_table)
    require_detected <- .cpgd_check_child_column(S0, age_group, require_detected)
  }
  if (isTRUE(require_detected)) {
    if (!is.null(S0) && nrow(S0)) {
      keep <- .cpgd_smr_child(S0) %in% CPGD_CHILD_DETECTED
      message(sprintf(paste0("require_detected: %s SMR pair(s) for these CpGs ",
                             "dropped (child_blood_helix not sig/nominal); ",
                             "measured, catalogue and manifest evidence unaffected."),
                      format(sum(!keep & S0$cpg_id %chin% u), big.mark = ",")))
      if (is.null(sources)) sources <- list()
      sources$smr <- S0[keep]
    }
  }

  # ---- candidate discovery: the union of every configured mapping source --
  cand <- list()
  src_counts <- c(manifest = NA_integer_, lookup = NA_integer_,
                  measured = NA_integer_, smr = NA_integer_,
                  distal = NA_integer_, brain = NA_integer_,
                  onco = NA_integer_, input = NA_integer_)
  # gene symbols known to any loaded source, dash-normalised; used to decide
  # whether a compound parsed tail ("LINC02210_CRHR1") is itself a gene or a
  # parsing artefact
  known_gkeys <- character(0)

  T_man <- if ("manifest" %in% include)
    .cpgd_source_table(sources, "manifest", cpgd_manifest_genes) else NULL
  if ("manifest" %in% include) {
    if (!is.null(T_man) && nrow(T_man)) {
      known_gkeys <- c(known_gkeys,
                       gsub("_", "-", toupper(unique(T_man$target_gene))))
      mm <- T_man[get("cpg_id") %chin% u,
                  c("cpg_id", "target_gene"), with = FALSE]
      src_counts["manifest"] <- nrow(mm)
      if (nrow(mm)) cand$manifest <- mm[, "mapping_source" := "EPICv2_manifest"]
    } else if (verbose) {
      message("EPIC v2 manifest annotation unavailable; ",
              "manifest targets not discovered.")
    }
  }
  if ("lookup" %in% include) {
    L <- .cpgd_source_lookup(sources, tissue, selected = tissue)
    if (!is.null(L) && nrow(L)) {
      known_gkeys <- c(known_gkeys,
                       gsub("_", "-", toupper(unique(L$target_gene))))
      ll <- L[get("cpg_id") %chin% u & !is.na(get("target_gene")),
              c("cpg_id", "target_gene"), with = FALSE]
      src_counts["lookup"] <- nrow(unique(ll))
      if (nrow(ll)) cand$lookup <- ll[, "mapping_source" := "tissue_lookup"]
    }
  }
  if ("measured" %in% include) {
    Me <- .cpgd_source_table(sources, "measured", cpgd_measured_eqtms)
    if (!is.null(Me) && nrow(Me)) {
      known_gkeys <- c(known_gkeys,
                       gsub("_", "-", toupper(unique(Me$target_gene))))
      mm <- Me[get("cpg_id") %chin% u,
               c("cpg_id", "target_gene"), with = FALSE]
      src_counts["measured"] <- nrow(unique(mm))
      if (nrow(mm)) cand$measured <- mm[, "mapping_source" := "measured_eQTM"]
    }
  }
  if ("smr" %in% include) {
    S <- .cpgd_source_table(sources, "smr", .cpgd_smr_table)
    if (!is.null(S) && nrow(S)) {
      known_gkeys <- c(known_gkeys,
                       gsub("_", "-", toupper(unique(S$target_gene))))
      ss <- S[get("cpg_id") %chin% u,
              c("cpg_id", "target_gene"), with = FALSE]
      src_counts["smr"] <- nrow(unique(ss))
      if (nrow(ss)) cand$smr <- ss[, "mapping_source" := "SMR"]
    }
  }
  if (isTRUE(include_brain)) {
    B <- .cpgd_source_table(sources, "brain", cpgd_brain_directions)
    if (!is.null(B) && nrow(B)) {
      known_gkeys <- c(known_gkeys,
                       gsub("_", "-", toupper(unique(B$target_gene))))
      bb <- B[get("cpg_id") %chin% u,
              c("cpg_id", "target_gene"), with = FALSE]
      src_counts["brain"] <- nrow(unique(bb))
      if (nrow(bb)) cand$brain <- bb[, "mapping_source" := "brain_SMR"]
    }
  }
  # Distal links: a regulatory element containing the CpG is predicted or
  # observed to contact the gene. Opt-in, and consulted per tissue class so a
  # blood question is not answered with an islet enhancer map. These are
  # target proposals, not annotation: they never raise n_annotation_sources.
  dist_summary <- NULL
  if ("distal" %in% include) {
    D <- .cpgd_source_table(sources, "distal", cpgd_distal_links)
    if (!is.null(D) && nrow(D)) {
      tc <- if (identical(tissue, "blood")) "blood" else NULL
      dist_summary <- .cpgd_distal_summary(D, u, tissue_class = tc)
      if (!nrow(dist_summary) && !is.null(tc)) {
        # no blood-class biosample in the layer: fall back to everything,
        # and say so in the biosample column rather than silently
        dist_summary <- .cpgd_distal_summary(D, u, tissue_class = NULL)
      }
      known_gkeys <- c(known_gkeys,
                       gsub("_", "-", toupper(unique(D$target_gene))))
      dd <- dist_summary[, c("cpg_id", "target_gene"), with = FALSE]
      src_counts["distal"] <- nrow(unique(dd))
      if (nrow(dd)) cand$distal <- dd[, "mapping_source" := "distal_link"]
    } else if (verbose) {
      message("distal_links layer unavailable; distal targets not discovered.")
    }
  }
  if (isTRUE(include_onco)) {
    O <- .cpgd_source_table(sources, "onco", cpgd_onco_eqtm)
    if (!is.null(O) && nrow(O)) {
      known_gkeys <- c(known_gkeys,
                       gsub("_", "-", toupper(unique(O$target_gene))))
      oo <- O[get("cpg_id") %chin% u,
              c("cpg_id", "target_gene"), with = FALSE]
      src_counts["onco"] <- nrow(unique(oo))
      if (nrow(oo)) cand$onco <- oo[, "mapping_source" := "tumour_eQTM"]
    }
  }
  known_gkeys <- unique(known_gkeys)

  # input/parsed annotation: provenance, not an exclusive target
  ig <- .cpgd_input_gene_pairs(q, known_gkeys = known_gkeys,
                               pairwise = gene_mode == "pairwise")
  if (!is.null(ig) && nrow(ig)) {
    src_counts["input"] <- nrow(unique(ig[, c("cpg_id", "target_gene"), with = FALSE]))
    cand$input <- ig[, "mapping_source" :=
                       if (gene_mode == "pairwise") "requested_pair"
                       else "input_annotation"]
  }

  cand <- data.table::rbindlist(cand, use.names = TRUE, fill = TRUE)
  if (!nrow(cand)) {
    warning("No target gene was found from the EPIC-v2 manifest, packaged ",
            "catalogue, measured eQTM, SMR, or other enabled mapping ",
            "resources for any submitted CpG. You may supply an explicit ",
            "gene hypothesis with gene_mode = \"pairwise\".", call. = FALSE)
    empty <- data.table::data.table(cpg_id = character(0),
                                    target_gene = character(0))
    data.table::setattr(empty, "class", c("cpgd_pairs", class(empty)))
    return(invisible(empty))
  }
  cand[, "target_gene" := toupper(trimws(as.character(get("target_gene"))))]
  cand <- cand[!is.na(get("target_gene")) & nzchar(get("target_gene"))]
  cand[, ".gkey" := gsub("_", "-", get("target_gene"))]

  # ---- pair table: canonical spelling + full mapping provenance -----------
  cand[, ".pri" := .CPGD_MAPPING_PRIORITY[get("mapping_source")]]
  data.table::setorderv(cand, c("cpg_id", ".gkey", ".pri"))
  pairs <- cand[, list(
    target_gene = get("target_gene")[1L],
    mapping_sources = paste(unique(get("mapping_source")), collapse = ";"),
    mapping_primary = get("mapping_source")[1L],
    has_manifest         = any(get("mapping_source") == "EPICv2_manifest"),
    has_lookup           = any(get("mapping_source") == "tissue_lookup"),
    has_measured_eqtm    = any(get("mapping_source") == "measured_eQTM"),
    has_smr              = any(get("mapping_source") == "SMR"),
    has_brain            = any(get("mapping_source") == "brain_SMR"),
    has_distal           = any(get("mapping_source") == "distal_link"),
    has_onco             = any(get("mapping_source") == "tumour_eQTM"),
    has_input_annotation = any(get("mapping_source") %in%
                                 c("input_annotation", "requested_pair"))),
    by = c("cpg_id", ".gkey")]
  pairs[, "mapping_strength" := data.table::fcase(
    get("has_measured_eqtm"), "measured",
    get("has_smr"), "genetic_instrument",
    get("has_lookup"), "catalogue_model",
    default = "annotation")]

  # Discovery is judged BEFORE any gene restriction: a CpG whose targets are
  # later removed by `genes=` was discovered, not unmapped, and must not be
  # reported as having no target.
  discovered_cpgs <- unique(pairs$cpg_id)

  # ---- annotation_mode = "strict": an input that names a gene is restricted
  # to its annotated gene(s); bare inputs still auto-discover ---------------
  if (annotation_mode == "strict" && !is.null(ig) && nrow(ig)) {
    allowed <- unique(ig[, c("cpg_id", ".gkey"), with = FALSE])
    annotated_cpgs <- unique(allowed$cpg_id)
    in_allowed <- paste0(pairs$cpg_id, "\r", pairs$.gkey) %chin%
      paste0(allowed$cpg_id, "\r", allowed$.gkey)
    pairs <- pairs[!(get("cpg_id") %chin% annotated_cpgs) | in_allowed]
  }

  # ---- gene_mode ----------------------------------------------------------
  if (gene_mode == "pairwise") {
    # exactly the requested pairs, in request order; provenance from the union
    reqp <- unique(ig[, c("cpg_id", ".gkey", "target_gene"), with = FALSE])
    pairs <- pairs[reqp[, c("cpg_id", ".gkey"), with = FALSE],
                   on = c("cpg_id", ".gkey"), nomatch = NULL]
  } else if (!is.null(genes)) {
    fset <- unique(gsub("_", "-", toupper(trimws(as.character(genes)))))
    pairs <- pairs[get(".gkey") %chin% fset]
  }

  if (!nrow(pairs)) {
    warning("Target discovery succeeded but no pair survived the gene ",
            "restriction. Check the supplied `genes` against the discovered ",
            "targets (run again with genes = NULL to see them).",
            call. = FALSE)
    empty <- data.table::data.table(cpg_id = character(0),
                                    target_gene = character(0))
    data.table::setattr(empty, "class", c("cpgd_pairs", class(empty)))
    return(invisible(empty))
  }

  # ---- direction, resolved WITHIN each pair -------------------------------
  res <- .cpgd_resolve_pair_direction(
    pairs[, c("cpg_id", "target_gene"), with = FALSE],
    tissue = tissue, sources = sources, universal = universal,
    age_group = age_group, accuracy = accuracy)
  res[, ".gkey" := gsub("_", "-", toupper(get("target_gene")))]
  out <- merge(pairs, res[, setdiff(names(res), "target_gene"), with = FALSE],
               by = c("cpg_id", ".gkey"), all.x = TRUE, sort = FALSE)

  # brain audit columns, only when explicitly requested
  if (isTRUE(include_brain)) {
    B <- .cpgd_source_table(sources, "brain", cpgd_brain_directions)
    if (!is.null(B) && nrow(B)) {
      BB <- data.table::as.data.table(B)
      BB <- BB[, list(cpg_id = get("cpg_id"),
                      .gkey = gsub("_", "-", toupper(get("target_gene"))),
                      brain_direction = as.numeric(get("direction")),
                      brain_tier = as.character(get("tier")))]
      BB <- unique(BB, by = c("cpg_id", ".gkey"))
      out <- merge(out, BB, by = c("cpg_id", ".gkey"), all.x = TRUE, sort = FALSE)
    } else {
      out[, c("brain_direction", "brain_tier") := list(NA_real_, NA_character_)]
    }
  }

  # distal provenance columns, only when distal discovery was on
  if ("distal" %in% include) {
    if (!is.null(dist_summary) && nrow(dist_summary)) {
      DS <- dist_summary[, setdiff(names(dist_summary), "target_gene"), with = FALSE]
      out <- merge(out, DS, by = c("cpg_id", ".gkey"), all.x = TRUE, sort = FALSE)
    } else {
      out[, c("distal_sources", "distal_n_biosamples", "distal_score_max",
              "distal_biosamples") :=
            list(NA_character_, NA_integer_, NA_real_, NA_character_)]
    }
  }

  # tumour columns (onco_direction, onco_tier, onco_n_cancers,
  # onco_sign_agreement, onco_median_r, onco_agreement) come from the pair
  # resolver on every run since 2.99.7: the layer is always reported, O1 may
  # supply best_direction, and include_onco only governs whether tumour-only
  # TARGETS enter the candidate set.

  # ---- input provenance: trace every pair back to submitted rows ----------
  inp <- q[, list(
    input_id  = get("input_id")[1L],
    input     = get("input")[1L],
    input_ids = paste(get("input_id"), collapse = ";"),
    inputs    = paste(get("input"), collapse = ";")),
    by = "cpg_id"]
  out <- merge(out, inp, by = "cpg_id", all.x = TRUE, sort = FALSE)

  out[, "pair_id" := paste0(get("cpg_id"), "|", get("target_gene"))]
  out[, "n_targets_for_cpg" := .N, by = "cpg_id"]
  out[, "is_coeffect" := get("n_targets_for_cpg") > 1L]
  out[, ".gkey" := NULL]

  # ---- probe QC columns on the surviving rows -----------------------------
  if (probe_qc != "ignore" && !is.null(QC) && nrow(QC)) {
    qcj <- data.table::as.data.table(QC)[, intersect(
      c("cpg_id", "masked_general", "masked_partial", "mask_reasons",
        "cross_hybridizing", "mapping_flagged", "pos_hg19_verified"),
      names(QC)), with = FALSE]
    qcj <- unique(qcj, by = "cpg_id")
    data.table::setnames(
      qcj,
      old = c("masked_general", "masked_partial", "mask_reasons"),
      new = c("probe_masked", "probe_masked_partial", "probe_mask_reasons"),
      skip_absent = TRUE)
    out <- merge(out, qcj, by = "cpg_id", all.x = TRUE, sort = FALSE)
    if ("probe_masked" %in% names(out)) {
      data.table::set(out, which(is.na(out$probe_masked)), "probe_masked", FALSE)
    }
    if ("probe_masked_partial" %in% names(out)) {
      data.table::set(out, which(is.na(out$probe_masked_partial)),
                      "probe_masked_partial", FALSE)
    }
  }

  # ---- CpGs with no discovered target: visible, never silent --------------
  unmapped <- setdiff(u, discovered_cpgs)
  if (length(unmapped)) {
    warning(length(unmapped), " CpG(s) had no target gene from the EPIC-v2 ",
            "manifest, packaged catalogue, measured eQTM, SMR, or other ",
            "enabled mapping resources: ",
            paste(utils::head(unmapped, 5), collapse = ", "),
            if (length(unmapped) > 5) ", ..." else "",
            ". You may supply an explicit gene hypothesis with ",
            "gene_mode = \"pairwise\".", call. = FALSE)
  }

  # ---- accuracy = "contrast": best_accuracy re-read per pair from the
  # contrast table; every other column is that of accuracy = "lower". -------
  if (want_contrast) {
    ca <- .cpgd_apply_contrast_accuracy(out, tissue, sources, verbose)
    out <- ca$out
    if (isTRUE(ca$applied)) accuracy <- "contrast"
  }

  # ---- coupling = TRUE: two reported columns, joined strictly within
  # cpg_id + target_gene. Nothing above reads them, so direction, rung,
  # accuracy and the pair set are those of coupling = FALSE. ----------------
  if (isTRUE(coupling)) {
    out <- .cpgd_add_coupling(out, tissue, sources, verbose)
  }
  # ---- celltype = TRUE: four reported columns from the within-cell-type
  # eQTM table, joined the same way and with the same guarantee. -----------
  if (isTRUE(celltype)) {
    out <- .cpgd_add_celltype(out, tissue, sources, verbose)
  }

  # ---- column order and policy -------------------------------------------
  core <- c("input_id", "input", "cpg_id", "target_gene", "pair_id",
            "mapping_sources", "mapping_primary", "mapping_strength",
            "best_direction", "best_evidence", "best_rung", "best_confidence",
            "direction_tier", "probability_plus1", "best_expected_accuracy",
            "best_accuracy", "coupling_score", "coupled_share",
            "celltype_n", "celltype_direction", "celltype_cells",
            "celltype_conflict",
            "usable", "abstain_reason",
            "n_targets_for_cpg", "is_coeffect",
            "has_manifest", "has_lookup", "has_measured_eqtm", "has_smr",
            "has_brain", "has_distal", "has_onco", "has_input_annotation",
            "measured_direction", "measured_tissues",
            "measured_n_cohorts", "measured_cohort_agreement",
            "lookup_direction", "lookup_probability_plus1",
            "lookup_confidence", "lookup_evidence_tier",
            "n_tissues_calling", "tissue_agreement",
            "smr_direction", "smr_tier", "p_SMR", "n_instruments",
            "instrument_agreement", "p_HEIDI", "heidi_status",
            "smr_rung", "smr_replication", "smr_outcome", "smr_accuracy",
            "smr_child_blood_helix",
            "abs_dist", "p_universal", "dir_universal", "dist_unanimous",
            "brain_direction", "brain_tier",
            "distal_sources", "distal_n_biosamples", "distal_score_max",
            "distal_biosamples",
            "onco_direction", "onco_tier", "onco_n_cancers",
            "onco_sign_agreement", "onco_median_r", "onco_agreement",
            "probe_masked", "probe_masked_partial", "probe_mask_reasons",
            "cross_hybridizing", "mapping_flagged", "pos_hg19_verified",
            "input_ids", "inputs")
  extra <- c(paste0("cat_dir_",  c("blood", "nasal", "solid")),
             paste0("cat_conf_", c("blood", "nasal", "solid")),
             paste0("cat_tier_", c("blood", "nasal", "solid")),
             paste0("cat_prob_", c("blood", "nasal", "solid")),
             paste0("cat_status_", c("blood", "nasal", "solid")),
             "dist_dir_blood", "dist_dir_nasal", "dist_dir_solid")
  keep <- if (direction_policy == "all_evidence") c(core, extra) else core
  drop <- setdiff(names(out), keep)
  if (direction_policy != "all_evidence" && length(drop)) {
    out[, (drop) := NULL]
  }
  data.table::setcolorder(out, intersect(keep, names(out)))
  data.table::setorderv(out, c("input_id", "cpg_id", "target_gene"),
                        na.last = TRUE)

  data.table::setattr(out, "n_submitted", n_submitted)
  data.table::setattr(out, "n_unique_cpgs", length(u))
  data.table::setattr(out, "n_unmapped", length(unmapped))
  data.table::setattr(out, "unmapped_cpgs", unmapped)
  data.table::setattr(out, "source_counts", src_counts)
  data.table::setattr(out, "tissue", tissue)
  data.table::setattr(out, "gene_mode", gene_mode)
  data.table::setattr(out, "probe_qc", probe_qc)
  data.table::setattr(out, "qc_excluded_cpgs", qc_excluded)
  # set only off the adult default, so the default object is unchanged
  if (!identical(age_group, "adult")) data.table::setattr(out, "age_group", age_group)
  data.table::setattr(out, "accuracy", accuracy)
  # set only when asked for, so the default object is unchanged
  if (isTRUE(coupling)) data.table::setattr(out, "coupling", TRUE)
  if (isTRUE(celltype)) data.table::setattr(out, "celltype", TRUE)
  data.table::setattr(out, "class", c("cpgd_pairs", class(out)))
  if (isTRUE(verbose)) .cpgd_message_print(out)
  invisible(out)
}


# The contrast-accuracy table (blood): cpg_id, target_gene,
# contrast_accuracy. Built by tools/build_contrast_accuracy.R from purified
# blood cell contrasts; served from options(cpgdirection.data_dir = ) only.
.cpgd_contrast_accuracy_table <- function() {
  .cpgd_data("contrast_accuracy_blood", required = FALSE)
}

# accuracy = "contrast": replaces best_accuracy of the called pairs by the
# per-pair contrast figure (never below 0.5; 0.5 where the table has no row,
# so every called direction still carries a weight). Lookup on the pair key,
# no merge: row order and every other column stay exactly as they were. An
# explicit request that cannot be honoured stops; another tissue falls back.
.cpgd_apply_contrast_accuracy <- function(out, tissue, sources = NULL,
                                          verbose = TRUE) {
  if (!identical(tissue, "blood")) {
    message("accuracy = \"contrast\" exists for blood only; best_accuracy is ",
            "the \"lower\" figure for tissue = \"", tissue, "\".")
    return(list(out = out, applied = FALSE))
  }
  CA <- .cpgd_source_table(sources, "contrast_accuracy",
                           .cpgd_contrast_accuracy_table)
  need <- c("cpg_id", "target_gene", "contrast_accuracy")
  if (is.null(CA) || !nrow(CA) || !all(need %in% names(CA))) {
    stop("accuracy = \"contrast\" needs the table contrast_accuracy_blood ",
         "(columns cpg_id, target_gene, contrast_accuracy) in the directory ",
         "named by options(cpgdirection.data_dir = ).", call. = FALSE)
  }
  if (nrow(out) && "best_accuracy" %in% names(out)) {
    k <- match(paste(out$cpg_id, toupper(out$target_gene), sep = "\r"),
               paste(CA$cpg_id, toupper(CA$target_gene), sep = "\r"))
    called <- !is.na(out$best_accuracy)
    v <- as.numeric(CA$contrast_accuracy[k])
    v[!is.finite(v)] <- 0.5
    v <- pmin(pmax(v, 0.5), 1)
    acc <- out$best_accuracy
    acc[called] <- v[called]
    data.table::set(out, j = "best_accuracy", value = acc)
    if (isTRUE(verbose)) {
      message(sprintf(paste0("accuracy = \"contrast\": %s of %s called pair(s) ",
                             "found in the table; %s carry more than 0.5 ",
                             "(median of those %.2f)."),
                      format(sum(called & !is.na(k)), big.mark = ","),
                      format(sum(called), big.mark = ","),
                      format(sum(called & v > 0.5), big.mark = ","),
                      if (any(called & v > 0.5)) stats::median(v[called & v > 0.5]) else NA_real_))
    }
  }
  list(out = out, applied = TRUE)
}


# The coupling table (blood): cpg_id, target_gene, coupling_score,
# coupled_share. Served from options(cpgdirection.data_dir = ) only; it is not
# a cpgdirectionData resource yet, so the thin build returns NULL.
.cpgd_coupling_table <- function() {
  .cpgd_data("coupling_scores_blood", required = FALSE)
}

# Adds coupling_score and coupled_share to a pair table by reference-safe
# lookup (match on the pair key, no merge, so row order and every other
# column stay exactly as they were). Abstaining pairs get NA: a coupling
# value without a direction has nothing to weight.
.cpgd_add_coupling <- function(out, tissue, sources = NULL, verbose = TRUE) {
  cs <- rep(NA_real_, nrow(out))
  sh <- rep(NA_real_, nrow(out))
  if (!identical(tissue, "blood")) {
    if (isTRUE(verbose)) {
      message("coupling: scores exist for blood only; coupling_score and ",
              "coupled_share are NA for tissue = \"", tissue, "\".")
    }
  } else {
    CP <- .cpgd_source_table(sources, "coupling", .cpgd_coupling_table)
    need <- c("cpg_id", "target_gene", "coupling_score", "coupled_share")
    if (is.null(CP) || !nrow(CP) || !all(need %in% names(CP))) {
      if (isTRUE(verbose)) {
        message("coupling: the table coupling_scores_blood is not available ",
                "(put it in the directory named by ",
                "options(cpgdirection.data_dir = )); coupling_score and ",
                "coupled_share are NA.")
      }
    } else if (nrow(out)) {
      k <- match(paste(out$cpg_id, toupper(out$target_gene), sep = "\r"),
                 paste(CP$cpg_id, toupper(CP$target_gene), sep = "\r"))
      ok <- !is.na(k) & out$usable %in% TRUE
      cs[ok] <- as.numeric(CP$coupling_score[k[ok]])
      sh[ok] <- as.numeric(CP$coupled_share[k[ok]])
      if (isTRUE(verbose)) {
        message(sprintf(paste0("coupling: %s of %s usable pair(s) scored; ",
                               "median coupled share %.2f."),
                        format(sum(ok), big.mark = ","),
                        format(sum(out$usable %in% TRUE), big.mark = ","),
                        if (any(ok)) stats::median(sh[ok]) else NA_real_))
      }
    }
  }
  data.table::set(out, j = "coupling_score", value = cs)
  data.table::set(out, j = "coupled_share", value = sh)
  out
}


# The genes the input itself carries (suffix-parsed or supplied pairwise), as
# candidate pairs.
#
# The parser extracts two candidates per input: the full tail after the cg
# token ("LINC02210_CRHR1", but also artefacts like "T1_CD38" from panel
# column names) and its last token ("CRHR1", "CD38"). The last token is always
# kept -- an unknown symbol there is a user hypothesis and costs at most a
# no-evidence row, while dropping it would cost a co-effect. The compound full
# form is kept only when it differs from the last token AND matches a gene
# some loaded source actually knows (dash/underscore-insensitively), because
# an unknown compound is overwhelmingly a parsing artefact of the panel
# naming, not a gene. Pairwise-supplied genes are the caller's explicit
# request and are always kept verbatim.
.cpgd_input_gene_pairs <- function(q, known_gkeys = character(0),
                                   pairwise = FALSE) {
  d <- q[!is.na(q$given_gene) | !is.na(q$given_gene2), ]
  if (!nrow(d)) return(NULL)

  g1 <- toupper(trimws(as.character(d$given_gene)))
  g2 <- toupper(trimws(as.character(d$given_gene2)))
  keep1 <- !is.na(g1) & nzchar(g1) &
    (isTRUE(pairwise) |
       is.na(g2) | g1 == g2 |
       gsub("_", "-", g1) %chin% known_gkeys)
  keep2 <- !is.na(g2) & nzchar(g2) & (is.na(g1) | g2 != g1 | !keep1)

  long <- data.table::rbindlist(list(
    data.table::data.table(cpg_id = d$cpg_id[keep1], target_gene = g1[keep1]),
    data.table::data.table(cpg_id = d$cpg_id[keep2], target_gene = g2[keep2])))
  long <- unique(long[!is.na(get("target_gene")) & nzchar(get("target_gene"))])
  if (!nrow(long)) return(NULL)
  long[, ".gkey" := gsub("_", "-", get("target_gene"))]
  long
}


#' @export
print.cpgd_pairs <- function(x, ...) {
  # A copy can lose the discovery attributes, and a column subset keeps them
  # but drops the columns the summary counts; either would print misleading
  # zeros. Show those as plain tables instead.
  if (is.null(attr(x, "n_submitted")) ||
      !all(c("cpg_id", "target_gene", "pair_id") %in% names(x))) {
    return(print(data.table::as.data.table(unclass(x)), ...))
  }
  n_sub <- attr(x, "n_submitted")
  n_cpg <- attr(x, "n_unique_cpgs")
  sc <- attr(x, "source_counts")
  cat("\ncpgdirection automatic CpG-gene discovery\n\n")
  cat(sprintf("  submitted inputs:                %6d\n",
              if (is.null(n_sub)) NA_integer_ else n_sub))
  cat(sprintf("  unique canonical CpGs:           %6d\n",
              if (is.null(n_cpg)) length(unique(x$cpg_id)) else n_cpg))
  if (!is.null(sc)) {
    cat("\n  target discovery (candidate pairs per source):\n")
    lab <- c(manifest = "EPIC-v2 manifest targets:",
             lookup   = "tissue lookup targets:",
             measured = "measured eQTM targets:",
             smr      = "SMR targets:",
             distal   = "distal-link targets:",
             brain    = "brain targets:",
             onco     = "tumour eQTM targets:",
             input    = "input-annotation targets:")
    for (k in names(lab)) {
      if (!is.na(sc[[k]])) cat(sprintf("    %-30s %6d\n", lab[[k]], sc[[k]]))
    }
  }
  if (nrow(x)) {
    ntar <- x[, list(n = data.table::uniqueN(get("target_gene"))), by = "cpg_id"]
    cat(sprintf("\n  CpGs with >=1 target:            %6d\n", nrow(ntar)))
    cat(sprintf("  CpGs with >1 target/co-effect:   %6d\n", sum(ntar$n > 1L)))
    cat(sprintf("  total unique CpG-gene pairs:     %6d\n",
                data.table::uniqueN(x$pair_id)))
    if ("usable" %in% names(x)) {
      cat("\n  pair-level direction:\n")
      cat(sprintf("    usable:                        %6d\n",
                  sum(x$usable %in% TRUE)))
      cat(sprintf("    abstain/no direction:          %6d\n",
                  sum(!(x$usable %in% TRUE))))
    }
    if ("best_evidence" %in% names(x)) {
      ev <- sort(table(x$best_evidence), decreasing = TRUE)
      cat("\n  best_evidence:\n")
      for (nm in names(ev)) cat(sprintf("    %-26s %6d\n", nm, ev[[nm]]))
    }
  }
  nunm <- attr(x, "n_unmapped")
  if (!is.null(nunm) && nunm > 0) {
    cat(sprintf("\n  CpGs with no discovered target:  %6d (see warning)\n", nunm))
  }
  qcm <- attr(x, "probe_qc")
  qce <- attr(x, "qc_excluded_cpgs")
  if (!is.null(qcm) && qcm != "ignore") {
    cat("\n  probe QC (mask / position verification):\n")
    if (qcm == "exclude") {
      cat(sprintf("    excluded as unreliable:        %6d CpGs\n",
                  if (is.null(qce)) 0L else length(qce)))
    } else if ("probe_masked" %in% names(x)) {
      cat(sprintf("    masked (kept, flagged):        %6d CpGs\n",
                  data.table::uniqueN(x$cpg_id[x$probe_masked %in% TRUE])))
    }
    if ("probe_masked_partial" %in% names(x)) {
      cat(sprintf("    partially masked replicates:   %6d CpGs\n",
                  data.table::uniqueN(x$cpg_id[x$probe_masked_partial %in% TRUE])))
    }
    if ("pos_hg19_verified" %in% names(x)) {
      cat(sprintf("    hg19 position not verified:    %6d CpGs\n",
                  data.table::uniqueN(x$cpg_id[!(x$pos_hg19_verified %in% TRUE)])))
    }
  }
  cat("\n  Mapping provenance (mapping_sources) says how a gene entered the\n",
      "  candidate set; best_evidence says what the direction rests on. They\n",
      "  are different facts and are kept apart. A CpG can carry opposite\n",
      "  directions for different genes; read pairs, not CpGs.\n", sep = "")
  ag <- attr(x, "age_group")
  if (!is.null(ag) && ag %in% names(CPGD_AGE_POPULATION)) {
    cat(sprintf("\n  Blood accuracy figures refer to: %s,\n", CPGD_AGE_POPULATION[[ag]]),
        "  conditional on the pair being coupled. Directions and rungs do not\n",
        "  change with age; see ?cpgd_smr_directions.\n", sep = "")
    if ("smr_child_blood_helix" %in% names(x)) {
      tb <- table(factor(x$smr_child_blood_helix, levels = CPGD_CHILD_BLOOD_LEVELS))
      cat(sprintf("  child_blood_helix of the SMR pairs: %s\n",
                  paste(sprintf("%s %d", names(tb), as.integer(tb)), collapse = ", ")))
    }
  }
  cat("\n")
  cols <- intersect(c("cpg_id", "target_gene", "mapping_primary",
                      "best_direction", "best_evidence", "usable"), names(x))
  if (nrow(x)) {
    print(utils::head(as.data.frame(x[, cols, with = FALSE]), 10))
    if (nrow(x) > 10) cat(sprintf("... %d more rows\n", nrow(x) - 10))
  }
  invisible(x)
}


# The within-cell-type eQTM table (blood): cpg_id, target_gene, celltype_n,
# celltype_direction, celltype_cells, celltype_conflict; one row per pair that
# is a significant cis eQTM in at least one purified adult cell type
# (tools/build_celltype_eqtms.R). Small enough to ship in inst/extdata.
.cpgd_celltype_table <- function() {
  .cpgd_data("celltype_eqtms_blood", required = FALSE)
}

# Adds the four celltype_* columns to a pair table by lookup on the pair key
# (no merge: row order and every other column stay exactly as they were).
# Unlike the coupling columns these describe an observation, not a weight, so
# they are filled for abstaining pairs too.
.cpgd_add_celltype <- function(out, tissue, sources = NULL, verbose = TRUE) {
  n <- nrow(out)
  cn <- rep(NA_integer_, n)
  cd <- rep(NA_integer_, n)
  cc <- rep(NA_character_, n)
  cf <- rep(NA, n)
  if (!identical(tissue, "blood")) {
    if (isTRUE(verbose)) {
      message("celltype: the within-cell-type table is for blood only; the ",
              "celltype_* columns are NA for tissue = \"", tissue, "\".")
    }
  } else {
    CT <- .cpgd_source_table(sources, "celltype", .cpgd_celltype_table)
    need <- c("cpg_id", "target_gene", "celltype_n", "celltype_direction",
              "celltype_cells", "celltype_conflict")
    if (is.null(CT) || !nrow(CT) || !all(need %in% names(CT))) {
      if (isTRUE(verbose)) {
        message("celltype: the table celltype_eqtms_blood is not available; ",
                "the celltype_* columns are NA.")
      }
    } else if (n) {
      k <- match(paste(out$cpg_id, toupper(out$target_gene), sep = "\r"),
                 paste(CT$cpg_id, toupper(CT$target_gene), sep = "\r"))
      ok <- !is.na(k)
      cn[ok] <- as.integer(CT$celltype_n[k[ok]])
      cd[ok] <- as.integer(CT$celltype_direction[k[ok]])
      cc[ok] <- as.character(CT$celltype_cells[k[ok]])
      cf[ok] <- as.logical(CT$celltype_conflict[k[ok]])
      if (isTRUE(verbose)) {
        message(sprintf(paste0("celltype: %s of %s pair(s) are significant ",
                               "eQTMs in at least one purified cell type ",
                               "(%s in two or more)."),
                        format(sum(ok), big.mark = ","),
                        format(n, big.mark = ","),
                        format(sum(cn >= 2L, na.rm = TRUE), big.mark = ",")))
      }
    }
  }
  data.table::set(out, j = "celltype_n", value = cn)
  data.table::set(out, j = "celltype_direction", value = cd)
  data.table::set(out, j = "celltype_cells", value = cc)
  data.table::set(out, j = "celltype_conflict", value = cf)
  out
}
