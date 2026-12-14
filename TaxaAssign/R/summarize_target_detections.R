# summarize_target_detections.R
# TaxaAssign package
#
# One answer per listed target taxon per group (composite or field sample), read from the consensus calls. Joins and a
# lineage test only: nothing here changes a likelihood, a prior, a posterior or a call.

.TD_RANKS <- c("kingdom", "phylum", "class", "order", "family", "genus", "species")
# Unreferenced hypothesis types (add_unreferenced_prior_mass()'s unreferenced_types); a named row of any of them is an
# elimination within its scope, and the scope rank says how wide.
.TD_UNREF_TYPES <- c("unreferenced_species", "unreferenced_genus", "unreferenced_family", "unreferenced_order",
                     "unreferenced_class")

# Lineage matrix of posterior_df's rows: one row per input row, one column per rank. A row's own name fills its own
# rank; a species with no genus takes the genus word of its binomial.
.td_lineage_matrix <- function(posterior_df) {
  n <- nrow(posterior_df)
  m <- matrix(NA_character_, n, length(.TD_RANKS), dimnames = list(NULL, .TD_RANKS))
  for (r in intersect(.TD_RANKS, names(posterior_df))) m[, r] <- as.character(posterior_df[[r]])
  own <- tolower(as.character(posterior_df$taxon_name_rank))
  at <- match(own, .TD_RANKS)
  ok <- !is.na(at) & !is.na(posterior_df$taxon_name)
  m[cbind(which(ok), at[ok])] <- as.character(posterior_df$taxon_name[ok])
  sp <- !is.na(m[, "species"]) & is.na(m[, "genus"]) & grepl(" ", m[, "species"])
  m[sp, "genus"] <- sub(" .*$", "", m[sp, "species"])
  m[!nzchar(m)] <- NA_character_
  m
}

# Fill the coarser ranks of a lineage `lin` (named over .TD_RANKS, holding at least `rank`) from the rows of `m` that
# carry the same name at that rank and agree with `lin` wherever both have a value. Returns the lineage and whether
# those rows disagree at some rank (a homonym the inputs do not separate).
.td_fill <- function(m, lin, rank) {
  ri <- match(rank, .TD_RANKS)
  if (is.null(m) || !nrow(m) || is.na(ri) || is.na(lin[[rank]])) return(list(lin = lin, ambiguous = FALSE))
  rows <- which(m[, rank] == lin[[rank]])
  if (length(rows)) {
    keep <- vapply(rows, function(i) {
      both <- !is.na(m[i, ]) & !is.na(lin)
      all(m[i, both] == lin[both])
    }, logical(1))
    rows <- rows[keep]
  }
  amb <- FALSE
  for (r in .TD_RANKS[seq_len(ri - 1L)]) {
    v <- unique(stats::na.omit(m[rows, r]))
    if (length(v) > 1L) amb <- TRUE
    if (is.na(lin[[r]]) && length(v) == 1L) lin[[r]] <- v
  }
  list(lin = lin, ambiguous = amb)
}

.td_empty_lin <- function() stats::setNames(rep(NA_character_, length(.TD_RANKS)), .TD_RANKS)

# Lineage of a name at a rank from the registry's tree; NULL when the name does not resolve to one taxon.
.td_registry_lin <- function(name, rank, registry) {
  id <- TaxaTools::registry_ids_for_names(name, registry, resolve = "names_then_accepted", ranks = rank)
  if (is.na(id[1])) return(NULL)
  lin <- .td_empty_lin()
  for (r in .TD_RANKS) {
    a <- TaxaTools::parent_at(id[1], r, registry)
    if (!is.na(a)) lin[[r]] <- registry$taxa$name[match(a, registry$taxa$taxon_id)]
  }
  lin
}

# How a call (lineage `cl` at rank `cr`, name `cn`) bears on a target (lineage `tl` at rank `tr`, name `tn`): "in" when
# the call is the target or lies inside it, "ancestor" when the call is a coarser clade that contains the target, else
# "none". Lineages must agree at every rank where both have a value, so a homonym in another kingdom never supports.
.td_relation <- function(cl, cr, cn, tl, tr, tn) {
  ci <- match(cr, .TD_RANKS)
  ti <- match(tr, .TD_RANKS)
  if (is.na(ci) || is.na(ti)) return(if (identical(cr, tr) && identical(cn, tn)) "in" else "none")
  both <- !is.na(cl) & !is.na(tl)
  if (!all(cl[both] == tl[both])) return("none")
  if (ci >= ti) return(if (!is.na(cl[[tr]]) && cl[[tr]] == tn) "in" else "none")
  if (!is.na(tl[[cr]]) && tl[[cr]] == cn) "ancestor" else "none"
}

# The target's reference status: TRUE when a referenced candidate inside the target is in posterior_df, or (genus
# target) the coverage census counts referenced species in it; FALSE when the coverage audit lists the species as
# unreferenced or counts no referenced species in the genus; NA when neither source answers (the audit enumerates only
# genera that matched, and a group whose lookup failed was never answered).
.td_has_reference <- function(tl, tr, tn, ref_lins, coverage) {
  for (x in ref_lins) if (.td_relation(x$lin, x$rank, x$name, tl, tr, tn) == "in") return(TRUE)
  if (is.null(coverage)) return(NA)
  if (tr == "species" && tn %in% coverage$unreferenced) return(FALSE)
  cen <- coverage$census
  if (tr == "genus" && !is.null(cen) && tn %in% cen$group) {
    row <- cen[match(tn, cen$group), , drop = FALSE]
    failed <- "lookup_failed" %in% names(cen) && isTRUE(row$lookup_failed)
    if (failed || !"in_reference" %in% names(cen) || is.na(row$in_reference)) return(NA)
    return(row$in_reference > 0)
  }
  NA
}

#' Summarise detections of a list of target taxa across groups and replicates
#'
#' Gives one answer per listed target taxon per group (a composite, a field
#' sample, or any unit whose replicates are counted together): detected in k of
#' n replicates, supported only at a coarser rank, evaluated with nothing
#' found, or not evaluable, with the reason. A target that could not have been
#' called never reads as "evaluated, 0". Calls not on the list follow as
#' off-target rows, one per call at the rank it reached. Written for a
#' hybridization-capture bait design, and usable with any target list and any
#' data type (sequence, image, acoustic).
#'
#' The function only reads [posterior_consensus()] calls and joins them to the
#' detections. The target list and the off-target flag are reporting only:
#' they never enter a likelihood, a prior, a posterior or a call.
#'
#' @section Rules:
#' \itemize{
#'   \item A replicate is evaluated when at least one of its observations has a
#'     non-`NA` `consensus_taxon`. A replicate with nothing called is counted
#'     in `n_not_evaluated` and never toward `n_evaluated`.
#'   \item A call is the target or lies inside it (a species call under a genus
#'     target): the target is `detected`. `support_kind` says what the call
#'     landed on: `"sequence"` (a referenced candidate), `"elimination"` (a
#'     named row of any unreferenced type, `unreferenced_species` to
#'     `unreferenced_class`: the sequence settled that an unreferenced
#'     relative beats every referenced candidate in the scope, and the name came
#'     from the occurrence records of that scope, whose rank and number of named
#'     rows are in `scope_rank` and `scope_n_named`), `"ring"` (a generic
#'     unreferenced row named for its own clade), `"rank_expanded"`,
#'     `"unresolved_species"`, or `"node"` (a call on a node no single row
#'     names, such as a genus over several species).
#'   \item A call is a coarser clade that contains the target: support at that
#'     rank only. With no detection in any replicate the target is
#'     `clade_support_only`. For a referenced target this is weak evidence
#'     against it, since a referenced species present would usually be called
#'     to species. An `"unresolved_species"` call counts as support for its
#'     genus only.
#'   \item A call whose `lineage_conflict` is not `NA` may pool two taxa: it is
#'     reported in a row of status `not_counted_lineage_conflict` and never
#'     counted.
#'   \item Lineages must agree at every rank where both the call and the target
#'     have a value, so a genus name used in two kingdoms supports only the
#'     target in its own kingdom. Give the target's kingdom (or another rank)
#'     as a column of `targets` to separate homonyms; a name whose lineage the
#'     inputs do not settle is `not_evaluable_name_unresolved`.
#'   \item There is no minimum k. `k_detected` is reported raw and, with
#'     `hop_flags`, after removing detections flagged `"invalid_index_hop"`
#'     (`"questionable_index_hop"` is kept). Molecules per replicate are shown
#'     so a k resting on one molecule is visible.
#'   \item Molecules are conserved per target rank: in the `"conservation"`
#'     attribute, molecules on targets of that rank, off them, and on
#'     observations with no counted call sum to the group's total. A molecule
#'     inside nested targets (a genus and one of its species) counts under
#'     each.
#' }
#'
#' @section Status:
#' \describe{
#'   \item{`detected`}{At least one evaluated replicate has a call that is the
#'     target or lies inside it.}
#'   \item{`clade_support_only`}{No such call; at least one call is a coarser
#'     clade containing the target.}
#'   \item{`evaluated_0`}{No support, and the target has a reference.}
#'   \item{`not_evaluable_no_reference`}{No support, and the target has no
#'     reference, so it could not have been called on sequence evidence.}
#'   \item{`evaluated_0_reference_unknown`}{No support, and neither
#'     `posterior_df` nor `coverage` says whether the target has a reference
#'     (no coverage given, a genus the audit never enumerated, or a group whose
#'     lookup failed).}
#'   \item{`not_evaluated`}{No replicate of the group made any call.}
#'   \item{`not_evaluable_name_unresolved`}{The target's name or lineage did
#'     not resolve (no registry id, or a homonym the inputs do not separate).}
#'   \item{`not_counted_lineage_conflict`}{A call reported, not counted (see
#'     Rules).}
#' }
#' Zero rows note that zero calls cannot separate absent from present but not
#' detected; for capture data, efficiency falls with divergence from the baits.
#'
#' @section Technical replicates:
#' With `replicate_kind = "technical"` (aliquots of one extract or composite),
#' k of n measures the repeatability of capture and sequencing, not occupancy
#' or prevalence, and k is never pooled across groups. Contamination shared by
#' all aliquots cannot be seen by replication, and cross-talk among libraries
#' made from one composite is unobservable without blanks or unrelated
#' libraries on the run. The `"notes"` attribute says so.
#'
#' @section Cost:
#' Joins and a lineage test, O(observations x targets); seconds for thousands
#' of observations and hundreds of targets. No network and no LLM calls.
#'
#' @param consensus Data frame. [posterior_consensus()] output: one row per
#'   `observation_id`, with `consensus_taxon` and `consensus_rank`. Read when
#'   present: `consensus_posterior`, `consensus_hypothesis_type`,
#'   `consensus_unreferenced_scope`, `consensus_unreferenced_scope_rank`,
#'   `consensus_scope_n_named`, `lineage_conflict`.
#' @param detections Data frame, one row per observation x replicate:
#'   `observation_id`, `group_id`, `count`, and optionally `replicate_id`.
#'   Without `replicate_id` each group is one replicate. A replicate is known
#'   only through its rows. Attribute `"count_col"` (as on a capture sequence
#'   table) is carried into the output's `count_col`.
#' @param posterior_df Data frame or `NULL`. [compute_posterior()] output, the
#'   source of each call's lineage (its rank columns) and of the referenced
#'   candidates. One of `posterior_df` and `registry` is required.
#' @param registry A frozen taxon registry
#'   ([TaxaTools::freeze_taxon_registry()]) or `NULL`. When given, lineage
#'   comes from the registry's tree and synonyms resolve to their accepted
#'   taxon.
#' @param replicate_kind `"technical"` or `"field"`; required when
#'   `detections` has `replicate_id`. Changes the wording and notes, never the
#'   numbers.
#' @param targets Data frame or `NULL`: `taxon_name`, optionally `rank`, and
#'   optionally any of `kingdom`, `phylum`, `class`, `order`, `family`, `genus`
#'   to place the name. Without it, only off-target rows are returned.
#' @param coverage `NULL` or the marker's [TaxaLikely::audit_barcode_coverage()]
#'   result (a list with `census` and `unreferenced`). Without it a target
#'   with no referenced candidate in `posterior_df` has `has_reference = NA`.
#' @param hop_flags `NULL` or [TaxaFlag::flag_hopped_detections()] output for
#'   the same detections (`observation_id`, `replicate_id`, `validity_flag`).
#'   Without it `k_after_hop_removal` is `NA`.
#'
#' @return A data frame, one row per group x target, then one per group x
#'   off-target call: `group_id`, `target_taxon`, `target_rank`,
#'   `in_target_list`, `status`, `support_kind`, `k_detected`, `k_clade`,
#'   `k_after_hop_removal`, `n_evaluated`, `n_not_evaluated`,
#'   `replicate_kind`, `molecules` (summed counts of the supporting
#'   detections), `molecules_by_replicate` (`"replicate:count"` joined by
#'   `"; "`), `finest_rank_reached`, `max_consensus_posterior`, `scope_rank`,
#'   `scope_n_named`, `has_reference`, `count_col`, `note`. Attributes
#'   `"conservation"` (per group x target rank: `molecules_on_target`,
#'   `molecules_off_target`, `molecules_uncalled`, `molecules_total`) and
#'   `"notes"`.
#'
#' @examples
#' posterior_df <- data.frame(
#'   observation_id = c("o1", "o2", "o2"),
#'   taxon_name = c("Pisaster ochraceus", "Pisaster ochraceus", "Pisaster giganteus"),
#'   taxon_name_rank = "species", hypothesis_type = "specific_candidate",
#'   genus = "Pisaster", family = "Asteriidae", posterior_point_est = c(1, 0.5, 0.5)
#' )
#' consensus <- data.frame(
#'   observation_id = c("o1", "o2"),
#'   consensus_taxon = c("Pisaster ochraceus", "Pisaster"),
#'   consensus_rank = c("species", "genus")
#' )
#' detections <- data.frame(
#'   observation_id = c("o1", "o2"), group_id = "composite",
#'   replicate_id = c("lib1", "lib2"), count = c(12, 4)
#' )
#' summarize_target_detections(
#'   consensus, detections, posterior_df = posterior_df,
#'   replicate_kind = "technical",
#'   targets = data.frame(taxon_name = c("Pisaster ochraceus", "Pisaster giganteus"))
#' )
#'
#' @seealso [posterior_consensus()], [TaxaLikely::audit_barcode_coverage()],
#'   [TaxaFlag::flag_hopped_detections()]
#' @export
summarize_target_detections <- function(consensus,
                                        detections,
                                        posterior_df = NULL,
                                        registry = NULL,
                                        replicate_kind = NULL,
                                        targets = NULL,
                                        coverage = NULL,
                                        hop_flags = NULL) {
  # --- arguments ------------------------------------------------------------------------------------------------------
  if (is.null(posterior_df) && is.null(registry)) {
    cli::cli_abort(paste0("summarize_target_detections() needs the lineage of each call: supply posterior_df ",
                          "(compute_posterior() output) or registry (a frozen taxon registry)."))
  }
  if (!is.data.frame(consensus) || !all(c("observation_id", "consensus_taxon", "consensus_rank") %in% names(consensus))) {
    cli::cli_abort("consensus must be posterior_consensus() output with observation_id, consensus_taxon and consensus_rank.")
  }
  if (anyDuplicated(consensus$observation_id)) cli::cli_abort("consensus must have one row per observation_id.")
  if (!is.data.frame(detections) || !all(c("observation_id", "group_id", "count") %in% names(detections))) {
    cli::cli_abort("detections must have observation_id, group_id and count.")
  }
  if (!is.null(posterior_df) && (!is.data.frame(posterior_df) ||
                                 !all(c("observation_id", "taxon_name", "taxon_name_rank") %in% names(posterior_df)))) {
    cli::cli_abort("posterior_df must have observation_id, taxon_name and taxon_name_rank.")
  }
  if (!is.null(registry) && !inherits(registry, "taxon_registry")) {
    cli::cli_abort("registry must be a frozen taxon registry (TaxaTools::freeze_taxon_registry()).")
  }
  has_rep <- "replicate_id" %in% names(detections)
  if (has_rep) {
    if (is.null(replicate_kind) || length(replicate_kind) != 1L || !replicate_kind %in% c("technical", "field")) {
      cli::cli_abort("replicate_kind must be \"technical\" or \"field\" when detections has replicate_id.")
    }
  } else {
    replicate_kind <- NA_character_
  }
  if (!is.null(targets) && (!is.data.frame(targets) || !"taxon_name" %in% names(targets))) {
    cli::cli_abort("targets must be a data frame with taxon_name.")
  }
  if (!is.null(coverage) && (!is.list(coverage) || !any(c("census", "unreferenced") %in% names(coverage)))) {
    cli::cli_abort("coverage must be an audit_barcode_coverage() result (a list with census and unreferenced).")
  }
  if (!is.null(hop_flags) && !all(c("observation_id", "validity_flag") %in% names(hop_flags))) {
    cli::cli_abort("hop_flags must be flag_hopped_detections() output with observation_id and validity_flag.")
  }
  if (anyNA(suppressWarnings(as.numeric(detections$count)))) cli::cli_abort("detections$count has missing or non-numeric values.")
  count_col <- attr(detections, "count_col", exact = TRUE) %||% "count"

  # --- detections joined to calls -------------------------------------------------------------------------------------
  det <- data.frame(observation_id = as.character(detections$observation_id),
                    group_id = as.character(detections$group_id),
                    replicate_id = if (has_rep) as.character(detections$replicate_id) else as.character(detections$group_id),
                    count = as.numeric(detections$count), stringsAsFactors = FALSE)
  col_or_na <- function(nm, na) if (nm %in% names(consensus)) consensus[[nm]] else rep(na, nrow(consensus))
  cons <- data.frame(observation_id = as.character(consensus$observation_id),
                     taxon = as.character(consensus$consensus_taxon),
                     rank = tolower(as.character(consensus$consensus_rank)),
                     post = as.numeric(col_or_na("consensus_posterior", NA_real_)),
                     type = as.character(col_or_na("consensus_hypothesis_type", NA_character_)),
                     scope = as.character(col_or_na("consensus_unreferenced_scope", NA_character_)),
                     scope_rank = as.character(col_or_na("consensus_unreferenced_scope_rank", NA_character_)),
                     n_named = as.integer(col_or_na("consensus_scope_n_named", NA_integer_)),
                     conflict = as.character(col_or_na("lineage_conflict", NA_character_)),
                     stringsAsFactors = FALSE)
  cons$called <- !is.na(cons$taxon)
  cons$counted <- cons$called & is.na(cons$conflict)
  ring <- !is.na(cons$scope) & (cons$scope == cons$taxon | grepl("|", cons$scope, fixed = TRUE))
  cons$kind <- ifelse(ring, "ring",
                ifelse(cons$type %in% .TD_UNREF_TYPES, "elimination",
                ifelse(cons$type %in% "specific_candidate", "sequence",
                ifelse(is.na(cons$type), "node", cons$type))))

  # --- lineage of every call ------------------------------------------------------------------------------------------
  m_all <- if (!is.null(posterior_df)) .td_lineage_matrix(posterior_df) else NULL
  post_obs <- if (!is.null(posterior_df)) as.character(posterior_df$observation_id) else character(0)
  call_lin <- vector("list", nrow(cons))
  for (i in which(cons$called)) {
    lin <- NULL
    if (!is.null(registry)) lin <- .td_registry_lin(cons$taxon[i], cons$rank[i], registry)
    if (is.null(lin)) {
      lin <- .td_empty_lin()
      if (cons$rank[i] %in% .TD_RANKS) lin[[cons$rank[i]]] <- cons$taxon[i]
      if (cons$rank[i] == "species" && grepl(" ", cons$taxon[i])) lin[["genus"]] <- sub(" .*$", "", cons$taxon[i])
      if (!is.null(m_all)) {
        own <- m_all[post_obs == cons$observation_id[i], , drop = FALSE]
        lin <- .td_fill(own, lin, cons$rank[i])$lin
        lin <- .td_fill(m_all, lin, cons$rank[i])$lin
      }
    }
    call_lin[[i]] <- lin
  }
  # an unresolved_species call is support for its genus only
  cons$eff_taxon <- cons$taxon
  cons$eff_rank <- cons$rank
  for (i in which(cons$called & cons$type %in% "unresolved_species")) {
    g <- call_lin[[i]][["genus"]]
    if (!is.na(g)) {
      cons$eff_taxon[i] <- g
      cons$eff_rank[i] <- "genus"
      call_lin[[i]][["species"]] <- NA_character_
    }
  }
  det$row <- match(det$observation_id, cons$observation_id)
  det$called <- !is.na(det$row) & cons$called[det$row] %in% TRUE
  det$counted <- !is.na(det$row) & cons$counted[det$row] %in% TRUE
  if (!is.null(hop_flags)) {
    hk <- if ("replicate_id" %in% names(hop_flags) && has_rep) {
      paste(hop_flags$observation_id, hop_flags$replicate_id, sep = "\r")
    } else {
      as.character(hop_flags$observation_id)
    }
    dk <- if ("replicate_id" %in% names(hop_flags) && has_rep) paste(det$observation_id, det$replicate_id, sep = "\r") else det$observation_id
    hopped_keys <- hk[hop_flags$validity_flag %in% "invalid_index_hop"]
    det$hopped <- dk %in% hopped_keys
  } else {
    det$hopped <- NA
    message("k_after_hop_removal is NA: no hop_flags were given. Run TaxaFlag::flag_hopped_detections() on the same ",
            "detections (event_col = \"replicate_id\", taxon_col = \"observation_id\") to remove index-hop detections.")
  }

  # --- targets --------------------------------------------------------------------------------------------------------
  if (is.null(targets)) {
    message("No targets given: every call is reported as an off-target row (a per-group k-of-n table).")
    targets <- data.frame(taxon_name = character(0), stringsAsFactors = FALSE)
  }
  if (is.null(coverage)) message("No coverage given: has_reference is NA unless posterior_df holds a referenced candidate inside the target.")
  ref_lins <- list()
  if (!is.null(posterior_df) && "hypothesis_type" %in% names(posterior_df)) {
    sc <- which(posterior_df$hypothesis_type %in% "specific_candidate" & !is.na(posterior_df$taxon_name))
    key <- unique(data.frame(name = as.character(posterior_df$taxon_name[sc]),
                             rank = tolower(as.character(posterior_df$taxon_name_rank[sc])), row = sc,
                             stringsAsFactors = FALSE)[, c("name", "rank")])
    key <- key[key$rank %in% .TD_RANKS, , drop = FALSE]
    ref_lins <- lapply(seq_len(nrow(key)), function(j) {
      r <- which(m_all[, key$rank[j]] == key$name[j] & seq_len(nrow(m_all)) %in% sc)
      list(name = key$name[j], rank = key$rank[j], lin = m_all[r[1], ])
    })
  }
  tg <- lapply(seq_len(nrow(targets)), function(j) {
    tn <- as.character(targets$taxon_name[j])
    tr <- if ("rank" %in% names(targets)) tolower(as.character(targets$rank[j])) else NA_character_
    lin <- .td_empty_lin()
    for (r in intersect(.TD_RANKS, names(targets))) lin[[r]] <- as.character(targets[[r]][j])
    if (is.na(tr)) {
      tr <- if (grepl(" ", tn)) "species" else {
        hits <- if (!is.null(m_all)) .TD_RANKS[vapply(.TD_RANKS, function(r) any(m_all[, r] %in% tn), logical(1))] else character(0)
        if (!is.null(registry)) {
          id <- TaxaTools::registry_ids_for_names(tn, registry, resolve = "names_or_accepted")
          if (!is.na(id)) hits <- tolower(registry$taxa$rank[match(id, registry$taxa$taxon_id)])
        }
        if (length(hits) == 1L) hits else NA_character_
      }
    }
    resolved <- !is.na(tr)
    name_at <- tn
    if (resolved && !is.null(registry)) {
      rl <- .td_registry_lin(tn, tr, registry)
      if (is.null(rl)) resolved <- FALSE else {
        keep <- !is.na(lin)
        if (any(keep & !is.na(rl) & lin != rl)) resolved <- FALSE
        lin[!keep] <- rl[!keep]
        name_at <- lin[[tr]] %||% tn
      }
    } else if (resolved && tr %in% .TD_RANKS) {
      lin[[tr]] <- tn
      if (tr == "species" && is.na(lin[["genus"]]) && grepl(" ", tn)) lin[["genus"]] <- sub(" .*$", "", tn)
      f <- .td_fill(m_all, lin, tr)
      lin <- f$lin
      if (f$ambiguous) resolved <- FALSE
    }
    list(name = tn, rank = tr, name_at = name_at, lin = lin, resolved = resolved)
  })

  # relation of every call to every target: "in", "ancestor" or "none"
  rel <- matrix("none", nrow(cons), length(tg))
  for (j in seq_along(tg)) {
    if (!tg[[j]]$resolved) next
    for (i in which(cons$called)) {
      rel[i, j] <- .td_relation(call_lin[[i]], cons$eff_rank[i], cons$eff_taxon[i], tg[[j]]$lin, tg[[j]]$rank, tg[[j]]$name_at)
    }
  }

  notes <- character(0)
  if (identical(replicate_kind, "technical")) {
    notes <- c(notes, paste0("Technical replicates (aliquots of one extract or composite): k of n measures the repeatability ",
                             "of capture and sequencing, not occupancy or prevalence, and is never pooled across groups. ",
                             "Contamination shared by all aliquots cannot be seen by replication, and cross-talk among ",
                             "libraries made from one composite is unobservable without blanks or unrelated libraries on the run."))
    message(notes[length(notes)])
  }
  zero_note <- "zero calls cannot separate absent from present but not detected (detection sensitivity unknown)"
  tech_note <- if (identical(replicate_kind, "technical")) "k of n is repeatability, not occupancy" else NA_character_
  join_notes <- function(...) { x <- stats::na.omit(c(...)); if (length(x)) paste(x, collapse = "; ") else NA_character_ }

  rows <- list()
  rank_order <- function(r) match(r, .TD_RANKS)
  summarise_rows <- function(d) {
    if (!nrow(d)) return(list(molecules = 0, by_rep = NA_character_, finest = NA_character_, maxp = NA_real_))
    by <- tapply(d$count, d$replicate_id, sum)
    rk <- cons$eff_rank[d$row]
    io <- rank_order(rk)
    list(molecules = sum(d$count),
         by_rep = paste(sprintf("%s:%s", names(by), as.character(as.numeric(by))), collapse = "; "),
         finest = if (all(is.na(io))) rk[1] else rk[which.max(io)],
         maxp = if (all(is.na(cons$post[d$row]))) NA_real_ else max(cons$post[d$row], na.rm = TRUE))
  }
  k_of <- function(d) length(unique(d$replicate_id))
  k_hop <- function(d) if (is.null(hop_flags)) NA_integer_ else length(unique(d$replicate_id[!d$hopped]))

  conservation <- list()
  for (g in unique(det$group_id)) {
    dg <- det[det$group_id == g, , drop = FALSE]
    reps <- unique(dg$replicate_id)
    eval_reps <- unique(dg$replicate_id[dg$called])
    n_eval <- length(eval_reps)
    n_not <- length(reps) - n_eval
    dc <- dg[dg$counted, , drop = FALSE]
    in_any <- rep(FALSE, nrow(dc))
    for (j in seq_along(tg)) {
      t <- tg[[j]]
      base <- list(group_id = g, target_taxon = t$name, target_rank = t$rank, in_target_list = TRUE,
                   n_evaluated = n_eval, n_not_evaluated = n_not, replicate_kind = replicate_kind, count_col = count_col)
      if (!t$resolved) {
        rows[[length(rows) + 1L]] <- c(base, list(status = "not_evaluable_name_unresolved", support_kind = NA_character_,
          k_detected = NA_integer_, k_clade = NA_integer_, k_after_hop_removal = NA_integer_, molecules = NA_real_,
          molecules_by_replicate = NA_character_, finest_rank_reached = NA_character_, max_consensus_posterior = NA_real_,
          scope_rank = NA_character_, scope_n_named = NA_integer_, has_reference = NA,
          note = join_notes("name or lineage did not resolve; add a rank or lineage column to targets")))
        next
      }
      r_in <- rel[dc$row, j] == "in"
      r_anc <- rel[dc$row, j] == "ancestor"
      in_any <- in_any | r_in
      d_in <- dc[r_in, , drop = FALSE]
      d_anc <- dc[r_anc, , drop = FALSE]
      has_ref <- .td_has_reference(t$lin, t$rank, t$name_at, ref_lins, coverage)
      k_in <- k_of(d_in)
      k_cl <- k_of(d_anc)
      sup <- if (k_in > 0L) d_in else d_anc
      s <- summarise_rows(sup)
      kinds <- if (k_in > 0L) paste(sort(unique(cons$kind[d_in$row])), collapse = "+") else if (k_cl > 0L) "clade" else NA_character_
      elim <- d_in$row[cons$kind[d_in$row] == "elimination"]
      status <- if (k_in > 0L) "detected" else if (k_cl > 0L) "clade_support_only" else if (n_eval == 0L) "not_evaluated" else
        if (isTRUE(has_ref)) "evaluated_0" else if (identical(has_ref, FALSE)) "not_evaluable_no_reference" else
          "evaluated_0_reference_unknown"
      rows[[length(rows) + 1L]] <- c(base, list(status = status, support_kind = kinds, k_detected = k_in, k_clade = k_cl,
        k_after_hop_removal = if (is.null(hop_flags)) NA_integer_ else k_hop(d_in),
        molecules = s$molecules, molecules_by_replicate = s$by_rep, finest_rank_reached = s$finest,
        max_consensus_posterior = s$maxp,
        scope_rank = if (length(elim)) paste(sort(unique(stats::na.omit(cons$scope_rank[elim]))), collapse = "; ") else NA_character_,
        scope_n_named = if (length(elim) && any(!is.na(cons$n_named[elim]))) max(cons$n_named[elim], na.rm = TRUE) else NA_integer_,
        has_reference = has_ref,
        note = join_notes(if (status %in% c("evaluated_0", "evaluated_0_reference_unknown", "not_evaluable_no_reference")) zero_note,
                          tech_note)))
    }
    # off-target: counted calls inside no listed target, one row per call at the rank it reached
    off <- dc[!in_any, , drop = FALSE]
    off_key <- paste(cons$eff_taxon[off$row], cons$eff_rank[off$row], sep = "\r")
    for (k in unique(off_key)) {
      d <- off[off_key == k, , drop = FALSE]
      s <- summarise_rows(d)
      elim <- d$row[cons$kind[d$row] == "elimination"]
      rows[[length(rows) + 1L]] <- list(group_id = g, target_taxon = cons$eff_taxon[d$row[1]], target_rank = cons$eff_rank[d$row[1]],
        in_target_list = FALSE, status = "detected", support_kind = paste(sort(unique(cons$kind[d$row])), collapse = "+"),
        k_detected = k_of(d), k_clade = NA_integer_, k_after_hop_removal = k_hop(d), n_evaluated = n_eval,
        n_not_evaluated = n_not, replicate_kind = replicate_kind, molecules = s$molecules, molecules_by_replicate = s$by_rep,
        finest_rank_reached = s$finest, max_consensus_posterior = s$maxp,
        scope_rank = if (length(elim)) paste(sort(unique(stats::na.omit(cons$scope_rank[elim]))), collapse = "; ") else NA_character_,
        scope_n_named = if (length(elim) && any(!is.na(cons$n_named[elim]))) max(cons$n_named[elim], na.rm = TRUE) else NA_integer_,
        has_reference = NA, count_col = count_col, note = tech_note)
    }
    # calls reported, not counted
    dl <- dg[dg$called & !dg$counted, , drop = FALSE]
    l_key <- paste(cons$taxon[dl$row], cons$rank[dl$row], sep = "\r")
    for (k in unique(l_key)) {
      d <- dl[l_key == k, , drop = FALSE]
      s <- summarise_rows(d)
      rows[[length(rows) + 1L]] <- list(group_id = g, target_taxon = cons$taxon[d$row[1]], target_rank = cons$rank[d$row[1]],
        in_target_list = FALSE, status = "not_counted_lineage_conflict", support_kind = NA_character_,
        k_detected = NA_integer_, k_clade = NA_integer_, k_after_hop_removal = NA_integer_, n_evaluated = n_eval,
        n_not_evaluated = n_not, replicate_kind = replicate_kind, molecules = s$molecules,
        molecules_by_replicate = s$by_rep, finest_rank_reached = s$finest, max_consensus_posterior = s$maxp,
        scope_rank = NA_character_, scope_n_named = NA_integer_, has_reference = NA, count_col = count_col,
        note = paste0("lineage_conflict: ", paste(unique(cons$conflict[d$row]), collapse = "; ")))
    }
    # conservation per target rank: molecules on targets of that rank, off them, and with no counted call
    total <- sum(dg$count)
    uncalled <- sum(dg$count[!dg$counted])
    t_ranks <- unique(vapply(Filter(function(t) t$resolved, tg), `[[`, "", "rank"))
    if (!length(t_ranks)) t_ranks <- NA_character_
    for (tr in t_ranks) {
      js <- which(vapply(tg, function(t) t$resolved && identical(t$rank, tr), logical(1)))
      on_row <- if (length(js)) apply(rel[dc$row, js, drop = FALSE] == "in", 1L, any) else rep(FALSE, nrow(dc))
      on <- sum(dc$count[on_row])
      off_sum <- sum(dc$count[!on_row])
      conservation[[length(conservation) + 1L]] <- data.frame(group_id = g, target_rank = tr, molecules_on_target = on,
        molecules_off_target = off_sum, molecules_uncalled = uncalled, molecules_total = total, stringsAsFactors = FALSE)
    }
  }

  cols <- c("group_id", "target_taxon", "target_rank", "in_target_list", "status", "support_kind", "k_detected", "k_clade",
            "k_after_hop_removal", "n_evaluated", "n_not_evaluated", "replicate_kind", "molecules", "molecules_by_replicate",
            "finest_rank_reached", "max_consensus_posterior", "scope_rank", "scope_n_named", "has_reference", "count_col",
            "note")
  proto <- list(group_id = character(), target_taxon = character(), target_rank = character(), in_target_list = logical(),
                status = character(), support_kind = character(), k_detected = integer(), k_clade = integer(),
                k_after_hop_removal = integer(), n_evaluated = integer(), n_not_evaluated = integer(),
                replicate_kind = character(), molecules = numeric(), molecules_by_replicate = character(),
                finest_rank_reached = character(), max_consensus_posterior = numeric(), scope_rank = character(),
                scope_n_named = integer(), has_reference = logical(), count_col = character(), note = character())
  out <- as.data.frame(proto, stringsAsFactors = FALSE)
  if (length(rows)) {
    out <- do.call(rbind, lapply(rows, function(r) {
      r <- r[cols]
      for (nm in cols) storage.mode(r[[nm]]) <- storage.mode(proto[[nm]])
      as.data.frame(r, stringsAsFactors = FALSE)
    }))
  }
  rownames(out) <- NULL
  attr(out, "conservation") <- if (length(conservation)) do.call(rbind, conservation) else NULL
  attr(out, "notes") <- notes
  out
}
