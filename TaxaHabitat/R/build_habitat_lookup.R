# ==============================================================================
# build_habitat_lookup.R
# Cached, one-call wrapper over the three-step habitat LLM workflow
# (build_habitat_prompt() -> TaxaTools::prompt_api() -> parse_hierarchical_
# habitat_response()), plus taxahabitat_clear_cache(), TaxaHabitat's wrapper
# over the shared TaxaTools cache engine (matching TaxaFlag::taxaflag_clear_
# cache() and the other sibling packages).
#
# WHY: every production workflow re-asks the LLM for every taxon's habitat
# on every run, with no cache. A verdict that flips between runs (e.g. a
# river fish labelled Lotic one day and Lentic the next) moves that species'
# occurrence records in or out of a habitat-stratified site, which moves its
# kernel prior by orders of magnitude, which moves the consensus call -- so
# without caching, the published taxon list is not reproducible across
# identical re-runs. A full GreatLakes run without this cache lost 0.05 of
# Lamar precision to exactly this. TaxaFlag::review_assignments() has the
# same problem and the same fix (its cache_dir=); this mirrors that design:
# one small .rds per taxon, named by a hash of the FULL key, the full key
# verified on read so a hash collision is a miss, never a wrong verdict.
# ==============================================================================

.taxahabitat_cache_patterns <- c("_habitat\\.rds$")

#' Build a per-taxon habitat lookup with an on-disk cache
#'
#' One call that does what the three-step pattern
#' [build_habitat_prompt()] -> `TaxaTools::prompt_api()` ->
#' [parse_hierarchical_habitat_response()] does, but only asks the LLM about
#' taxa it has not already classified under the same scheme. The result is
#' the `habitats_df` that [assign_habitat_biological()] consumes.
#'
#' @section Why cache this at all:
#' A habitat verdict decides which occurrence records count toward a
#' habitat-stratified site prior in TaxaExpect. If the LLM answers
#' differently on two runs, a species can move from "locally observed" to
#' "locally undetected" (or back) with no change in the data, and every
#' downstream call that species competes in moves with it. Caching makes an
#' identical re-run reproduce the same priors, and makes the habitat step
#' free after the first run. Nothing here changes what the LLM is asked or
#' how its answer is parsed.
#'
#' @section What the cache key covers:
#' The taxon name, the habitat columns the scheme asks for (derived exactly
#' as [build_habitat_prompt()] derives them, so a changed scheme is a miss),
#' `extra_covariates`, `geographic_context`, and `cache_tag`.
#'
#' It also covers which VARIANT of the prompt the scheme is asked under, not
#' which version of this package wrote the entry. A scheme that declares
#' compound `parts` is asked different words from one that declares none, so
#' the two cannot share an answer; two schemes that declare none are asked the
#' same words, so they can, and a release that changes only the compound
#' wording leaves their caches valid. The consequence worth knowing is that an
#' entry written by an older release can still be a hit, and such an entry
#' records no model, which is what `n_model_unknown` counts.
#'
#' Not the model. Every entry written RECORDS what answered it, so a habitat
#' weight can be traced to what produced it, and a lookup whose verdicts come
#' from more than one model warns and names them: a mixed set is the thing that
#' cannot pass unnoticed. A caller who merely changed their `llm_fn` since the
#' cache was written is not warned, because nothing about the returned verdicts
#' is mixed -- including the common case of passing a stub that must not be
#' called, to prove a full cache hit.
#'
#' What gets recorded is the model the provider resolved, which
#' [TaxaTools::prompt_api()] reports from the call itself -- so a capability
#' tier pointed at a different model is visible in the record rather than
#' hidden behind the tier's name. An `llm_fn` that reports no model falls back
#' to a description of the function, which can only say which function was
#' called; pass `cache_tag` = the model identifier in that case. Several values
#' mean a fallback model answered some chunk. `cache_summary` carries `model`,
#' `models` and `n_model_unknown`.
#'
#' @section What is and is not cached:
#' Only a taxon whose parsed row carries a resolved `Habitat` (at least one
#' non-zero weight) is written. A taxon the LLM skipped, or that sat in a
#' failed chunk, comes back with `Habitat = NA` and is NOT cached, so it is
#' re-asked on the next run instead of being frozen as unknown.
#'
#' @param taxon_list Character vector of taxon names.
#' @param habitat_scheme Passed to [build_habitat_prompt()]: `NULL` (the
#'   three-realm default), `"IUCN_L1"`, or a scheme data frame.
#' @param llm_fn Passed to `TaxaTools::prompt_api()`. Defaults to the
#'   `TaxaID.llm_fn` option, else `TaxaTools::call_api`.
#' @param cache_dir Character or `NULL` (default). Directory for the
#'   per-taxon cache. `NULL` disables caching entirely (identical to the
#'   uncached three-step pattern). Workflows should pass a project-local
#'   directory, e.g. `file.path(OUT_DIR, paste0(OUT_PREFIX, "_habitat_cache"))`.
#' @param extra_covariates,chunk_size,geographic_context Passed to
#'   [build_habitat_prompt()].
#' @param compound_rule Passed to [build_habitat_prompt()]: `"sum"` (default)
#'   or `"max"`. NOT part of the cache key: the cache holds the parts the model
#'   returned and the compound is re-derived from them on every call, so the
#'   rule can be changed without a single new model call.
#' @param cache_tag Character (default `""`). Free-text component of the
#'   cache key; change it to force fresh verdicts (e.g. after a model change).
#' @param pause_seconds,verbose Passed to `TaxaTools::prompt_api()`.
#' @param habitat_tree Optional [habitat_tree()] (a flat scheme is converted with
#'   [as_habitat_tree()]); `habitat_scheme` is then not used, and `compound_rule`
#'   is ignored (with a message). LEVEL LOOP: every taxon is asked the level-1
#'   prompt; then, for each internal node P in tree order, the taxa whose absolute
#'   rating r(P) is at least `r_min` (0.10, [build_habitat_prompt()]'s default) are
#'   asked the conditional prompt over P's children, and their absolute child
#'   ratings are the conditional weights x r(P). A taxon below `r_min`, or asked
#'   and left out of the answer (warned), gets r(P) / n_children for each child; a
#'   taxon with r(P) = 0 gets 0. The result has one numeric column per node (an
#'   internal node keeps its own rating, which equals the sum of its children when
#'   the answers sum to 1), `Other_weight`, `habitat_best_guess`, any level-1
#'   covariates, and `rated_at`: `"model"` when every rating of the taxon was
#'   asked, `"other_only"` when level 1 gave every realm 0 (nothing deeper asked),
#'   else the `"uniform:<P>"` entries joined by `"; "` in tree order. Attributes:
#'   `habitat_tree`, `habitat_cols` (tips + `Other_weight`), `part_cols` (tips),
#'   `node_cols` (every node id, tree order) and `cache_summary` (adds
#'   `n_calls_by_level`). CACHE: the key carries the token `"v3"`, the parent id
#'   and the asked column ids, one entry per (taxon, parent) holding the
#'   CONDITIONAL answer, so a flat cache in the same directory is never read and a
#'   changed parent rating re-scales a cached answer without a new call.
#'   Default `NULL`: the flat lookup, unchanged.
#' @return A data frame with one row per unique taxon in `taxon_list`
#'   (the same shape [parse_hierarchical_habitat_response()] returns), in
#'   `taxon_list` order, with a `cache_summary` attribute:
#'   `n_total`, `n_from_cache`, `n_called`, `n_cached_new`, `model` (the model
#'   that answered this call, or a description of `llm_fn` when it reports
#'   none), `models` (every model behind the returned verdicts; more than one
#'   is warned about) and `n_model_unknown` (hits whose entry records no model,
#'   so the verdict cannot be traced to one; entries written before the model
#'   was recorded are the usual case).
#' @seealso [build_habitat_prompt()], [parse_hierarchical_habitat_response()],
#'   [assign_habitat_biological()], [taxahabitat_clear_cache()]
#' @export
#' @examples
#' \dontrun{
#' scheme <- data.frame(l1_name = c("Lentic", "Lotic"), stringsAsFactors = FALSE)
#' habitat_lookup <- build_habitat_lookup(
#'   unique(occurrences$taxon_name),
#'   habitat_scheme = scheme,
#'   llm_fn = function(p, ...) TaxaTools::call_anthropic_api(p),
#'   cache_dir = file.path(OUT_DIR, paste0(OUT_PREFIX, "_habitat_cache"))
#' )
#' attr(habitat_lookup, "cache_summary")
#' }
build_habitat_lookup <- function(taxon_list,
                                 habitat_scheme = NULL,
                                 llm_fn = getOption("TaxaID.llm_fn", TaxaTools::call_api),
                                 cache_dir = NULL,
                                 extra_covariates = character(0),
                                 chunk_size = 60L,
                                 geographic_context = NULL,
                                 cache_tag = "",
                                 pause_seconds = 1,
                                 verbose = TRUE,
                                 compound_rule = c("sum", "max"),
                                 habitat_tree = NULL) {
  compound_rule_given <- !missing(compound_rule)
  compound_rule <- match.arg(compound_rule)
  if (!is.character(taxon_list) || length(taxon_list) == 0L) {
    stop("build_habitat_lookup: 'taxon_list' must be a non-empty character vector.")
  }
  if (!is.null(cache_dir) &&
    (!is.character(cache_dir) || length(cache_dir) != 1L || is.na(cache_dir))) {
    stop("build_habitat_lookup: 'cache_dir' must be a single non-NA character string, or NULL.")
  }
  if (!is.character(cache_tag) || length(cache_tag) != 1L || is.na(cache_tag)) {
    stop("build_habitat_lookup: 'cache_tag' must be a single non-NA character string.")
  }

  taxon_list <- trimws(taxon_list[!is.na(taxon_list)])
  taxon_list <- unique(taxon_list[nzchar(taxon_list)])
  if (length(taxon_list) == 0L) {
    stop("build_habitat_lookup: 'taxon_list' has no non-empty names.")
  }

  # A tree takes its own path (level loop, cache token "v3"); the flat path below is unchanged.
  if (!is.null(habitat_tree)) {
    if (compound_rule_given) {
      message("build_habitat_lookup: 'compound_rule' is ignored with a habitat_tree (a tree has no compound labels).")
    }
    return(.build_habitat_lookup_tree(taxon_list, habitat_tree, llm_fn, cache_dir, extra_covariates, chunk_size,
                                      geographic_context, cache_tag, pause_seconds, verbose))
  }

  # The scheme signature is the exact habitat column set build_habitat_prompt()
  # will ask for, derived by build_habitat_prompt() itself (cheap, no network)
  # so the key can never drift from what the prompt actually says.
  probe <- suppressMessages(build_habitat_prompt(
    taxon_list[1L],
    extra_covariates = extra_covariates,
    chunk_size = chunk_size,
    habitat_scheme = habitat_scheme,
    geographic_context = geographic_context,
    compound_rule = compound_rule
  ))
  out_hab_cols <- probe$scheme_cols %||% probe$habitat_cols
  # What answered, recorded in every entry written and reported in
  # cache_summary, so a habitat weight can be traced to the thing that produced
  # it instead of to nothing at all. prompt_api() reports the model the provider
  # actually resolved; .habitat_model_id() is the fallback for an llm_fn that
  # reports none, and it can only name the FUNCTION.
  model_id <- .habitat_model_id(llm_fn)
  model_recorded <- model_id
  # Bump this token whenever build_habitat_prompt() changes wording that can
  # move a verdict: the key holds the inputs, not the prompt, so an answer
  # given under the old wording would otherwise be served as a hit.
  #
  # The token names the PROMPT VARIANT, not the package version, because the
  # compound-label guidelines changed the text only for a scheme that declares
  # parts: that scheme is now asked "afterwards from its components" where it
  # used to be asked "afterwards as the maximum over its components", and its
  # habitat block gained a "[part of: ...]" annotation. A scheme with no
  # compounds reaches neither, so it is asked the same bytes as before and its
  # answers remain valid. One token for every caller cannot say that, and
  # spending it would orphan every no-compound cache to buy nothing.
  #
  # Discipline this imposes: a change to the wording a NO-compound scheme is
  # asked under must bump BOTH values, not just the compound one.
  # test-habitat_prompt_fingerprint.R is what forces the question, by failing
  # whenever the prompt source moves at all.
  prompt_variant <- if (length(probe$compounds %||% list()) > 0L) "v2" else "v1"
  shared_key <- paste(c(
    prompt_variant, cache_tag,
    paste(probe$habitat_cols, collapse = "|"),
    paste(sort(extra_covariates), collapse = "|"),
    geographic_context %||% ""
  ), collapse = "")

  cache_hits <- NULL
  to_call <- taxon_list
  cache_keys <- NULL
  cache_paths <- NULL
  if (!is.null(cache_dir)) {
    if (!dir.exists(cache_dir)) {
      dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    }
    cache_keys <- paste(shared_key, taxon_list, sep = "")
    cache_paths <- file.path(
      cache_dir,
      paste0(vapply(cache_keys, .habitat_cache_hash, character(1)), "_habitat.rds")
    )
    hit_list <- list()
    hit_idx <- integer(0)
    hit_models <- character(0)
    for (i in seq_along(cache_paths)) {
      ent <- .habitat_cache_read(cache_paths[i], cache_keys[i])
      if (!is.null(ent)) {
        hit_idx <- c(hit_idx, i)
        hit_list[[length(hit_list) + 1L]] <- ent$row
        hit_models <- c(hit_models, ent$model %||% NA_character_)
      }
    }
    # What is worth a warning is a MIXED result -- habitat weights in one
    # returned table that came from more than one model -- not merely a
    # caller who changed their wrapper since the cache was written. The
    # narrower test would also fire on the legitimate pattern of passing a
    # stub that must not be called, which proves a full cache hit.
    # Entries written before the model was recorded carry NA and are counted
    # separately: "no record" is not "another model".
    n_model_unknown <- sum(is.na(hit_models))
    hit_model_set <- unique(hit_models[!is.na(hit_models)])
    if (length(hit_idx) > 0L) {
      cache_hits <- dplyr::bind_rows(hit_list)
      to_call <- taxon_list[-hit_idx]
    }
    if (n_model_unknown > 0L && verbose) {
      message(sprintf(
        paste0(
          "build_habitat_lookup: %d cached verdict(s) record no model (written ",
          "before the model was stored); they cannot be traced to one."
        ),
        n_model_unknown
      ))
    }
    if (verbose) {
      # Name the model(s) behind the hits. cache_summary has carried model,
      # models and n_model_unknown since the entries began recording a model,
      # and a reader who only sees the hit count cannot tell whether the
      # verdicts they are about to use came from the model they think.
      models_seen <- hit_model_set
      message(sprintf(
        "build_habitat_lookup: cache: %d of %d taxa already classified; %d to call.%s",
        length(hit_idx), length(taxon_list), length(to_call),
        if (length(models_seen) > 0L) {
          sprintf(" Cached verdicts came from: %s.", paste(models_seen, collapse = ", "))
        } else {
          ""
        }
      ))
    }
  }

  parsed <- NULL
  n_cached_new <- 0L
  if (length(to_call) > 0L) {
    prompt <- build_habitat_prompt(
      to_call,
      extra_covariates = extra_covariates,
      chunk_size = chunk_size,
      habitat_scheme = habitat_scheme,
      geographic_context = geographic_context,
      compound_rule = compound_rule
    )
    raw <- TaxaTools::prompt_api(
      prompt,
      llm_fn = llm_fn, pause_seconds = pause_seconds, verbose = verbose
    )
    # What the provider resolved, not what the wrapper looks like. Several
    # values mean a fallback answered some chunk, and all of them are recorded
    # because prompt_api() does not say which chunk a taxon came from.
    .answered <- attr(raw, "model", exact = TRUE)
    .answered <- .answered[!is.na(.answered) & nzchar(.answered)]
    if (length(.answered) > 0L) {
      model_recorded <- paste(sort(unique(.answered)), collapse = "; ")
    }
    if (is.character(raw) && length(raw) == 1L && !is.na(raw) && nzchar(trimws(raw))) {
      parsed <- parse_hierarchical_habitat_response(
        raw,
        taxon_list = prompt$taxa,
        habitat_scheme = prompt,
        extra_covariates = if (length(extra_covariates) > 0L) extra_covariates else NULL
      )
    } else {
      warning(
        "build_habitat_lookup: the LLM returned nothing usable; no taxa classified this call.",
        call. = FALSE
      )
    }

    if (!is.null(cache_dir) && !is.null(parsed) && nrow(parsed) > 0L) {
      resolved <- !is.na(parsed[["Habitat"]])
      pos <- match(parsed$taxon_name, taxon_list)
      for (k in which(resolved & !is.na(pos))) {
        .habitat_cache_write(
          cache_paths[pos[k]], cache_keys[pos[k]],
          parsed[k, , drop = FALSE], model_recorded
        )
        n_cached_new <- n_cached_new + 1L
      }
    }
  }

  # Mixing is judged on what the returned table actually draws on: the models
  # behind the hits being served, plus the one that answered if any rows came
  # back from a call. It runs here, after the call, so it compares like with
  # like -- a recorded resolved model against a resolved model, never against
  # the fallback description of a wrapper. A caller who merely changed their
  # llm_fn is not warned, and neither is the pattern of passing a stub that
  # must not be called, because nothing new was asked.
  models_in_play <- unique(c(
    if (!is.null(cache_dir)) hit_model_set else NULL,
    if (!is.null(parsed) && nrow(parsed) > 0L) model_recorded else NULL
  ))
  models_in_play <- models_in_play[!is.na(models_in_play)]
  if (length(models_in_play) > 1L) {
    warning(sprintf(
      paste0(
        "build_habitat_lookup: this lookup draws on %d different models ",
        "(%s), so the habitat weights it returns are not one model's ",
        "judgement. Clear the cache with taxahabitat_clear_cache(), or pass ",
        "cache_tag = the model identifier so each model keeps its own entries."
      ),
      length(models_in_play), paste(models_in_play, collapse = "; ")
    ), call. = FALSE)
  }

  out <- dplyr::bind_rows(cache_hits, parsed)
  if (is.null(out) || nrow(out) == 0L) {
    out <- data.frame(taxon_name = character(0), stringsAsFactors = FALSE)
  } else {
    out <- out[order(match(out$taxon_name, taxon_list)), , drop = FALSE]
    rownames(out) <- NULL
    # habitat_breadth is DERIVED from the weight columns, never stored, so it is
    # recomputed here for every row rather than read back. Entries cached before
    # the column existed carry the weights but not the breadth, and bind_rows()
    # would fill those with NA -- silently, and permanently for any taxon whose
    # verdict is already cached. Deriving it instead means no cache-key bump and
    # no re-running the LLM over thousands of already-settled taxa.
    # Re-derive every compound from its cached parts under THIS call's rule:
    # a row cached under "max" must read "sum" when asked for it, and vice versa.
    if (length(probe$compounds %||% list()) > 0L) {
      out <- .derive_compound_weights(out, probe$compounds, compound_rule)
    }
    out[["habitat_breadth"]] <- .compute_habitat_breadth(out, out_hab_cols)
    # Declare the weight columns (see parse_hierarchical_habitat_response()).
    # bind_rows() drops attributes, so this is set after the combine, not
    # inherited from either input.
    attr(out, "habitat_cols") <- c(
      out_hab_cols,
      if ("Other_weight" %in% names(out)) "Other_weight"
    )
  }
  attr(out, "cache_summary") <- list(
    n_total = length(taxon_list),
    n_from_cache = if (is.null(cache_hits)) 0L else nrow(cache_hits),
    n_called = length(to_call),
    n_cached_new = n_cached_new,
    model = model_recorded,
    models = models_in_play,
    n_model_unknown = if (is.null(cache_dir)) 0L else n_model_unknown
  )
  out
}

#' Report and clear TaxaHabitat's on-disk habitat-verdict cache
#'
#' Lists, and optionally deletes, the per-taxon files written by
#' [build_habitat_lookup()] when it is given a `cache_dir`. Entries have no
#' built-in expiry -- a verdict stays valid until the scheme, covariates,
#' context, or `cache_tag` change, which changes its key and makes it a miss
#' anyway -- so pruning is about disk usage and about deliberately forcing a
#' fresh classification, not about correctness.
#'
#' @param cache_dir Character. The directory passed to
#'   [build_habitat_lookup()]'s `cache_dir`. Defaults to
#'   `tools::R_user_dir("TaxaHabitat", "cache")`, matching the sibling
#'   packages; workflows that pass a project-local directory should pass the
#'   same one here.
#' @param older_than_days Optional numeric. Delete only entries older than
#'   this many days. `NULL` (default) considers every entry.
#' @param dry_run Logical. `TRUE` reports what would be deleted without
#'   deleting it.
#' @param force Logical (default `FALSE`). Pass `TRUE` to clear a
#'   `cache_dir` that holds file(s) matching none of the recognized cache
#'   patterns -- see `TaxaTools::list_cache_files()`.
#' @return Invisibly, the inventory data frame
#'   (`TaxaTools::list_cache_files()` output) of the files considered.
#' @seealso [build_habitat_lookup()], `TaxaTools::report_and_clear_cache()`,
#'   `TaxaFlag::taxaflag_clear_cache()`
#' @export
#' @examples
#' \dontrun{
#' taxahabitat_clear_cache(dry_run = TRUE)
#' }
taxahabitat_clear_cache <- function(cache_dir = tools::R_user_dir("TaxaHabitat", "cache"),
                                    older_than_days = NULL,
                                    dry_run = FALSE,
                                    force = FALSE) {
  inv <- TaxaTools::list_cache_files(cache_dir, .taxahabitat_cache_patterns, force = force)
  TaxaTools::report_and_clear_cache(
    inv,
    label = "taxahabitat_clear_cache", cache_dir = cache_dir,
    older_than_days = older_than_days, dry_run = dry_run
  )
}

# ------------------------------------------------------------------------------
# Internal cache helpers (same shape as TaxaFlag's review cache)
# ------------------------------------------------------------------------------

#' Filename hash for a habitat cache key. Not relied on for correctness: the
#' full key is stored inside the file and checked on read.
#' @noRd
.habitat_cache_hash <- function(x) {
  ints <- utf8ToInt(x)
  n <- length(ints)
  if (n == 0L) {
    return("empty-0-0")
  }
  v <- as.numeric(ints)
  a <- sum(v * seq_len(n)) %% 2147483647
  b <- sum(v * rev(seq_len(n))) %% 1000000007
  sprintf("%010.0f-%010.0f-%06d", a, b, n)
}

#' Identify what will answer a habitat call
#'
#' The question TaxaFlag's \code{.review_reviewer_id()} answers, for the same
#' reason: a cached verdict carries no trace of the model that gave it, so a
#' provider tier later pointed at another model serves the first model's
#' answers under the second one's name.
#'
#' What it can and cannot see: a function from a loaded namespace is named by
#' that namespace and its formals, which identifies the FUNCTION, not the model
#' a tier resolves to at call time. Anything else is a closure the caller
#' wrote, and all that is visible of it is its source, so that is hashed. A
#' caller who needs the resolved model in the record passes it through
#' \code{cache_tag}.
#' @noRd
.habitat_model_id <- function(llm_fn) {
  if (!is.function(llm_fn)) {
    return(NA_character_)
  }
  env_name <- tryCatch(environmentName(environment(llm_fn)),
    error = function(e) ""
  )
  if (length(env_name) == 1L && !is.na(env_name) && nzchar(env_name) &&
    env_name %in% loadedNamespaces()) {
    return(paste(env_name,
      paste(deparse(args(llm_fn)), collapse = " "),
      sep = ":"
    ))
  }
  paste0("closure:", .habitat_cache_hash(paste(
    tryCatch(deparse(llm_fn), error = function(e) ""),
    collapse = "\n"
  )))
}

#' Read one cached habitat entry, verifying its full key
#'
#' Returns the whole entry, not just its row, so the caller can see which model
#' answered. \code{model} is \code{NULL} on an entry written before it was
#' recorded; the caller distinguishes that from a mismatch.
#' @noRd
.habitat_cache_read <- function(path, key) {
  if (!file.exists(path)) {
    return(NULL)
  }
  ent <- tryCatch(readRDS(path), error = function(e) NULL)
  if (is.null(ent) || !is.list(ent) || is.null(ent$key) || is.null(ent$row)) {
    return(NULL)
  }
  if (!identical(ent$key, key)) {
    return(NULL)
  }
  if (!is.data.frame(ent$row) || nrow(ent$row) != 1L) {
    return(NULL)
  }
  ent
}

#' @noRd
.habitat_cache_write <- function(path, key, row, model = NA_character_) {
  tryCatch(saveRDS(list(key = key, row = row, model = model), path),
    error = function(e) invisible(NULL)
  )
  invisible(NULL)
}

#' At most this many single-taxon re-asks per lookup step (SPEC_habitat_omissions_v1 (c); coordinator 12-18 cost guard): a header-only
#' answer to a full 60-taxon chunk would otherwise cost 60 calls. Omitted taxa beyond it are left unanswered and uncached (asked again
#' next run), with a warning naming the count.
#' @noRd
.HABITAT_REASK_MAX <- 5L

#' TRUE when `raw` is a response table with a header line (naming taxon_name) and no data row: a valid answer that lists nothing.
#' @noRd
.habitat_header_only <- function(raw) {
  if (!is.character(raw) || length(raw) != 1L || is.na(raw)) return(FALSE)
  l <- trimws(strsplit(gsub("```[a-zA-Z]*", "", raw), "\n", fixed = FALSE)[[1]])
  l <- l[nzchar(l)]
  length(l) == 1L && grepl("taxon_name", l[1L], ignore.case = TRUE) && grepl(",", l[1L], fixed = TRUE)
}

#' A "no_answer" entry (SPEC_habitat_omissions_v1 (d)): the model omitted the taxon twice (its chunk, then alone). Served only to
#' the SAME model id; another model (or an unknown id) asks again.
#' @noRd
.habitat_cache_write_no_answer <- function(path, key, taxon, model = NA_character_) {
  tryCatch(saveRDS(list(key = key, row = data.frame(taxon_name = taxon, stringsAsFactors = FALSE), model = model,
                        no_answer = TRUE, date = format(Sys.Date())), path),
    error = function(e) invisible(NULL)
  )
  invisible(NULL)
}


# ==============================================================================
# Habitat tree lookup (SPEC_habitat_tree_v1.1 step 5) -- internal
# ==============================================================================

#' One level-loop step: ask `taxa` the level-1 prompt (parent NULL) or the conditional prompt for `parent`, through the
#' v3 cache. Returns the answered rows (CONDITIONAL weights for a parent), the number of LLM calls, and the models behind them.
#' @noRd
.habitat_tree_ask <- function(taxa, tr, parent, llm_fn, cache_dir, extra_covariates, chunk_size, geographic_context,
                              cache_tag, pause_seconds, verbose, model_id) {
  ec <- if (is.null(parent)) extra_covariates else character(0)
  probe <- suppressMessages(build_habitat_prompt(taxa[1L], extra_covariates = ec, chunk_size = chunk_size,
                                                 geographic_context = geographic_context, habitat_tree = tr, parent = parent))
  shared_key <- paste(c("v3", cache_tag, parent %||% "<level1>", paste(probe$habitat_cols, collapse = "|"),
                        paste(sort(ec), collapse = "|"), geographic_context %||% ""), collapse = "")
  hits <- NULL; hit_models <- character(0); to_call <- taxa; keys <- paths <- NULL; no_answer <- character(0)
  if (!is.null(cache_dir)) {
    if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    keys <- paste(shared_key, taxa, sep = "")
    paths <- file.path(cache_dir, paste0(vapply(keys, .habitat_cache_hash, character(1)), "_habitat.rds"))
    hit_list <- list(); hit_idx <- integer(0)
    for (i in seq_along(paths)) {
      ent <- .habitat_cache_read(paths[i], keys[i])
      if (!is.null(ent) && isTRUE(ent$no_answer)) {
        # a no_answer entry is a hit only for the same, known model id; otherwise the taxon is asked again
        if (!is.na(model_id) && identical(ent$model, model_id)) { hit_idx <- c(hit_idx, i); no_answer <- c(no_answer, taxa[i]) }
        next
      }
      if (!is.null(ent)) {
        hit_idx <- c(hit_idx, i); hit_list[[length(hit_list) + 1L]] <- ent$row
        hit_models <- c(hit_models, ent$model %||% NA_character_)
      }
    }
    if (length(hit_idx)) { if (length(hit_list)) hits <- dplyr::bind_rows(hit_list); to_call <- taxa[-hit_idx] }
  }
  parsed <- NULL; n_calls <- 0L; n_new <- 0L; model_recorded <- model_id
  if (length(to_call)) {
    prompt <- build_habitat_prompt(to_call, extra_covariates = ec, chunk_size = chunk_size,
                                   geographic_context = geographic_context, habitat_tree = tr, parent = parent)
    n_calls <- as.integer(prompt$n_chunks)
    raw <- TaxaTools::prompt_api(prompt, llm_fn = llm_fn, pause_seconds = pause_seconds, verbose = verbose)
    .answered <- attr(raw, "model", exact = TRUE)
    .answered <- .answered[!is.na(.answered) & nzchar(.answered)]
    if (length(.answered)) model_recorded <- paste(sort(unique(.answered)), collapse = "; ")
    if (.habitat_header_only(raw)) {
      # the whole chunk omitted (a header-only table): every asked taxon goes to the single re-ask below (12-18; the parser stops
      # on a table without rows, which crashed a lookup whose only uncached taxon the model skipped)
      parsed <- NULL
    } else if (is.character(raw) && length(raw) == 1L && !is.na(raw) && nzchar(trimws(raw))) {
      parsed <- parse_hierarchical_habitat_response(
        raw, taxon_list = prompt$taxa, habitat_scheme = prompt,
        extra_covariates = if (length(ec)) ec else NULL,
        parent_rating = if (is.null(parent)) NULL else stats::setNames(rep(1, length(prompt$taxa)), prompt$taxa),
        match_variants = TRUE)
    } else {
      warning(sprintf("build_habitat_lookup: the LLM returned nothing usable for %s.",
                      if (is.null(parent)) "level 1" else sprintf("the children of '%s'", parent)), call. = FALSE)
    }
    # (c) SPEC_habitat_omissions_v1: each asked taxon still without an answer is asked ONCE more, alone (through the caller's
    # llm_fn, so an LLM guard counts it); (d) still missing -> a no_answer cache entry (model + date) and today's NA.
    ok_rows <- if (is.null(parsed) || !nrow(parsed)) character(0) else
      if ("Habitat" %in% names(parsed)) parsed$taxon_name[!is.na(parsed[["Habitat"]])] else parsed$taxon_name
    miss <- setdiff(to_call, ok_rows); failed <- character(0)
    if (length(miss) > .HABITAT_REASK_MAX) {
      over <- miss[-seq_len(.HABITAT_REASK_MAX)]; miss <- miss[seq_len(.HABITAT_REASK_MAX)]; failed <- over
      warning(sprintf(paste0("build_habitat_lookup: %d taxa omitted at %s; only the first %d are re-asked alone (cost cap); %d are left ",
                             "unanswered and uncached, to be asked again next run: %s"),
                      length(miss) + length(over), if (is.null(parent)) "level 1" else sprintf("'%s'", parent), .HABITAT_REASK_MAX,
                      length(over), paste(utils::head(over, 10), collapse = ", ")), call. = FALSE)
    }
    for (m in miss) {
      p1 <- suppressMessages(build_habitat_prompt(m, extra_covariates = ec, chunk_size = chunk_size,
                                                  geographic_context = geographic_context, habitat_tree = tr, parent = parent))
      raw1 <- TaxaTools::prompt_api(p1, llm_fn = llm_fn, pause_seconds = pause_seconds, verbose = verbose)
      n_calls <- n_calls + 1L
      got1 <- NULL
      if (is.character(raw1) && length(raw1) == 1L && !is.na(raw1) && nzchar(trimws(raw1))) {
        got1 <- tryCatch(suppressWarnings(parse_hierarchical_habitat_response(
          raw1, taxon_list = to_call, habitat_scheme = p1, extra_covariates = if (length(ec)) ec else NULL,
          parent_rating = if (is.null(parent)) NULL else stats::setNames(rep(1, length(to_call)), to_call), match_variants = TRUE)),
          error = function(e) NULL)
      }
      # no_answer ONLY on a VALID, PARSED response that omits the taxon (coordinator 12-18): a failed call (NA / empty raw) or an
      # unparseable response leaves the taxon unanswered and UNCACHED, so a transient error never blacklists it for this model
      # a header-only table is a VALID answer that omits the taxon (the parser stops on a table without rows)
      if (is.null(got1) && .habitat_header_only(raw1)) got1 <- data.frame(taxon_name = character(0), stringsAsFactors = FALSE)
      rows_m <- if (is.null(got1)) NULL else got1[got1$taxon_name %in% m, , drop = FALSE]
      ok_m <- if (is.null(rows_m) || !nrow(rows_m)) logical(0) else
        if ("Habitat" %in% names(rows_m)) !is.na(rows_m[["Habitat"]]) else rep(TRUE, nrow(rows_m))
      if (any(ok_m)) {
        parsed <- dplyr::bind_rows(parsed, rows_m[which(ok_m)[1L], , drop = FALSE])          # answered on the re-ask
      } else if (!is.null(got1) && !nrow(rows_m)) {
        no_answer <- c(no_answer, m)                                                        # a valid response that omits it
        if (!is.null(cache_dir)) { j <- match(m, taxa); .habitat_cache_write_no_answer(paths[j], keys[j], m, model_id) }
      } else {
        failed <- c(failed, m)                         # no response, unparseable, or its row unusable: uncached, asked again
      }
    }
    if (length(miss)) message(sprintf("build_habitat_lookup: %d omitted taxon/taxa re-asked alone at %s; %d omitted again (no_answer)%s; %d re-ask(s) failed (no response or unparseable; not cached, asked again next run)%s.",
                                      length(miss), if (is.null(parent)) "level 1" else sprintf("'%s'", parent), length(no_answer),
                                      if (length(no_answer)) paste0(" [", paste(utils::head(no_answer, 10), collapse = ", "), "]") else "",
                                      length(failed), if (length(failed)) paste0(" [", paste(utils::head(failed, 10), collapse = ", "), "]") else ""))
    if (!is.null(cache_dir) && !is.null(parsed) && nrow(parsed)) {
      pos <- match(parsed$taxon_name, taxa)
      for (k in which(!is.na(parsed[["Habitat"]]) & !is.na(pos))) {
        .habitat_cache_write(paths[pos[k]], keys[pos[k]], parsed[k, , drop = FALSE], model_recorded)
        n_new <- n_new + 1L
      }
    }
  }
  rows <- dplyr::bind_rows(hits, parsed)
  if (!is.null(rows) && nrow(rows)) rows <- rows[rows$taxon_name %in% taxa & !duplicated(rows$taxon_name), , drop = FALSE]
  list(rows = rows, cols = probe$habitat_cols, n_calls = n_calls, n_from_cache = if (is.null(hits)) 0L else nrow(hits),
       no_answer = unique(no_answer),
       n_new = n_new, models = unique(c(hit_models[!is.na(hit_models)], if (!is.null(parsed) && nrow(parsed)) model_recorded)),
       n_model_unknown = sum(is.na(hit_models)), model = model_recorded)
}

#' The level loop behind build_habitat_lookup(habitat_tree =)
#' @noRd
.build_habitat_lookup_tree <- function(taxon_list, habitat_tree, llm_fn, cache_dir, extra_covariates, chunk_size,
                                       geographic_context, cache_tag, pause_seconds, verbose) {
  tr <- as_habitat_tree(habitat_tree)
  r_min <- formals(build_habitat_prompt)$r_min
  model_id <- .habitat_model_id(llm_fn)
  ask <- function(taxa, parent) .habitat_tree_ask(taxa, tr, parent, llm_fn, cache_dir, extra_covariates, chunk_size,
                                                  geographic_context, cache_tag, pause_seconds, verbose, model_id)
  nt <- length(taxon_list)
  A <- matrix(NA_real_, nt, nrow(tr), dimnames = list(taxon_list, tr$node_id))
  rated <- vector("list", nt); names(rated) <- taxon_list
  max_parent_level <- max(tr$level[tr$node_id %in% tr$parent_id], 0L)
  calls <- stats::setNames(integer(max_parent_level + 1L), seq_len(max_parent_level + 1L))
  models <- character(0); n_unknown <- 0L; n_new <- 0L

  # level 1
  r1 <- ask(taxon_list, NULL)
  calls[["1"]] <- r1$n_calls; models <- c(models, r1$models); n_unknown <- n_unknown + r1$n_model_unknown; n_new <- n_new + r1$n_new
  l1 <- r1$rows
  if (is.null(l1) || !nrow(l1)) l1 <- data.frame(taxon_name = character(0), stringsAsFactors = FALSE)
  i1 <- match(taxon_list, l1$taxon_name)
  no_l1 <- taxon_list[is.na(i1)]
  if (length(no_l1)) warning(sprintf("build_habitat_lookup: no level-1 answer for %d taxon(s): %s; their ratings are NA.",
                                     length(no_l1), paste(utils::head(no_l1, 10), collapse = ", ")), call. = FALSE)
  for (k in r1$cols) A[, k] <- if (k %in% names(l1)) l1[[k]][i1] else NA_real_   # an all-omitted level 1 has no rating columns
  other_only <- !is.na(i1) & unname(rowSums(A[, r1$cols, drop = FALSE], na.rm = TRUE)) == 0

  # deeper levels: each internal node in tree order, parents before children
  for (pid in tr$node_id[order(tr$level)][tr$node_id[order(tr$level)] %in% tr$parent_id]) {
    kids <- tr$node_id[tr$parent_id %in% pid]
    r <- A[, pid]
    asked <- taxon_list[!is.na(r) & r > 0 & r >= r_min]
    got <- NULL
    if (length(asked)) {
      rk <- ask(asked, pid)
      lev <- as.character(tr$level[tr$node_id == pid] + 1L)
      calls[[lev]] <- calls[[lev]] + rk$n_calls
      models <- c(models, rk$models); n_unknown <- n_unknown + rk$n_model_unknown; n_new <- n_new + rk$n_new
      got <- rk$rows
      for (t in rk$no_answer) rated[[t]] <- c(rated[[t]], paste0("no_answer:", pid))
    }
    answered <- if (is.null(got) || !nrow(got)) character(0) else intersect(asked, got$taxon_name)
    missed <- setdiff(asked, answered)
    if (length(missed)) {
      warning(sprintf("build_habitat_lookup: no answer within '%s' for %d asked taxon(s): %s; their rating of '%s' is split evenly.",
                      pid, length(missed), paste(utils::head(missed, 10), collapse = ", "), pid), call. = FALSE)
    }
    for (t in answered) A[t, kids] <- unlist(got[match(t, got$taxon_name), kids]) * r[[t]]
    unif <- setdiff(taxon_list[!is.na(r)], answered)
    if (length(unif)) A[unif, kids] <- r[unif] / length(kids)
    for (t in unif[r[unif] > 0]) rated[[t]] <- c(rated[[t]], paste0("uniform:", pid))
  }

  out <- data.frame(taxon_name = taxon_list, A, check.names = FALSE, stringsAsFactors = FALSE)
  rownames(out) <- NULL
  for (k in c("Other_weight", "habitat_best_guess", if (!is.null(geographic_context)) "ecoregion_best_guess",
              intersect(extra_covariates, names(l1)))) {
    if (k %in% names(l1)) out[[k]] <- l1[[k]][i1]
  }
  out$rated_at <- ifelse(other_only, "other_only",
                         unname(vapply(rated, function(x) if (length(x)) paste(x, collapse = "; ") else "model", character(1))))
  out$rated_at[is.na(i1)] <- NA_character_
  out$rated_at[taxon_list %in% r1$no_answer] <- "no_answer:level1"   # SPEC_habitat_omissions_v1 (d): ratings stay NA, as before

  models <- unique(models[!is.na(models)])
  if (length(models) > 1L) {
    warning(sprintf(paste0("build_habitat_lookup: this lookup draws on %d different models (%s), so the habitat weights it ",
                           "returns are not one model's judgement. Clear the cache with taxahabitat_clear_cache(), or pass ",
                           "cache_tag = the model identifier."), length(models), paste(models, collapse = "; ")), call. = FALSE)
  }
  tips <- tr$node_id[!tr$node_id %in% tr$parent_id]
  attr(out, "habitat_tree") <- tr
  attr(out, "habitat_cols") <- c(tips, "Other_weight")
  attr(out, "part_cols") <- tips
  attr(out, "node_cols") <- tr$node_id
  attr(out, "cache_summary") <- list(
    n_total = nt, n_from_cache = r1$n_from_cache, n_called = sum(calls), n_cached_new = n_new,
    model = if (length(models)) paste(models, collapse = "; ") else model_id, models = models,
    n_model_unknown = if (is.null(cache_dir)) 0L else n_unknown, n_calls_by_level = calls)
  out
}
