# Helpers for the expert-review tests (action set, list mode, expert_assign,
# review_prompt_template). No test here makes a live LLM call: every llm_fn is
# a mock that reads the ids out of the prompt it is given and answers for them.

# The bracketed ids in a prompt, in order of first appearance ("E1", "L3", ...).
.er_ids <- function(prompt, prefix) {
  m <- regmatches(prompt, gregexpr(sprintf("\\[%s[0-9]+\\]", prefix), prompt))[[1]]
  unique(gsub("[][]", "", m))
}

# The ids a list-mode prompt asks to be answered (its NAMES TO ANSWER line).
.er_answer_ids <- function(prompt) {
  line <- regmatches(prompt, regexpr("NAMES TO ANSWER: [^\n]*", prompt))
  if (!length(line)) return(character(0))
  trimws(strsplit(sub("NAMES TO ANSWER: ", "", line, fixed = TRUE), ",", fixed = TRUE)[[1]])
}

# The name shown on the line carrying id `id` ("- [E2] Sebastes mystinus (rank: ...").
.er_name_of <- function(prompt, id) {
  line <- regmatches(prompt, regexpr(sprintf("\\[%s\\] [^\n(]*", id), prompt))
  trimws(sub(sprintf("[%s] ", id), "", line, fixed = TRUE))
}

# A counting mock. `answer(prompt, n)` returns the response text for call n.
# The response carries a "model" attribute, as TaxaTools::call_api() does.
.er_mock <- function(answer, model = "mock-model-1") {
  st <- new.env(parent = emptyenv())
  st$n <- 0L
  st$prompts <- list()
  fn <- function(prompt_str, ...) {
    st$n <- st$n + 1L
    st$prompts[[st$n]] <- prompt_str
    out <- answer(prompt_str, st$n)
    attr(out, "model") <- model
    out
  }
  list(fn = fn, state = st)
}

.er_json <- function(objs) {
  as.character(jsonlite::toJSON(objs, auto_unbox = TRUE, null = "null"))
}

# One action-set answer object.
.er_obj <- function(id, action, taxon = NULL, rank = NULL, source = NULL,
                    confidence = 0.9, reason = "test reason") {
  list(
    id = id, action = action, taxon = taxon, rank = rank, source = source,
    confidence = confidence, reason = reason
  )
}

# A mock that answers every id in the prompt with "keep".
.er_keep_all <- function(prefix = "E") {
  .er_mock(function(p, n) {
    ids <- if (identical(prefix, "L")) .er_answer_ids(p) else .er_ids(p, prefix)
    .er_json(lapply(ids, function(i) .er_obj(i, "keep")))
  })
}

.er_ctx <- list(geography = "Southern California coast", habitat = "coastal lagoon")

# Five reported calls from an unnamed method, with a TaxaID column that must
# never reach a method-blind prompt.
.er_calls <- function() {
  data.frame(
    observation_id = c("u1", "u2", "u3", "u4", "u5"),
    taxon = c("Fundulus lima", "Atherinops affinis", "Homo sapiens", "Gobiidae", "Atherinops affinis"),
    rank = c("species", "species", "species", "family", "species"),
    Site = c("Mugu", "Mugu", "Mugu", "Mugu", "Mugu"),
    consensus_posterior = c(0.123456, 0.654321, 0.111111, 0.987654, 0.654321),
    stringsAsFactors = FALSE
  )
}

# A hit table: three observations, the first with a posterior column that must
# never be sent.
.er_hits <- function() {
  data.frame(
    observation_id = c("u1", "u1", "u1", "u2", "u2", "u3"),
    taxon = c("Fundulus lima", "Fundulus parvipinnis", "Fundulus heteroclitus",
              "Atherinops affinis", "Leuresthes tenuis", "Homo sapiens"),
    identity = c(99.0, 97.5, 95.1, 99.0, 97.9, 100),
    coverage = c(100, 100, 98, 100, 100, 100),
    consensus_posterior = c(0.424242, 0.313131, 0.262626, 0.515151, 0.484848, 1),
    stringsAsFactors = FALSE
  )
}
