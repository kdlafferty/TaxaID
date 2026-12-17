# =============================================================================
# sampling_group.R -- shared sampling-group classifier
# =============================================================================
#
# `sampling_group` sets the shared-effort denominator, one kernel fit per
# group, and each group's own dark-diversity floor (TaxaExpect). This file is
# the single package-level home for that classification logic: ONE
# classifier, ONE scheme object, package-tested, so every caller across
# TaxaID gets the exact same rule set.
#
# The clauses below encode taxonomic quirks that are easy to get wrong
# silently -- see default_sampling_scheme()'s own documentation for what
# each one is guarding against.

# =============================================================================
# default_sampling_scheme()
# =============================================================================

#' Ochrophyta classes with no group before S6b 6.8 (refused by the kingdom guard under both taxonomies): unicellular
#' stramenopile algae -> phytoplankton; the mostly filamentous/benthic Xanthophyceae and Schizocladiophyceae -> macroalgae.
#' From COL's accepted classes under Ochrophyta (S6b_6_8_class_table, 12-16); Kevin's decision 2y (12-16).
#' @noRd
.OCHROPHYTA_PHYTO_CLASSES <- c(
  "Aurearenophyceae", "Bolidophyceae", "Chrysomeridophyceae", "Chrysomerophyceae", "Chrysoparadoxophyceae",
  "Chrysophyceae", "Dictyochophyceae", "Eustigmatophyceae", "Olisthodiscophyceae", "Pelagophyceae",
  "Phaeosacciophyceae", "Phaeothamniophyceae", "Picophagea", "Picophagophyceae", "Pinguiophyceae",
  "Raphidophyceae", "Synchromophyceae"
)
#' @noRd
.OCHROPHYTA_MACRO_CLASSES <- c("Xanthophyceae", "Schizocladiophyceae")


#' Default Sampling-Group Classification Scheme
#'
#' Returns the package's default sampling-group scheme: an ORDERED list of
#' rules (first-match-wins, exactly like the \code{dplyr::case_when()} it
#' replaces) that classifies a taxon's kingdom/phylum/class/order into one of
#' ten detection-process groups (encoded as eleven ordered rules --
#' \code{"parasites"} has two, by design, since it is reached via two
#' unrelated clauses), or a catch-all. See Details for clause-specific
#' rationale.
#'
#' @section Shape:
#' The returned object is a list with three elements:
#' \describe{
#'   \item{\code{rules}}{An ORDERED list of rules. Each rule is
#'     \code{list(group = "<name>", when = list(<clause>, <clause>, ...))}.
#'     The \code{when} clauses are OR'd together (a rule fires if ANY clause
#'     matches); a clause is a named list mapping a rank
#'     (\code{kingdom}/\code{phylum}/\code{class}/\code{order}) to a character
#'     vector of values, and the ranks WITHIN one clause are AND'd together. A
#'     literal \code{NA} as a clause's value for a rank means "this rank is
#'     missing" (\code{is.na()}), not "match nothing" -- this is what lets the
#'     class-less-Chordata fish clause (\code{phylum == "Chordata"} AND
#'     \code{class} missing) be expressed faithfully. Example:
#'     \preformatted{
#'     list(
#'       group = "fishes",
#'       when = list(
#'         list(class = c("Actinopteri", "Elasmobranchii", ...)),
#'         list(phylum = "Chordata", class = NA)
#'       )
#'     )
#'     }
#'   }
#'   \item{\code{catch_all}}{The group name used when no rule matches
#'     (\code{"macroinvertebrates"}).}
#'   \item{\code{rules}}{...and note that a rule may read a rank outside
#'     \code{assign_sampling_group()}'s \code{rank_cols} -- the Hydrozoa
#'     rules read \code{family}. Such a column is read AS SUPPLIED: with
#'     \code{harmonise = TRUE} only kingdom, phylum, class and order are
#'     rewritten to the backbone, so a family clause still matches the
#'     caller's own spelling. \strong{A rank the table does not carry means
#'     its clauses cannot fire}: supply no \code{family} column and
#'     \code{Porpitidae} and \code{Velellidae} fall through to the
#'     hydroid-order rule and come out as \code{"macroinvertebrates"} rather
#'     than \code{"zooplankton"}. \code{assign_sampling_group(verbose =
#'     TRUE)} names any such rank once.}
#'   \item{\code{animal_phyla}}{Character vector of animal phylum names, used
#'     by \code{\link{assign_sampling_group}} when a catch-all row's KINGDOM
#'     cannot decide animal from non-animal (a domain label such as
#'     \code{"Eukaryota"}, or no usable value) and the phylum must. A closed
#'     set, which is what lets "not in this list" be a confident non-animal
#'     conclusion instead of an open-ended list of everything that is not an
#'     animal.}
#'   \item{\code{kingdom_guard_vocabulary}}{Character vector of kingdom values
#'     considered "animal" for the kingdom guard (see
#'     \code{\link{assign_sampling_group}}'s \code{kingdom_guard} argument):
#'     \code{c("Animalia", "Metazoa")}.}
#' }
#'
#' @section First-match-wins contract:
#' \code{rules} is evaluated top to bottom, exactly like a
#' \code{dplyr::case_when()}: a row is assigned to the FIRST rule whose
#' \code{when} clauses match, and every later rule is skipped for that row --
#' even if a later rule would also have matched. This is a real, load-bearing
#' property of the original classifier (e.g. a taxon that matches both a
#' specific rule and a later, broader one always takes the specific one), and
#' \code{\link{assign_sampling_group}} preserves it exactly.
#'
#' @section Class-level vs. phylum-level rules:
#' Two traps this scheme's clauses are written to avoid:
#' \itemize{
#'   \item \strong{Bacillariophyceae (diatoms) -> \code{"phytoplankton"}}.
#'     \strong{Trap}: GBIF places diatoms in phylum \strong{Ochrophyta}, the
#'     SAME phylum as the kelps/rockweeds (Phaeophyceae, classified as
#'     \code{"macroalgae"} above). A phylum-level rule for either group would
#'     be wrong in one direction or the other -- it would either exclude the
#'     diatoms or admit the kelps into the wrong group. This MUST be a
#'     class-level rule, and it is: the diatom clause names
#'     \code{class = "Bacillariophyceae"} only, never
#'     \code{phylum = "Ochrophyta"}.
#'     The other Ochrophyta classes are named one by one the same way: the
#'     unicellular ones (Chrysophyceae, Dictyochophyceae, Raphidophyceae,
#'     Pelagophyceae and 13 more) are \code{"phytoplankton"}, Xanthophyceae and
#'     Schizocladiophyceae (mostly filamentous, benthic) are \code{"macroalgae"}.
#'   \item \strong{Copepoda -> \code{"zooplankton"}}. GBIF's current backbone
#'     names this class \code{"Hexanauplia"}; NCBI's backbone names it
#'     \code{"Copepoda"}. Both spellings are added to the SAME zooplankton
#'     clause, so the classifier works whichever backbone the input taxonomy
#'     came from. \code{"Copepoda"} is also found live in real GBIF-backbone
#'     occurrence data, not only in NCBI match objects, which is why it is
#'     added to the rule directly rather than only handled via
#'     \code{harmonise = TRUE}.
#' }
#'
#' @return A sampling-group scheme object; see Shape above.
#' @seealso \code{\link{assign_sampling_group}}
#' @export
#'
#' @examples
#' scheme <- default_sampling_scheme()
#' length(scheme$rules)
#' scheme$catch_all
default_sampling_scheme <- function() {
  list(
    rules = list(
      # Seagrasses (Zosteraceae, Posidoniaceae, etc.)
      list(
        group = "sea_grasses",
        when = list(list(order = "Alismatales"))
      ),

      # Vascular & non-vascular land plants, including the monocots
      # (Liliopsida) -- Poales (Poa, Carex), Arecales (Washingtonia) and the
      # rest, not just the seagrass order Alismatales.
      #
      # ORDERING MATTERS AND IS LOAD-BEARING: a seagrass carries BOTH class
      # Liliopsida and order Alismatales (verified live against GBIF's
      # backbone for Zostera marina, Phyllospadix torreyi and Posidonia
      # oceanica), so it is only the first-match-wins contract that keeps
      # seagrasses in "sea_grasses" rather than being swept in here by the
      # Liliopsida clause below. Do not reorder these two rules.
      list(
        group = "other_vascular_plants",
        when = list(list(class = c(
          "Magnoliopsida", "Liliopsida", "Pinopsida", "Cycadopsida",
          "Polypodiopsida", "Lycopodiopsida", "Bryopsida", "Sphagnopsida",
          "Marchantiopsida", "Jungermanniopsida", "Anthocerotopsida",
          "Haplomitriopsida"
        )))
      ),

      # Macroalgae (benthic seaweeds -- red/green/charophyte/brown).
      # "Phaeophyceae" (brown algae/kelp, e.g. Sargassum/Undaria) sits under
      # phylum Ochrophyta in GBIF's current backbone but is classified here
      # by class, alongside the other macroalgal classes.
      list(
        group = "macroalgae",
        when = list(list(class = c(
          "Florideophyceae", "Bangiophyceae", "Compsopogonophyceae",
          "Ulvophyceae", "Charophyceae", "Phaeophyceae", .OCHROPHYTA_MACRO_CLASSES
        )))
      ),

      # Phytoplankton / microalgae. "Dinophyceae" (dinoflagellates) sits
      # under phylum Myzozoa in GBIF's current backbone but is classified
      # here by class. "Bacillariophyceae" (diatoms) is included below.
      #
      # GBIF's accepted class for this lineage is "Zygnematophyceae"
      # (verified via Spirogyra communis -> class Zygnematophyceae, order
      # Zygnematales); "Zygnemophyceae" matches nothing in GBIF's backbone
      # and is not used here.
      #
      # TRAP: GBIF places diatoms in phylum Ochrophyta -- the SAME phylum as
      # the kelps (Phaeophyceae, in "macroalgae" above) -- so this MUST stay
      # a class-level rule. A phylum-level Ochrophyta rule in either
      # direction would be wrong: it would exclude the rockweeds or admit
      # the diatoms into the wrong group.
      list(
        group = "phytoplankton",
        when = list(
          list(phylum = c("Chlorophyta", "Prasinodermophyta")),
          list(class = c(
            "Stylonematophyceae", "Rhodellophyceae", "Klebsormidiophyceae",
            "Coleochaetophyceae", "Chlorokybophyceae", "Mesostigmatophyceae",
            "Zygnematophyceae", "Dinophyceae"
          )),
          list(class = "Bacillariophyceae"), # diatoms
          list(class = .OCHROPHYTA_PHYTO_CLASSES) # unicellular stramenopile algae (S6b 6.8 A(2), Kevin 2y 12-16)
        )
      ),

      # Non-target tetrapods. The group is named for the two classes it began
      # with; amphibians and reptiles are the same DETECTION process -- tetrapod
      # DNA arriving incidentally in a water or sediment sample -- and belong
      # in the same prior stratum rather than in their own thin one. Without
      # them they reached the catch-all and were called
      # "macroinvertebrates": a turtle classed as a benthic invertebrate.
      # Class and order spellings both, because backbones disagree on where
      # the reptile ranks sit.
      #
      # AHEAD of the fishes rule, deliberately. That rule's last clause
      # reads "Chordata with no class" as a ray-finned fish, which is
      # right for GBIF's class-less actinopterygians -- but it would also
      # swallow a turtle supplied as order Testudines with no class, and
      # did, until this rule was moved above it. A named tetrapod order is
      # more specific evidence than the absence of a class.
      list(
        group = "birds_mammals",
        when = list(list(class = c("Aves", "Mammalia")))
      ),

      # Amphibians and reptiles: their OWN group, not pooled into
      # birds_mammals. The detection process is the same -- tetrapod DNA
      # arriving incidentally in a water or sediment sample -- so pooling was
      # defensible and was the first proposal. Kevin chose a separate group,
      # named as CalIntertidal names it, because a drop log reading
      # "birds_mammals" for a frog is a group label that lies, and a label
      # that lies is worse than a thin stratum.
      #
      # The reptile names appear at BOTH ranks and must be listed at both:
      # GBIF's backbone carries CLASS Testudines with order NA, so a rule that
      # knew Testudines only as an order left those rows in the catch-all --
      # two real 18S rows, found by measuring against the data rather than by
      # reading the rule. Lepidosauria is NCBI's class for the squamates.
      list(
        group = "other_vertebrates",
        when = list(
          list(class = c(
            "Amphibia", "Reptilia", "Lepidosauria",
            "Testudines", "Squamata", "Crocodylia"
          )),
          # Guarded on a missing class, the way the fishes rule guards its own
          # class-less-Chordata clause. Without the guard an explicit fish
          # CLASS would lose to a contradictory reptile ORDER, because this
          # rule runs first: class is the more reliable rank, so a row
          # carrying both should follow the class. Only contradictory taxonomy
          # can reach it, but it should resolve the sane way when it does.
          list(
            order = c("Testudines", "Squamata", "Crocodylia", "Rhynchocephalia"),
            class = NA_character_
          )
        )
      ),

      # Fishes. GBIF's backbone carries NO class at all for the ray-finned
      # fishes (its Actinopterygii/Actinopteri node is not an accepted
      # backbone class) and names the cartilaginous fishes "Elasmobranchii",
      # not "Chondrichthyes" -- both are covered below, and the
      # class-less-Chordata clause catches ray-finned fishes lacking a class.
      # Tunicates (Ascidiacea), birds (Aves) and mammals (Mammalia) all DO
      # carry a class, so the class-less-Chordata fallback below cannot
      # swallow them.
      list(
        group = "fishes",
        when = c(list(
          # S6b 6.7: plus every Catalogue of Life fish class (COL gives ray-finned fishes a class)
          list(class = union(c(
            "Actinopteri", "Actinopterygii", "Teleostei", "Chondrichthyes",
            "Elasmobranchii", "Holocephali", "Myxini", "Petromyzonti",
            "Cephalaspidomorphi", "Sarcopterygii", "Coelacanthi", "Dipneusti"
          ), .COL_FISH_CLASSES))),
          # S6b 6.8 B: the class-less-Chordata fallback is a BACKBONE artefact (no class for ray-finned fishes). COL gives every
          # chordate a class, so under COL a Chordata row with no class is a data gap: it goes to the catch-all, with a message.
          if (identical(taxaid_gbif_taxonomy(), .GBIF_BACKBONE_CHECKLIST)) list(list(phylum = "Chordata", class = NA_character_))
        )
      ),


      # Terrestrial arthropods
      list(
        group = "terrestrial_arthropods",
        when = list(list(class = c(
          "Insecta", "Arachnida", "Collembola", "Chilopoda",
          # Millipedes and diplurans sat beside the centipedes in nature and
          # nowhere in this scheme, so the catch-all called them
          # "macroinvertebrates" -- which in a marine study means a benthic
          # marine invertebrate, not a terrestrial myriapod.
          "Diplopoda", "Diplura"
        )))
      ),

      # Parasites (monogeneans, cestodes, trematodes, parasitic copepods, myxozoans)
      list(
        group = "parasites",
        when = list(
          # S6b 6.8: Pentastomida is the Catalogue of Life class of the pentastomid orders below (COL has no such orders).
          # Siphonostomatoida (parasitic copepods) has NO COL equivalent: under COL those copepods fall to "zooplankton" (class
          # Copepoda); mapping it to Copepoda would make every copepod a parasite.
          list(class = c("Monogenea", "Cestoda", "Trematoda", "Pentastomida",
                         "Myxozoa", "Branchiura")), # COL classes (S6b 6.8 A(2), Kevin 2y 12-16): myxozoans, fish lice
          list(order = c(
            "Siphonostomatoida", "Poecilostomatoida", "Bivalvulida",
            "Multivalvulida", "Porocephalida", "Raillietiellida"
          ))
        )
      ),

      # Zooplankton. GBIF's current backbone calls this class Hexanauplia;
      # NCBI's calls it Copepoda. Both spellings appear in real data, so
      # both map to the same group.
      # Hydrozoa spans two habits and one group cannot hold both: benthic
      # colonial hydroids belong with the macroinvertebrates, while
      # hydromedusae and siphonophores are plankton. First match wins, so the
      # order of these three clauses IS the rule:
      #   1. the floating families, which are Anthoathecata but pelagic;
      #   2. the two hydroid orders, which would otherwise fall to the
      #      zooplankton CLASS clause below;
      #   3. the rest of Hydrozoa, still zooplankton, via that clause.
      # Reversing 1 and 2 would send Porpita and Velella -- by-the-wind
      # sailors, unambiguously pelagic -- to the benthos.
      list(
        group = "zooplankton",
        when = list(list(family = c("Porpitidae", "Velellidae", "Hydridae")))
      ),
      list(
        group = "macroinvertebrates",
        when = list(list(order = c("Leptothecata", "Anthoathecata")))
      ),

      list(
        group = "zooplankton",
        when = list(
          list(order = c("Euphausiacea", "Pteropoda")),
          list(class = c(
            "Hexanauplia", "Copepoda", "Appendicularia", "Hydrozoa",
            "Cubozoa", "Scyphozoa", "Branchiopoda", "Ostracoda"
          )),
          list(phylum = c("Ctenophora", "Chaetognatha")),
          # Alveolates (ciliates, dinoflagellates, apicomplexans)
          list(phylum = c("Ciliophora", "Protalveolata")),
          list(class = c("Intramacronucleata", "Postciliodesmatophora"))
        )
      ),

      # Apicomplexan parasites
      list(
        group = "parasites",
        when = list(
          list(phylum = "Apicomplexa"),
          list(class = "Perkinsea")
        )
      ),

      # Meiofauna
      list(
        group = "meiofauna",
        when = list(
          list(phylum = c(
            "Nematoda", "Tardigrada", "Gastrotricha", "Kinorhyncha",
            "Xenacoelomorpha", "Priapulida"
          )),
          list(class = "Eurotatoria")
        )
      )
    ),
    catch_all = "macroinvertebrates",
    kingdom_guard_vocabulary = c("Animalia", "Metazoa"),
    # The animal phyla, for the phylum fallback in assign_sampling_group():
    # when a row reaches the catch-all and its KINGDOM is uninformative (a
    # domain label, or missing), the PHYLUM decides. This list is reference
    # taxonomy, not a rule about any dataset -- the animal phyla are a closed
    # set, which is what makes "not in this list" a confident non-animal
    # conclusion and spares us an unbounded non-animal list. Both GBIF and
    # NCBI spellings where they differ, and the junior synonyms both backbones
    # still emit.
    animal_phyla = c(
      "Acanthocephala", "Annelida", "Arthropoda", "Brachiopoda", "Bryozoa",
      "Chaetognatha", "Chordata", "Cnidaria", "Ctenophora", "Cycliophora",
      "Dicyemida", "Echinodermata", "Echiura", "Ectoprocta", "Entoprocta",
      "Gastrotricha", "Gnathostomulida", "Hemichordata", "Kamptozoa",
      "Kinorhyncha", "Loricifera", "Micrognathozoa", "Mollusca", "Myxozoa",
      "Nematoda", "Nematomorpha", "Nemertea", "Onychophora", "Orthonectida",
      "Phoronida", "Placozoa", "Platyhelminthes", "Porifera", "Priapulida",
      "Rhombozoa", "Rotifera", "Sipuncula", "Tardigrada", "Xenacoelomorpha",
      # Junior synonyms and superseded names the backbones still emit. Each is
      # the SAME phylum under another name, so leaving one out would read as a
      # confident non-animal and drop the row.
      "Acoelomorpha", "Nemertinea", "Rhynchocoela", "Aschelminthes",
      "Pogonophora", "Vestimentifera", "Myzostomida", "Craniata",
      "Vertebrata", "Urochordata", "Tunicata", "Cephalochordata",
      "Hyolitha", "Monoblastozoa", "Salinella"
    )
  )
}


# =============================================================================
# assign_sampling_group()
# =============================================================================

#' Assign Sampling Groups from Taxonomic Rank Columns
#'
#' Classifies each row of a taxonomy table into a \code{sampling_group}
#' (the shared-effort denominator, kernel-fit group, and dark-diversity-floor
#' group used throughout the TaxaID ecosystem) using an ordered,
#' first-match-wins rule scheme -- see \code{\link{default_sampling_scheme}}.
#' This is the single package-level home for this classification logic, so
#' every caller uses the exact same rule set.
#'
#' @param taxonomy A data frame (or tibble) with at least some of the columns
#'   named in \code{rank_cols}. Returned as-is with a new \code{sampling_group}
#'   column added.
#' @param scheme A sampling-group scheme object; see
#'   \code{\link{default_sampling_scheme}} for the required shape. Supply a
#'   custom scheme (e.g. \code{default_sampling_scheme()} with an appended or
#'   edited rule) to override the default classification -- the whole
#'   \code{rules}/\code{catch_all}/\code{kingdom_guard_vocabulary} object is
#'   used exactly as supplied, with no merging against the default.
#' @param rank_cols Character vector of taxonomic rank columns to read, in
#'   COARSE-TO-FINE order. Default \code{c("kingdom", "phylum", "class",
#'   "order")} -- the four ranks every rule in \code{default_sampling_scheme()}
#'   reads. A column absent from \code{taxonomy} is treated as entirely
#'   \code{NA} (never an error), so a taxonomy table missing e.g. \code{order}
#'   still classifies on the ranks it does have.
#' @param kingdom_guard Logical, default \code{TRUE}. When a row reaches the
#'   catch-all (\code{scheme$catch_all}, normally \code{"macroinvertebrates"})
#'   and its \code{kingdom} is NOT one of \code{scheme$kingdom_guard_vocabulary}
#'   (default \code{c("Animalia", "Metazoa")}), the row's \code{sampling_group}
#'   is set to \code{NA} instead of the catch-all. \strong{This is the single
#'   mechanism that closes the open-ended protist tail}: rather than
#'   enumerating every non-animal class GBIF's backbone might ever produce
#'   (Heliozoa, Amoebozoa, Ascomycota, Chytridiomycota, Foraminifera, ... --
#'   an unbounded and ever-growing list), any row whose kingdom is not
#'   plausibly an animal is refused the animal-flavoured catch-all
#'   ("macroinvertebrates" literally means "not a vertebrate ANIMAL") and
#'   surfaced as \code{NA} instead, where it is visible to a caller auditing
#'   unmatched rows rather than silently, indefinitely counted as a benthic
#'   invertebrate.
#'
#'   Where the kingdom cannot settle it -- \code{"Eukaryota"} or
#'   \code{"Eukarya"}, which are true of every taxon here and so say nothing,
#'   or no usable value at all -- the PHYLUM decides instead, against
#'   \code{scheme$animal_phyla}, trimmed and case-insensitively. The kingdom
#'   comparisons are trimmed and case-insensitive too, so a mis-cased or
#'   space-padded kingdom is not mistaken for an unrecognised one.
#'   \code{"Bacteria"} and \code{"Archaea"} are NOT in that set: they settle
#'   the question outright, so the allowlist refuses them and the phylum is
#'   never consulted. A scheme carrying no \code{animal_phyla} borrows
#'   \code{default_sampling_scheme()}'s list, with a message, rather than
#'   treating every phylum as non-animal. A known animal phylum keeps the catch-all; an
#'   informative phylum that is not an animal one is refused, which is a
#'   conclusion rather than a default because the animal phyla are a closed
#'   set; and a phylum that is itself missing or a placeholder is refused with
#'   \code{sampling_group_basis = "unknown_phylum"}, because no decision is
#'   possible and saying so is better than guessing either way. A row with no
#'   usable taxonomy is therefore visible to a caller auditing unmatched rows,
#'   which is what the guard was always for, rather than being counted
#'   indefinitely as a benthic invertebrate.
#'
#'   A missing kingdom VALUE and a missing kingdom COLUMN are different
#'   statements, and are treated differently. A row whose \code{kingdom} is
#'   \code{NA} is decided on its phylum, as above. A \code{taxonomy} with no
#'   \code{kingdom} column at all is still decided on its phylum if it HAS a
#'   \code{phylum} column; only when BOTH columns are absent -- a
#'   class/order-only table, which this function supports -- is there nothing
#'   to decide on, and then every unmatched row keeps the catch-all, with one
#'   warning naming the columns it could not find.
#'
#'   Note for a caller with a DOWNSTREAM gate that drops units whose every
#'   candidate is out of scope: a candidate whose only in-scope status would
#'   come from a bare domain label is out of scope here, so such a gate can
#'   drop a whole unit, and its own identity hold should be set.
#'
#'   Set \code{kingdom_guard = FALSE} to make every unmatched row (any
#'   kingdom, including \code{NA}) become the catch-all instead; that
#'   disables the phylum fallback with it.
#' @param harmonise Logical, default \code{FALSE}. When \code{TRUE},
#'   \code{taxonomy} is harmonised to \code{scheme}'s backbone BEFORE
#'   classification, via \code{\link{verify_taxon_names}(backbone_id =
#'   backbone_id)} -> \code{\link{change_backbone}()}. This lets an
#'   NCBI-backbone match object (e.g.
#'   one carrying \code{class = "Copepoda"}, \code{class =
#'   "Thalassiosirophyceae"}, or kingdom \code{"Chromista"}/\code{"Protozoa"}
#'   in vocabulary the default scheme does not otherwise recognise) be
#'   classified correctly against a GBIF-vocabulary scheme, at a real cost:
#'   \strong{one backbone name-verification lookup per unique value at the
#'   finest available rank in \code{rank_cols}} (so, typically, one call per
#'   unique \code{order} value -- cheap relative to a per-species lookup, but
#'   not free, and it is a live API call unless \code{cache_dir} serves it
#'   from a prior run). \code{harmonise} is OFF by default specifically
#'   because of this cost -- most callers already have GBIF-vocabulary
#'   taxonomy and gain nothing from paying it. A rank name that fails to
#'   resolve keeps its ORIGINAL value rather than becoming \code{NA} (matches
#'   the source and never silently loses taxonomy), and so does one the
#'   backbone resolves at the WRONG RANK -- see the \emph{Rank agreement}
#'   section, which is what stops a homonym at another rank from overwriting
#'   the row's whole lineage.
#' @param backbone_id Integer backbone ID passed to
#'   \code{\link{verify_taxon_names}} when \code{harmonise = TRUE}. Default:
#'   the session taxonomy's name source (1, Catalogue of Life, by default; 11,
#'   GBIF, under the Backbone; see \code{\link{taxaid_gbif_taxonomy}}), which
#'   \code{default_sampling_scheme()}'s vocabulary covers. Ignored when
#'   \code{harmonise = FALSE}.
#' @param cache_dir Optional directory for a persistent, content-keyed cache
#'   of the harmonisation lookup (one \code{.rds} file, keyed on the sorted
#'   unique rank names actually resolved) -- only used, and only relevant,
#'   when \code{harmonise = TRUE}. \code{NULL} (default) does no caching, so
#'   every call re-resolves every unique name.
#' @param verbose Logical, default \code{TRUE}. Print one table of the
#'   resulting \code{sampling_group} counts (including the \code{NA} count)
#'   after classification, and progress messages during harmonisation.
#' @param decisions Only relevant when \code{harmonise = TRUE} and
#'   \code{backbone_id = 4} (NCBI) -- forwarded verbatim to
#'   \code{\link{verify_taxon_names}}'s own \code{decisions} parameter. This
#'   function grows no prompt or resolution logic of its own for an NCBI
#'   name collision.
#'
#' @return \code{taxonomy} (or its harmonised copy, when \code{harmonise =
#'   TRUE}) with TWO new character columns added.
#'
#'   \code{sampling_group}: \code{NA} where no rule matched AND the kingdom
#'   guard or the phylum fallback refused the row; otherwise always one of the
#'   group names in \code{scheme$rules} or \code{scheme$catch_all}.
#'
#'   \code{sampling_group_basis}: WHY that value, so that a caller counting
#'   dropped rows can say which decision dropped them rather than only how
#'   many. One of \code{"rule"} (a scheme rule matched, at any rank),
#'   \code{"catch_all"} (no rule matched and the kingdom was an accepted
#'   animal one), \code{"kingdom_guard"} (refused on an informative
#'   non-animal kingdom), \code{"phylum_animal"} (the kingdom could not
#'   decide and the phylum is an animal one, so the catch-all stands),
#'   \code{"phylum_non_animal"} (refused on the phylum) or
#'   \code{"unknown_phylum"} (neither rank could decide; see
#'   \code{kingdom_guard}).
#'
#' @section Empty-string normalisation:
#' \code{""} is normalised to \code{NA} across every present \code{rank_cols}
#' column BEFORE classification. Real GBIF-derived taxonomy stores
#' "unclassified at this rank" as an empty string, not \code{NA} -- the same
#' real-data quirk \code{TaxaAssign::join_priors()} already normalises this
#' way. This is
#' behaviour-neutral for every \code{==}/\code{\%in\%} test in the scheme
#' (\code{""} and \code{NA} both fail them identically), but it is what lets
#' the class-less-Chordata fish clause be written honestly as "class is
#' missing" rather than as a fragile \code{class != ""} check.
#'
#' @section Backbone-mismatch detection (\code{harmonise = FALSE}):
#' When \code{harmonise = FALSE}, this function makes two cheap, static checks
#' for signs the input taxonomy is NOT in the scheme's expected GBIF vocabulary,
#' and emits ONE warning (naming what it saw) if either fires: (1) a
#' \code{taxonomy_backbone} attribute on \code{taxonomy} that does not look like
#' GBIF/backbone 11; (2) a class value GBIF's backbone is known NOT to carry:
#' \code{"Thalassiosirophyceae"}, \code{"Bigyra"} or \code{"Phytomastigophora"}.
#' \strong{\code{"Copepoda"} is deliberately NOT used as a mismatch signal}:
#' although NCBI-flavoured, it also occurs in GBIF-backbone occurrence data, so
#' it is handled directly in the zooplankton rule (see
#' \code{\link{default_sampling_scheme}}), and treating it as a symptom would
#' warn falsely on correct GBIF input. The check is a heuristic, not
#' exhaustive, and it errs toward naming what it saw. Passing
#' \code{harmonise = TRUE} (or verifying the input's backbone directly) is the
#' reliable fix, not a substitute for reading the warning.
#'
#' @section Rank agreement (\code{harmonise = TRUE}):
#' The harmoniser resolves each row's finest available rank NAME and then
#' overwrites \code{kingdom}/\code{phylum}/\code{class}/\code{order} from the
#' lineage the backbone returns. That is safe only if the backbone's answer is
#' about the SAME TAXON the probe column named, so a resolution is accepted only
#' when one of two things holds:
#' \enumerate{
#'   \item \code{\link{verify_taxon_names}}'s \code{matched_rank} equals the
#'     rank of the probe column. This is the ordinary case, and it keeps
#'     SYNONYM resolution working: an outdated spelling resolves to the
#'     backbone's accepted name, which is not the name that was asked about, so
#'     only the rank can vouch for it.
#'   \item The rank differs, but the returned lineage carries the probe name
#'     ITSELF at the probe's own rank. That is a same-clade duplication rather
#'     than a homonym: GBIF holds a genus \emph{Spionidae} inside family
#'     Spionidae and a genus \emph{Arthropoda} inside phylum Arthropoda, so the
#'     terminal match is a genus while every rank above it is the lineage the
#'     row already had.
#' }
#' A row failing both keeps its ORIGINAL taxonomy, the same fallback an
#' unresolved name gets, and is named in a warning.
#'
#' The gate exists because of cross-lineage homonyms, which would otherwise
#' rewrite a whole lineage into an unrelated one. For example, GBIF's backbone
#' contains a tachinid \strong{fly genus} named \emph{Polychaeta}
#' (\code{Animalia|Arthropoda|Insecta|Diptera|Tachinidae|Polychaeta}). Without
#' the gate, a row whose \code{class} reads \code{"Polychaeta"} (the annelid
#' class, correct in NCBI) would match that genus and have its lineage
#' overwritten (\code{Annelida} -> \code{Arthropoda}, \code{Polychaeta} ->
#' \code{Insecta}, and a fabricated \code{order = "Diptera"}), be grouped as
#' \code{terrestrial_arthropods}, and, because a downstream marine filter reads
#' the harmonised phylum/class, be silently dropped from the species list.
#' Other NCBI-side names with the same hazard:
#' \tabular{lll}{
#'   \strong{name} \tab \strong{column rank} \tab \strong{what GBIF matched} \cr
#'   Polychaeta \tab class \tab a tachinid fly genus (Insecta|Diptera) \cr
#'   Ctenophora \tab phylum \tab a crane-fly genus (Insecta|Diptera) \cr
#'   Ciliophora \tab phylum \tab a FUNGUS genus (Fungi|Ascomycota) \cr
#'   Appendicularia \tab class \tab a flowering-plant genus (Plantae|Myrtales) \cr
#'   Pilidiophora \tab class \tab a gregarine genus (Chromista|Myzozoa) \cr
#' }
#' Some rank disagreements are NOT homonyms: \code{"Bacillariophyta"} (NCBI
#' phylum, GBIF class \code{Bacillariophyceae}) and \code{"Bigyra"} (NCBI class,
#' GBIF phylum) are genuine NCBI-vs-GBIF rank-assignment differences for the
#' same clade. Rejecting them is harmless: the row keeps its NCBI value, and
#' the diatom rule in \code{\link{default_sampling_scheme}} is class-level by
#' design.
#'
#' A cache written before this gate existed carries no \code{matched_rank} and
#' cannot be checked, so it is discarded and re-resolved rather than trusted.
#'
#' @seealso \code{\link{default_sampling_scheme}}
#' @export
#'
#' @examples
#' tax <- data.frame(
#'   phylum = c("Chordata", "Chordata", "Ochrophyta", "Arthropoda"),
#'   class  = c(NA, "Aves", "Bacillariophyceae", "Copepoda"),
#'   order  = c(NA, NA, NA, NA)
#' )
#' assign_sampling_group(tax, verbose = FALSE)$sampling_group
assign_sampling_group <- function(taxonomy,
                                   scheme = default_sampling_scheme(),
                                   rank_cols = c("kingdom", "phylum", "class", "order"),
                                   kingdom_guard = TRUE,
                                   harmonise = FALSE,
                                   backbone_id = .session_data_source(),
                                   cache_dir = NULL,
                                   verbose = TRUE,
                                   decisions = NULL) {
  # --- Input validation -------------------------------------------------
  if (!is.data.frame(taxonomy)) {
    stop("assign_sampling_group: `taxonomy` must be a data frame.")
  }
  if (!is.list(scheme) || is.null(scheme$rules) || is.null(scheme$catch_all)) {
    stop("assign_sampling_group: `scheme` must be a sampling-group scheme ",
         "object (see default_sampling_scheme()) with `rules` and `catch_all`.")
  }
  if (!is.character(rank_cols) || length(rank_cols) == 0L) {
    stop("assign_sampling_group: `rank_cols` must be a non-empty character vector.")
  }
  if (!is.logical(kingdom_guard) || length(kingdom_guard) != 1L || is.na(kingdom_guard)) {
    stop("assign_sampling_group: `kingdom_guard` must be TRUE or FALSE.")
  }
  if (!is.logical(harmonise) || length(harmonise) != 1L || is.na(harmonise)) {
    stop("assign_sampling_group: `harmonise` must be TRUE or FALSE.")
  }

  # --- Empty strings first (see @section above) --------------------------
  present_ranks <- intersect(rank_cols, names(taxonomy))
  # The scheme's Hydrozoa rule reads `family`, which is deliberately NOT in
  # rank_cols: rank_cols also drives .harmonise_taxonomy_to_backbone()'s
  # probe cascade, which is reversed to run finest-first, so adding family
  # there would make the FAMILY the finest probe for every row that has one --
  # different lookups, different overwritten ranks, more API calls and new
  # family-rank homonym exposure, none of it wanted and none of it needed,
  # since harmonisation never overwrites family anyway. Its empty strings are
  # normalised here instead.
  present_ranks <- union(present_ranks, intersect("family", names(taxonomy)))
  for (r in present_ranks) {
    taxonomy[[r]] <- dplyr::na_if(as.character(taxonomy[[r]]), "")
  }

  # --- Harmonise, or warn about a likely mismatch -------------------------
  if (harmonise) {
    taxonomy <- .harmonise_taxonomy_to_backbone(
      taxonomy, rank_cols = rank_cols, backbone_id = backbone_id,
      cache_dir = cache_dir, verbose = verbose, decisions = decisions
    )
  } else {
    .warn_possible_backbone_mismatch(taxonomy, rank_cols)
  }

  n <- nrow(taxonomy)
  group <- rep(NA_character_, n)
  basis <- rep(NA_character_, n)
  matched <- rep(FALSE, n)

  # --- Ranks the scheme reads but this table does not carry ----------------
  # A column absent from `taxonomy` is treated as entirely NA and is never an
  # error -- that tolerance is documented and deliberate. But it has a quiet
  # edge: a rule placed AHEAD of a broader one to EXCLUDE something cannot
  # fire if its rank is missing, and then the broader rule claims those rows
  # with nothing to say so. The Hydrozoa family clause is exactly that shape:
  # without a `family` column, Porpitidae and Velellidae fall through to the
  # hydroid-order rule and come out as benthic macroinvertebrates. Note that
  # `family` is not in the default rank_cols, so this is the ordinary case for
  # a caller who has not supplied one.
  rule_ranks <- unique(unlist(lapply(scheme$rules, function(r) {
    unlist(lapply(r$when, names), use.names = FALSE)
  }), use.names = FALSE))
  missing_rule_ranks <- setdiff(rule_ranks, names(taxonomy))
  if (verbose && length(missing_rule_ranks)) {
    message(sprintf(
      paste0(
        "assign_sampling_group: this scheme has rules that read %s, which ",
        "`taxonomy` does not carry, so those clauses cannot fire. Rows they ",
        "would have claimed fall through to the rules below them -- see ",
        "?assign_sampling_group for what each rank's clauses do in this ",
        "scheme."
      ),
      paste(sprintf("`%s`", missing_rule_ranks), collapse = ", ")
    ))
  }

  # --- First-match-wins rule walk -----------------------------------------
  for (rule in scheme$rules) {
    remaining <- !matched
    if (!any(remaining)) break

    rule_mask <- rep(FALSE, n)
    for (clause in rule$when) {
      clause_mask <- rep(TRUE, n)
      for (rk in names(clause)) {
        val <- clause[[rk]]
        col <- if (rk %in% names(taxonomy)) taxonomy[[rk]] else rep(NA_character_, n)
        if (length(val) == 1L && is.na(val)) {
          m <- is.na(col)
        } else {
          m <- !is.na(col) & col %in% val
        }
        clause_mask <- clause_mask & m
      }
      rule_mask <- rule_mask | clause_mask
    }

    hit <- remaining & rule_mask
    if (any(hit)) {
      group[hit] <- rule$group
      basis[hit] <- "rule"
      matched[hit] <- TRUE
    }
  }

  # --- Catch-all -----------------------------------------------------------
  catch_all_hit <- !matched
  group[catch_all_hit] <- scheme$catch_all
  matched[catch_all_hit] <- TRUE
  basis[catch_all_hit] <- "catch_all"
  # S6b 6.8 B: under COL a Chordata row with no class is a data gap, not a fish (see default_sampling_scheme()); counted once
  if (!identical(taxaid_gbif_taxonomy(), .GBIF_BACKBONE_CHECKLIST) && all(c("phylum", "class") %in% names(taxonomy))) {
    n_gap <- sum(catch_all_hit & !is.na(taxonomy$phylum) & taxonomy$phylum == "Chordata" & .sg_is_blank(taxonomy$class))
    if (n_gap) message(structure(class = c("taxaid_col_class_missing", "message", "condition"), list(
      message = sprintf(paste0("assign_sampling_group: %d Chordata row(s) have no class. Under the Catalogue of Life every chordate ",
                               "has one, so these are not taken as fishes: they go to the catch-all (\"%s\"). Fill their class."),
                        n_gap, scheme$catch_all), call = NULL)))
  }

  # --- Kingdom guard, and the phylum fallback behind it ----------------------
  # Both fire ONLY at the catch-all. A row any rule matched, at any rank, is
  # never revisited here: the guard is about what to do with rows the scheme
  # could not place, not a veto over rows it could. Dropping that restriction
  # would refuse domain-labelled macroalgae that a CLASS rule had already
  # placed correctly.
  if (kingdom_guard) {
    animal_vocab <- scheme$kingdom_guard_vocabulary
    if (is.null(animal_vocab)) animal_vocab <- c("Animalia", "Metazoa")
    kingdom_col <- if ("kingdom" %in% names(taxonomy)) taxonomy[["kingdom"]] else rep(NA_character_, n)

    # A missing kingdom VALUE and a missing kingdom COLUMN are different
    # statements. A row whose kingdom is NA is a taxon we know little about,
    # and deciding it on the phylum is right. A TABLE with no kingdom column
    # is the caller saying that rank is unavailable -- and if it has no phylum
    # column either, there is nothing to decide on, so the old behaviour
    # stands and the row keeps the catch-all. Silently refusing every
    # unmatched row of a class/order-only table would be a mass drop on an
    # input shape this function documents as supported.
    has_kingdom_col <- "kingdom" %in% names(taxonomy)
    has_phylum_col <- "phylum" %in% names(taxonomy)
    fallback_possible <- has_kingdom_col || has_phylum_col
    if (!fallback_possible && any(catch_all_hit)) {
      warning(
        "assign_sampling_group: `taxonomy` has neither a `kingdom` nor a ",
        "`phylum` column, so the kingdom guard and the phylum fallback have ",
        "nothing to read. ", sum(catch_all_hit), " unmatched row(s) keep the ",
        "catch-all (\"", scheme$catch_all, "\"). Supply either rank to have ",
        "them checked.",
        call. = FALSE
      )
    }

    # An UNINFORMATIVE kingdom is one that cannot decide animal from
    # non-animal: a domain label, or no usable value. "Eukaryota" is the
    # common case -- it is true of every taxon here and so says nothing.
    # Only a kingdom that cannot decide animal from non-animal. "Eukaryota" is
    # the case: it is true of every taxon here and so says nothing. Bacteria
    # and Archaea are NOT here -- they are conclusive non-animal answers, and
    # the allowlist guard below refuses them, as it always did.
    # Compared trimmed and case-insensitively, for the same reason the phylum
    # is: the comparison sets are closed reference vocabularies, so " eukaryota"
    # is a formatting difference and not a different kingdom. Reading it as one
    # leaves the row refused -- silently, and in the direction that loses data.
    kingdom_key <- tolower(trimws(as.character(kingdom_col)))
    uninformative_kingdom <- .sg_is_blank(kingdom_col) |
      kingdom_key %in% c("eukaryota", "eukarya")

    # Informative kingdom: the allowlist decides, exactly as before. This is
    # what refuses Plantae, Fungi, Chromista and a control label such as
    # "PositiveControl" the animal-flavoured catch-all.
    guard_hit <- catch_all_hit & fallback_possible & !uninformative_kingdom &
      !(kingdom_key %in% tolower(trimws(animal_vocab)))
    group[guard_hit] <- NA_character_
    basis[guard_hit] <- "kingdom_guard"

    # Uninformative kingdom: the PHYLUM decides.
    fallback_hit <- catch_all_hit & fallback_possible & uninformative_kingdom
    if (any(fallback_hit)) {
      # FIX 3(c): a scheme built before animal_phyla existed, or by hand
      # without it, would otherwise send every fallback row to
      # "phylum_non_animal" -- a silent mass drop. Fall back to the packaged
      # list and say so once.
      animal_phyla <- scheme$animal_phyla
      if (is.null(animal_phyla)) {
        animal_phyla <- default_sampling_scheme()$animal_phyla
        if (isTRUE(verbose)) {
          message(
            "assign_sampling_group: this scheme has no `animal_phyla`, so the ",
            "phylum fallback is using default_sampling_scheme()'s list. Add ",
            "`animal_phyla` to the scheme to control it."
          )
        }
      }
      phylum_col <- if ("phylum" %in% names(taxonomy)) {
        taxonomy[["phylum"]]
      } else {
        rep(NA_character_, n)
      }
      # Compared trimmed and case-insensitively: the list is a closed
      # reference set, so a leading space or a lower-case spelling is a
      # formatting difference, not a different phylum -- and reading it as one
      # would DROP the row as a confident non-animal.
      phylum_key <- tolower(trimws(as.character(phylum_col)))
      is_animal <- fallback_hit & phylum_key %in% tolower(trimws(animal_phyla))
      is_unknown <- fallback_hit & .sg_is_blank(phylum_col)
      is_other <- fallback_hit & !is_animal & !is_unknown

      # A known animal phylum keeps the catch-all it already has.
      basis[is_animal] <- "phylum_animal"
      # An informative phylum that is not an animal one is out. The animal
      # phyla are a closed set, so this is a conclusion, not a default.
      group[is_other] <- NA_character_
      basis[is_other] <- "phylum_non_animal"
      # No usable phylum: no decision is possible, so say so rather than
      # guess either way.
      group[is_unknown] <- NA_character_
      basis[is_unknown] <- "unknown_phylum"
    }
  }

  out <- taxonomy
  out$sampling_group <- group
  out$sampling_group_basis <- basis

  if (verbose) {
    cat("\nsampling_group counts:\n")
    print(table(out$sampling_group, useNA = "always"))
  }

  out
}


# =============================================================================
# Internal helpers
# =============================================================================

#' Is a rank value unusable for a decision?
#'
#' NA, empty, or a placeholder a backbone writes where it has no value. The
#' placeholder patterns are the point: a pipeline that writes the literal
#' string "unk_phylum" would otherwise be read as having given an informative,
#' non-animal phylum, and its rows would be DROPPED as confident non-animals
#' instead of flagged as undecidable.
#' @noRd
.sg_is_blank <- function(x) {
  x <- as.character(x)
  v <- trimws(tolower(x))
  is.na(x) | v == "" | v == "na" | v == "null" |
    grepl("^unk", v) | grepl("unknown", v) | grepl("incertae", v) |
    grepl("unclassified", v) | grepl("unassigned", v) | grepl("environmental", v)
}

#' Warn once when the input taxonomy looks like it is not in GBIF vocabulary
#' @noRd
.warn_possible_backbone_mismatch <- function(taxonomy, rank_cols) {
  reasons <- character(0)

  bb <- attr(taxonomy, "taxonomy_backbone")
  if (!is.null(bb) && length(bb) == 1L && !is.na(bb) &&
      !grepl("gbif|backbone_11|^11$", as.character(bb), ignore.case = TRUE)) {
    reasons <- c(reasons, sprintf(
      "taxonomy_backbone attribute = \"%s\" (this scheme expects GBIF vocabulary)",
      bb
    ))
  }

  # Class values confirmed present in real NCBI match objects and confirmed
  # ABSENT from real GBIF occurrence data. Deliberately excludes "Copepoda"
  # -- see roxygen above for why.
  ncbi_only_classes <- c("Thalassiosirophyceae", "Bigyra", "Phytomastigophora")
  present <- intersect(rank_cols, names(taxonomy))
  hits <- character(0)
  for (col in present) {
    vals <- unique(stats::na.omit(as.character(taxonomy[[col]])))
    hits <- union(hits, intersect(ncbi_only_classes, vals))
  }
  if (length(hits) > 0L) {
    reasons <- c(reasons, sprintf(
      "NCBI-only value(s) present: %s", paste(hits, collapse = ", ")
    ))
  }

  if (length(reasons) > 0L) {
    warning(
      "assign_sampling_group: possible taxonomy-backbone mismatch (",
      paste(reasons, collapse = "; "), "). default_sampling_scheme() is ",
      "written in GBIF-backbone vocabulary; classifying an NCBI-backbone ",
      "taxonomy against it can silently misclassify rows. Set harmonise = ",
      "TRUE to convert the input to the scheme's backbone first, or verify ",
      "the input's own backbone directly.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Harmonise a taxonomy table to a scheme's backbone before classification
#'
#' Resolves each row's finest available rank NAME (within `rank_cols`) via
#' verify_taxon_names()/change_backbone(), then overwrites kingdom/phylum/
#' class/order with the resolved values. Falls back to the row's original
#' values wherever nothing resolves, OR where the backbone resolved the name
#' at a rank other than the probe column's own rank (the homonym gate -- see
#' the "Rank agreement" roxygen section on assign_sampling_group()).
#' @noRd
.harmonise_taxonomy_to_backbone <- function(taxonomy, rank_cols, backbone_id,
                                             cache_dir, verbose, decisions = NULL) {
  present <- intersect(rank_cols, names(taxonomy))
  if (length(present) == 0L) {
    stop("assign_sampling_group: harmonise = TRUE requires at least one of ",
         "`rank_cols` to be present in `taxonomy`.")
  }

  norm <- function(x) {
    x <- as.character(x)
    x[!nzchar(trimws(x))] <- NA_character_
    x
  }

  # Finest-first cascade: rank_cols is coarse-to-fine, so reverse it.
  # probe_rank records WHICH column each probe name came from -- the rank the
  # backbone's answer must agree with (see .rank_agreement_mask()).
  cascade <- rev(present)
  n <- nrow(taxonomy)
  probe_name <- rep(NA_character_, n)
  probe_rank <- rep(NA_character_, n)
  for (r in cascade) {
    v <- norm(taxonomy[[r]])
    fill <- is.na(probe_name) & !is.na(v)
    probe_name[fill] <- v[fill]
    probe_rank[fill] <- r
  }

  need <- sort(unique(stats::na.omit(probe_name)))
  if (length(need) == 0L) {
    if (verbose) {
      message("assign_sampling_group: harmonise = TRUE but no resolvable ",
              "rank name found in `taxonomy`; nothing to harmonise.")
    }
    return(taxonomy)
  }

  cache_path <- NULL
  lookup <- NULL
  if (!is.null(cache_dir)) {
    if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE)
    cache_path <- file.path(cache_dir, "sampling_group_harmonise_cache.rds")
    if (file.exists(cache_path)) {
      lookup <- readRDS(cache_path)
      # Caches written before the rank-agreement gate carry no matched_rank,
      # so their entries CANNOT be checked. Silently reusing one would let the
      # exact homonym this gate exists to stop (GBIF's fly genus "Polychaeta")
      # back in through the cache on the very re-runs the gate was added for.
      # Discard it -- re-resolving is one cheap API pass, a wrong lineage is
      # not.
      if (!"matched_rank" %in% names(lookup)) {
        if (verbose) {
          message("assign_sampling_group: harmonise cache predates the ",
                  "rank-agreement check (no matched_rank column) and cannot ",
                  "be verified; discarding it and re-resolving.")
        }
        lookup <- NULL
      } else {
        # A cache written before the `answered_only` marker may hold a name
        # whose lookup FAILED, stored as an unmatched row (every lineage
        # column NA) -- byte-identical to a name the backbone genuinely does
        # not hold. Keep the rows that carry a lineage (a failure never
        # produces one); treat the empty ones as misses so they are asked
        # once more and the cache is rewritten with the marker.
        if (!isTRUE(attr(lookup, "answered_only"))) {
          lin_cols <- setdiff(names(lookup), c("source_name", "matched_rank"))
          empty <- if (length(lin_cols)) {
            rowSums(!is.na(lookup[, lin_cols, drop = FALSE])) == 0L
          } else {
            rep(TRUE, nrow(lookup))
          }
          if (any(empty) && verbose) {
            message(sprintf(
              "assign_sampling_group: harmonise cache predates the answered-only marker; %d unmatched row(s) cannot be told from failed lookups and will be re-resolved.",
              sum(empty)
            ))
          }
          lookup <- lookup[!empty, , drop = FALSE]
        }
        cached_n <- length(intersect(need, lookup$source_name))
        need <- setdiff(need, lookup$source_name)
        if (verbose) {
          message(sprintf(
            "assign_sampling_group: harmonise cache hit for %d name(s); %d to resolve.",
            cached_n, length(need)
          ))
        }
      }
    }
  }

  if (length(need) > 0L) {
    if (verbose) {
      message(sprintf(
        "assign_sampling_group: resolving %d unique name(s) against backbone %s...",
        length(need), backbone_id
      ))
    }
    verified <- verify_taxon_names(
      need, backbone_id = backbone_id,
      input_rank = probe_rank[match(need, probe_name)],
      # decisions only means anything for backbone_id = 4 -- forwarding it
      # unconditionally would trip verify_taxon_names()'s own "unused"
      # warning under this function's own default (GBIF, 11).
      decisions = if (identical(as.integer(backbone_id), 4L)) decisions else NULL
    )
    # A name the service could not be ASKED about (verified = FALSE) is not
    # an unmatched name. It is left unharmonised this run and never written
    # to the cache, so the next run asks again instead of being served a
    # network outage as a verdict.
    lookup_failed <- if ("verified" %in% names(verified)) {
      !(verified$verified %in% TRUE)
    } else {
      rep(FALSE, nrow(verified))
    }
    if (any(lookup_failed)) {
      warning(sprintf(
        "assign_sampling_group: backbone lookup FAILED for %d of %d name(s) (%s%s); they are left unharmonised this run and are not cached, so a re-run asks again.",
        sum(lookup_failed), nrow(verified),
        paste(utils::head(verified$user_supplied_name[lookup_failed], 5L), collapse = ", "),
        if (sum(lookup_failed) > 5L) ", ..." else ""
      ), call. = FALSE)
      verified <- verified[!lookup_failed, , drop = FALSE]
    }
    fresh <- if (nrow(verified) == 0L) NULL else change_backbone(
      verified,
      input_col = "user_supplied_name",
      old_backbone_label = "source_name",
      new_backbone_label = "resolved_name",
      keep_unmatched = TRUE
    )
    # matched_rank is the rank the backbone ACTUALLY resolved the name at, and
    # is taken from verify_taxon_names()'s own output rather than from
    # change_backbone()'s pass-through, so it survives regardless of what that
    # function chooses to keep. Without it the gate below cannot run.
    if (!is.null(fresh)) fresh$matched_rank <- if ("matched_rank" %in% names(verified)) {
      as.character(verified$matched_rank)[match(fresh$source_name,
                                                verified$user_supplied_name)]
    } else {
      NA_character_
    }
    # Keep every rank the cascade can probe at (not just the four the scheme
    # reads), because the gate below checks the returned lineage AT THE PROBE'S
    # OWN RANK and cannot do that for a rank it did not keep.
    keep_cols <- c("source_name", "matched_rank",
                   intersect(unique(c("kingdom", "phylum", "class", "order", rank_cols)),
                             names(fresh)))
    if (!is.null(fresh)) {
      fresh <- fresh[, keep_cols, drop = FALSE]
      fresh <- fresh[!duplicated(fresh$source_name), , drop = FALSE]
    }

    lookup <- if (is.null(fresh)) {
      lookup
    } else if (is.null(lookup)) {
      fresh
    } else {
      # Take the columns the two frames share, on BOTH sides -- subsetting only
      # `lookup` leaves the frames with different widths whenever a later batch
      # resolves a rank the cached one never carried, and rbind() then errors.
      shared <- intersect(names(lookup), names(fresh))
      merged <- rbind(lookup[, shared, drop = FALSE], fresh[, shared, drop = FALSE])
      merged[!duplicated(merged$source_name), , drop = FALSE]
    }

    if (!is.null(cache_path) && !is.null(fresh)) {
      # Every row below was written from a real backbone answer.
      attr(lookup, "answered_only") <- TRUE
      saveRDS(lookup, cache_path)
      if (verbose) {
        message(sprintf(
          "assign_sampling_group: harmonise cache now holds %d name(s) (%s).",
          nrow(lookup), basename(cache_path)
        ))
      }
    }
  }

  idx <- match(probe_name, lookup$source_name)

  # --- Rank-agreement gate ------------------------------------------------
  # Reject a resolution whose matched rank is not the rank of the column the
  # probe name came from. See the roxygen section of the same name for why
  # this is the whole check, and for the two real cases it was verified on.
  matched_rank <- if ("matched_rank" %in% names(lookup)) {
    tolower(trimws(as.character(lookup$matched_rank)[idx]))
  } else {
    rep(NA_character_, n)
  }
  resolved_at_all <- !is.na(idx) & !is.na(probe_name)

  # Rule 1: the backbone resolved the name at the probe column's own rank.
  # This is the ordinary case and the one that keeps SYNONYM resolution
  # working -- an outdated spelling resolves to the accepted name, which is
  # not the probe name, so only the rank can vouch for it.
  rank_agrees <- !is.na(matched_rank) & matched_rank == tolower(probe_rank)

  # Rule 2: the rank differs, but the returned lineage carries the probe name
  # ITSELF at the probe's own rank. That is a same-clade duplication, not a
  # homonym -- GBIF holds a genus Spionidae inside family Spionidae, and a
  # genus Arthropoda inside phylum Arthropoda, so the terminal match is a
  # genus while the lineage above it is exactly the one the row already had.
  # Verified on the real 18S export: this rescues 8 of the 15 rank
  # disagreements (Arthropoda + 7 polychaete family names) without admitting
  # a single cross-lineage homonym.
  lineage_at_probe_rank <- rep(NA_character_, n)
  for (r in unique(stats::na.omit(probe_rank))) {
    if (!r %in% names(lookup)) next
    at_r <- probe_rank == r & !is.na(probe_rank)
    lineage_at_probe_rank[at_r] <- as.character(lookup[[r]])[idx[at_r]]
  }
  lineage_agrees <- !is.na(lineage_at_probe_rank) &
    lineage_at_probe_rank == probe_name

  rank_disagrees <- resolved_at_all & !is.na(matched_rank) &
    !rank_agrees & !lineage_agrees

  if (any(rank_disagrees)) {
    bad <- unique(data.frame(
      name         = probe_name[rank_disagrees],
      column_rank  = probe_rank[rank_disagrees],
      matched_rank = matched_rank[rank_disagrees],
      stringsAsFactors = FALSE
    ))
    bad <- bad[order(bad$name), , drop = FALSE]
    warning(
      "assign_sampling_group: harmonise = TRUE rejected ", nrow(bad),
      " backbone match(es) resolved at the wrong rank (",
      sum(rank_disagrees), " row(s)); these rows keep their ORIGINAL ",
      "taxonomy: ",
      paste(sprintf("%s (%s column, backbone matched a %s)",
                    bad$name, bad$column_rank, bad$matched_rank),
            collapse = "; "),
      ". A name that resolves at a different rank is usually a homonym in a ",
      "different lineage (e.g. GBIF's backbone holds a FLY GENUS named ",
      "\"Polychaeta\"), and accepting it would overwrite the whole row's ",
      "lineage with that other taxon's.",
      call. = FALSE
    )
  }
  # Drop the rejected matches the same way an unresolved name is dropped: the
  # coalesce() below then falls back to the row's original values.
  idx[rank_disagrees] <- NA_integer_

  out <- taxonomy
  for (r in c("kingdom", "phylum", "class", "order")) {
    if (r %in% names(lookup)) {
      resolved <- lookup[[r]][idx]
      orig <- if (r %in% names(taxonomy)) norm(taxonomy[[r]]) else rep(NA_character_, n)
      out[[r]] <- dplyr::coalesce(resolved, orig)
    }
  }
  out
}

#' Catalogue of Life classes under Chordata (release 316165, ChecklistBank, read 12-16; every class-rank taxon), split into fish
#' and non-fish (S6b 6.7). The sets match release 316165 (a pinned test over its frozen class list); a LIVE test reads the
#' release GBIF currently serves and fails on any Chordata class neither set names (run it before each release).
#' @noRd
.COL_FISH_CLASSES <- c("Myxini", "Petromyzonti", "Cephalaspidomorphi", "Elasmobranchii", "Holocephali", "Chondrostei",
                       "Holostei", "Teleostei", "Cladistii", "Coelacanthi", "Dipneusti")
#' @noRd
.COL_NONFISH_CHORDATE_CLASSES <- c("Amphibia", "Aves", "Mammalia", "Reptilia", "Leptocardii", "Appendicularia",
                                   "Ascidiacea", "Thaliacea")
