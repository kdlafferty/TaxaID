# GBIF occurrence-search fixture (S6b search-path fix, read 2026-12-16)

`occ_search_44J4Q_col.json` — one PUBLIC page of `GET https://api.gbif.org/v1/occurrence/search?taxonKey=44J4Q&checklistKey=
7ddf754f-d193-4cc9-b351-99906754a03b&hasCoordinate=true&occurrenceStatus=PRESENT&limit=5` (44J4Q = *Mugil curema* in the Catalogue of
Life XR; count 31,609). It shows the shape the fix reads: Backbone integers at the top level (taxonKey 2400641, familyKey 8473, kingdomKey 1)
and the session checklist's keys and names only in `classifications["7ddf754f-…"]` (usage.key 44J4Q; classification KINGDOM N … SPECIES 44J4Q).
Redacted IN MEMORY before writing (script `make_search_fixture.py`, kept outside the repository): every person-like field removed wherever it
occurs (recordedBy, recordedByIDs, identifiedBy, identifiedByIDs, rightsHolder, creator, any *email*/*Person*/*Agent* field) and the raw-DNA
fields (nucleotideSequence*, dnaSequenceID); the e-mail pattern count is 0 (the script refuses to write otherwise). No raw copy was written.
