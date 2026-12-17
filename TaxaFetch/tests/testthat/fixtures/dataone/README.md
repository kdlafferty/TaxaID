# DataONE fixtures (S7, read 2026-12-16)

Real public responses from DataONE's coordinating node (cn.dataone.org), **trimmed and redacted in memory before writing**
(script `s7_fixtures.py`, kept outside the repository). No unredacted copy was ever written to disk.

- `pisco_eml_trimmed.xml` — the EML of `doi:10.6085/AA/PISCO_kelpforest.1.11` from `GET /cn/v2/object/<pid>`, trimmed to
  what the reader parses: the `dataset` element keeps only `title`, `alternateIdentifier`, `dataTable`/`otherEntity`
  and `methods`; each entity keeps `entityName`, `entityDescription`, `numberOfRecords`, `physical` (`objectName`, `size`,
  `distribution`, `dataFormat`) and `attributeList` (each attribute's `attributeName` and `attributeDefinition` only).
  Every person element is removed anywhere it occurs: `individualName`, `electronicMailAddress`, `phone`, `userId`,
  `address`, `onlineUrl`, `positionName`.
- `pisco_fish_resolve.xml` — `GET /cn/v2/resolve/doi:10.6085/AA/PISCO_kelpforest_fish.1.11` read **without following** the
  303: the objectLocationList (one location, `urn:node:PISCO`).
- `cn_nodes_subset.xml` — `GET /cn/v2/node`, cut to the nodes the resolve list names, with `subject` and `contactSubject`
  (person distinguished names) removed.

Checks at write time: the e-mail pattern count is 0 in every file (the script refuses to write otherwise).

## PISCO table slices (S7 piece 2; script `s7_fixtures_tables.py`, read 2026-12-16, member node data.piscoweb.org)

Read through each entity's CN resolve URL, cut and cleaned in memory before writing:
- `pisco_fish_head.csv` — the first 60,000 bytes of the fish data (HTTP Range), cut to whole lines: 429 rows. Column
  `observer` dropped (person-like; the rule drops any column matching observer|diver|recorder|person|email|contact).
  `notes` and `site_name_old` are all NA in this slice.
- `pisco_taxonomy.csv` — the whole taxonomic lookup table, 693 rows (no column dropped).
- `pisco_sites_subset.csv` — the site lookup rows whose `site` appears in the fish slice: 325 of 10,405 rows, all columns
  (so the composite key campus × method × survey_year × site and the per-year coordinates are real).
The e-mail pattern count is 0 in every file (the script refuses to write otherwise).
