# Third-party content and licences

TaxaID's own code and documentation are in the public domain (CC0 1.0; see
`LICENSE.md`). This file lists the data in the repository that did not
originate with the TaxaID author, with its source and terms, and states
where content is the author's own.

## Bundled code

TaxaID bundles no third-party source code. Its R dependencies (CRAN and
Bioconductor packages listed in each package's `DESCRIPTION`) are installed
by the user from those repositories under their own licences and are not
copied into this repository. `TaxaMatch/inst/run_birdnet.py` is TaxaID code
that calls `birdnetlib` and the BirdNET model, which the user installs
separately under their own terms; neither is included here.

## Data

| Files | Source | Terms |
|---|---|---|
| `TaxaMatch/inst/extdata/example_images/camera_trap_photos/` (8 photos) | Camera-trap photographs taken by the author, U.S. Geological Survey | Public domain (U.S. Government work) |
| `TaxaHabitat/inst/extdata/ne_10m_minor_islands_coastline.rds` | Natural Earth, 1:10m minor islands coastline (<https://www.naturalearthdata.com>) | Public domain. Made with Natural Earth. |
| `TaxaMatch/inst/extdata/capture_*` | Built by `build_capture_contigs_example.R` from four GenBank mitochondrial genomes: NC_042741.1, NC_001453.1, NC_005936.1, GU936625.1 (see `capture_contigs_example_README.md`) | NCBI GenBank: NCBI places no restrictions on the use or distribution of GenBank data |
| `TaxaLikely/tests/testthat/fixtures/leray_U37541_1534_2498.txt`, `leray_jg_DQ021906.txt` | Sub-sequences of GenBank records U37541 and DQ021906 | NCBI GenBank, as above |
| `TaxaLikely/tests/testthat/fixtures/rowblock_12S.csv` | 47 GenBank 12S records (accessions in the `composite_id` column) | NCBI GenBank, as above |
| `TaxaTools/tests/testthat/fixtures/gnv_ds11_bestresult.json`, `gnv_ds1_9_11_allmatches.json` | Responses of the Global Names verifier (<https://verifier.globalnames.org>) for a few names, matched against Catalogue of Life (data source 1), WoRMS (9) and the GBIF Backbone Taxonomy (11) | Catalogue of Life: Catalogue of Life Checklist (<https://www.catalogueoflife.org>), CC BY 4.0. WoRMS: text and data are open access under CC BY when cited as requested; WoRMS Editorial Board (2026). World Register of Marine Species. Available from <https://www.marinespecies.org> at VLIZ. Accessed 2026-12-14. doi:10.14284/170. GBIF Backbone Taxonomy: CC BY 4.0; GBIF Secretariat (2023). GBIF Backbone Taxonomy. Checklist dataset <https://doi.org/10.15468/39omei> accessed via GBIF.org on 2026-12-14. |
| `TaxaWizard/inst/fast_workflows/*.rds` | Small fixtures cut from the author's Point Conception and Mugu Lagoon eDNA analyses (match objects, fitted likelihood models, priors and posteriors); see `TaxaWizard/inst/fast_workflows/README.md`. Where occurrence counts back a prior they are aggregates of GBIF occurrence downloads per taxon, grid cell and habitat; no record-level data are included, and the download DOIs are not recorded in the files | GBIF.org occurrence data, aggregated; individual records' licences apply (CC0, CC BY or CC BY-NC, as chosen by each publisher) |

TaxaID queries WoRMS, the Catalogue of Life, GBIF and other name services at run time and bundles no copy of their databases. The only WoRMS-derived content in the repository is in `TaxaTools/tests/testthat/fixtures/gnv_ds1_9_11_allmatches.json`: 14 WoRMS name-match records (12 names) returned by the Global Names verifier, used as a test fixture under WoRMS's CC BY terms with the citation above.

## Other content

- `USGS_logo_green.png` and `TaxaWizard/inst/www/usgs_logo.png` are the
  U.S. Geological Survey's visual identifier.
- Figures under `*/man/figures/` were produced by TaxaID.
- Test fixtures not listed above (for example
  `TaxaFlag/tests/testthat/fixtures/review_assignments_null_prompt.txt` and
  `TaxaTools/tests/testthat/fixtures/name_join_review.json`) were generated
  by TaxaID or written for its tests.
