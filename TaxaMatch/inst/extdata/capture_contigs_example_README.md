# Capture-contig example (synthetic layout, public sequences)

Built by `build_capture_contigs_example.R` from public GenBank mitochondrial genomes.
The table follows the jonah.baits export layout; no sequence comes from a real capture run.

| GenBank accession | Species |
|---|---|
| NC_042741.1 | Pisaster ochraceus |
| NC_001453.1 | Strongylocentrotus purpuratus |
| NC_005936.1 | Pollicipes polymerus |
| GU936625.1 | Mytilus trossulus |

Region: the 313 bp Leray COI insert, located by the builder's own primer scan with mlCOIintF and jgHCO2198 as published by Leray et al. (2013, Frontiers in Zoology 10:34), inosine read as N, independent of the reverse primer TaxaID stores for COI-Leray. These inserts are the study ESVs in `capture_region_esvs.fasta`. Each contig is a window of its record from 150 bp 5' to 600 bp 3' of the insert.

| contig_name | sampleID | role |
|---|---|---|
| FIXTURE_COI.S1.c000001 | S1 | spans the region |
| FIXTURE_COI.S1.c000002 | S1 | spans the region, reverse complement |
| FIXTURE_COI.S1.c000003 | S1 | covers 0.79 of the region (below min_coverage 0.8) |
| FIXTURE_COI.S2.c000004 | S2 | spans the region |
| FIXTURE_COI.S2.c000005 | S2 | covers 0.81 of the region (at or above min_coverage 0.8) |
| FIXTURE_COI.S2.c000006 | S2 | spans the region; same region sequence as an S1 contig |
| FIXTURE_COI.S3.c000007 | S3 | 3' of the region only |
| FIXTURE_COI.S3.c000008 | S3 | 3' of the region only |
