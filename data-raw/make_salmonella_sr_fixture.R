# Builds inst/extdata/salmonella_sr_motifs.rds, the fixture for
# tests/testthat/test-group-svs-circular.R.
#
# Source: the Salmonella enterica SV table produced by the published run,
#   processing/results/Gamma/Salmonella_enterica/all_svs_raw.rds
# (536,441 rows, reference NZ_CP148880.1, genome_len 4,603,387).
#
# The fixture is that table reduced to exactly the rows Step C feeds to
# group_svs() for structural rearrangements: variant == "Structural_rearrangement"
# and width >= other_min_bp (10 kb). That is 897 of the 897 SR rows, 8 KB on disk.
# No other filtering, no subsampling, no edits to coordinates.

library(dplyr)

ALL_SVS <- "processing/results/Gamma/Salmonella_enterica/all_svs_raw.rds"

readRDS(ALL_SVS) %>%
  filter(variant == "Structural_rearrangement", width >= 10e3) %>%
  select(rid, qid, start, end, width, refmid, variant, variant_specific, species) %>%
  saveRDS("inst/extdata/salmonella_sr_motifs.rds")
