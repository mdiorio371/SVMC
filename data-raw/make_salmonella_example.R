# Builds inst/extdata/salmonella_example.rds, the data behind
# vignettes/svmc-salmonella.Rmd. Run from the package root:
#
#   Rscript data-raw/make_salmonella_example.R <bundle> <seqsero tsv> <plot data>
#
#   <bundle>       stepC_sv_pcoa_bundle_ro095.rds (ro_min = 0.95, the published run)
#   <seqsero tsv>  seqsero2_combined.tsv
#   <plot data>    subtype_discovery/plot_data_major_states.rds (MDS coordinates)
#
# Keeps every carrier of the five focal inversions plus 400 non-carriers.
#
# Motifs are found by span and carrier count, never by UID: the UIDs were
# renumbered between ro_min 0.90 and 0.95, and |16 means B (0.55 Mbp) in the
# first and the recurrent 2.26 Mbp inversion in the second.

library(dplyr)
library(Matrix)   # needed before rownames() works on the sparse M_all
library(SVMC)

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
b       <- readRDS(args[1])
seqsero <- readr::read_tsv(args[2], show_col_types = FALSE)
major   <- readRDS(args[3])
M_all   <- b$M_all

focal_meta <- tibble::tribble(
  ~state, ~label,                 ~size_mbp, ~span_bp, ~n_carriers, ~expected,
  "A",    "A (0.86 Mbp)",         0.86,       856840,  357L,        "exclusive",
  "B",    "B (0.55 Mbp)",         0.55,       547029,  144L,        "exclusive",
  "C",    "C (1.53 Mbp)",         1.53,      1531388,   23L,        "exclusive",
  "P1",   "recurrent (0.81 Mbp)", 0.81,       812747,  129L,        "co-occurring",
  "P2",   "recurrent (2.26 Mbp)", 2.26,      2262244,   67L,        "co-occurring"
)
focal <- svmc_motif_by_span(
  b$motif_meta,
  span_bp    = setNames(focal_meta$span_bp, focal_meta$state),
  n_carriers = setNames(focal_meta$n_carriers, focal_meta$state)
)
focal_meta <- focal_meta %>% mutate(motif_uid = unname(focal), .before = 1)

carriers <- rownames(M_all)[Matrix::rowSums(M_all[, focal] > 0) > 0]
set.seed(1)
others <- setdiff(rownames(M_all), carriers)
keep   <- c(carriers, sample(others, min(400L, length(others))))

M_ex <- as.matrix(M_all[keep, focal])
storage.mode(M_ex) <- "integer"
stopifnot(identical(as.integer(colSums(M_ex > 0)), focal_meta$n_carriers))

# The MDS coordinates do not depend on ro_min, but the `state` column saved with
# them came from the 0.90 run, so take the state from this matrix instead.
state_lab <- c(A = "0.86 Mbp Inversion", B = "0.55 Mbp Inversion", C = "1.53 Mbp Inversion")
state <- setNames(rep("None", length(keep)), keep)
for (s in names(state_lab)) state[M_ex[, focal[[s]]] > 0] <- state_lab[[s]]

example <- list(
  presence   = M_ex,
  serovar    = seqsero %>% filter(qid %in% keep) %>% select(qid, serotype),
  mds        = major$plot_df_all %>% filter(qid %in% keep) %>%
                 select(qid, MDS1, MDS2) %>% mutate(state = unname(state[qid])),
  ord_pct    = major$ord_pct,
  focal_meta = focal_meta,
  ro_min     = 0.95
)
saveRDS(example, "inst/extdata/salmonella_example.rds")
print(as.data.frame(focal_meta))
