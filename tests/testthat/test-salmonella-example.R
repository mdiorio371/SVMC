# UIDs are renumbered when ro_min changes: |16 is B (0.55 Mbp, Typhi) at 0.90 and
# the recurrent 2.26 Mbp inversion at 0.95. These tests tie each UID in the
# bundled example to the inversion it is supposed to be.

SPANS <- c(A = 856840, B = 547029, C = 1531388, P1 = 812747, P2 = 2262244)

example_data <- function() {
  readRDS(system.file("extdata", "salmonella_example.rds", package = "SVMC"))
}

test_that("the example's UIDs are the ones Step C grouping gives at ro_min = 0.95", {
  L  <- 4603387L
  sr <- readRDS(system.file("extdata", "salmonella_sr_motifs.rds", package = "SVMC"))
  g  <- group_svs(canon_sr_short_arc(sr, genome_len = L),
                  min_overlap_bp = 1L, ro_min = 0.95, genome_len = L)
  grp  <- as.factor(g$sv_group)
  meta <- data.frame(
    motif_uid    = paste0("MOTIF|Structural_rearrangement|", sub(".*\\|", "", levels(grp))),
    n_carriers   = as.integer(tapply(g$qid, grp, function(x) length(unique(x)))),
    width_median = as.numeric(tapply(g$width, grp, stats::median))
  )

  ex  <- example_data()
  uid <- svmc_motif_by_span(meta, SPANS)
  expect_equal(ex$focal_meta$state, names(SPANS))
  expect_equal(ex$focal_meta$motif_uid, unname(uid))

  # and the matrix columns hold the same genomes, not just the same names
  for (u in uid) {
    members <- unique(g$qid[paste0("MOTIF|Structural_rearrangement|",
                                   sub(".*\\|", "", g$sv_group)) == u])
    expect_setequal(rownames(ex$presence)[ex$presence[, u] > 0], members)
  }
})

test_that("B is the Typhi inversion and its plotted state agrees", {
  ex <- example_data()
  b  <- ex$focal_meta$motif_uid[ex$focal_meta$state == "B"]
  qid <- rownames(ex$presence)[ex$presence[, b] > 0]
  expect_length(qid, 144L)
  expect_equal(sum(ex$serovar$serotype[match(qid, ex$serovar$qid)] == "Typhi"), 143L)
  expect_setequal(ex$mds$qid[ex$mds$state == "0.55 Mbp Inversion"], qid)
})

test_that("the vignette does not hard-code motif UIDs", {
  f <- test_path("..", "..", "vignettes", "svmc-salmonella.Rmd")
  skip_if_not(file.exists(f))
  expect_false(any(grepl("Structural_rearrangement\\|[0-9]", readLines(f))))
})

test_that("svmc_motif_by_span() stops rather than guess", {
  meta <- data.frame(motif_uid = paste0("MOTIF|Structural_rearrangement|", 16:18),
                     n_carriers = c(67, 144, 5), width_median = c(2262244, 547029, 547050))
  expect_equal(svmc_motif_by_span(meta, c(P2 = 2262244)),
               c(P2 = "MOTIF|Structural_rearrangement|16"))
  expect_error(svmc_motif_by_span(meta, c(B = 547029)), "found 2")
  expect_error(svmc_motif_by_span(meta, c(X = 1e6)), "found 0")
  expect_error(svmc_motif_by_span(meta, c(P2 = 2262244), c(P2 = 68)), "right bundle")
})
