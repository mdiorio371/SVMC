# Regression test for the packaged SV-calling route.
#
# The package used to carry a group_svs() with no genome_len argument and a
# `start <= end` row filter, so it had no circular branch: an inversion whose
# short arc crosses the origin could not be matched with its shifted equivalent.
# Run that way, the two recurrent Salmonella motifs came out as the complement
# arc with extra carriers chained in (P1 136 carriers at span 3,790,640 instead
# of 129 at 812,747; P2 73 at 2,341,143 instead of 67 at 2,262,244) and ten
# motifs disappeared (109 instead of 119). Every geometry statistic resting on
# span or midpoint would have been wrong.
#
# The five motifs asserted below are the published ones. A, B and C are the
# founding inversions and do not cross the origin, so they are invariant and
# are here to show the fix changes nothing it should not. P1 and P2 are the
# recurrent (rRNA-mediated) motifs and both cross the origin.

L_SALMONELLA <- 4603387L   # NZ_CP148880.1

sr_fixture <- function() {
  readRDS(system.file("extdata", "salmonella_sr_motifs.rds", package = "SVMC"))
}

motif_table <- function(g) {
  grp <- as.factor(g$sv_group)
  data.frame(
    sv_group   = levels(grp),
    n_carriers = as.integer(tapply(g$qid, grp, function(x) length(unique(x)))),
    span       = as.numeric(tapply(g$width, grp, stats::median)),
    stringsAsFactors = FALSE
  )
}

test_that("the fixture is the published Salmonella SR table", {
  sr <- sr_fixture()
  expect_equal(nrow(sr), 897L)
  expect_equal(unique(sr$variant), "Structural_rearrangement")
  expect_equal(unique(sr$rid), "NZ_CP148880.1")
  expect_true(all(sr$width >= 10e3))
})

test_that("Step C grouping reproduces the published motifs at ro_min = 0.95", {
  sr <- sr_fixture()

  g <- group_svs(
    canon_sr_short_arc(sr, genome_len = L_SALMONELLA),
    min_overlap_bp = 1L, ro_min = 0.95, genome_len = L_SALMONELLA
  )

  expect_equal(nrow(g), nrow(sr))   # no row dropped by a start<=end filter

  # 119 motifs in the published bundle; the broken route gives 109. Asserted as a
  # floor, not an equality: a motif split along a breakpoint mode (see the P1 note
  # below) would raise the count, which is not a regression of this kind.
  expect_gte(length(unique(g$sv_group)), 119L)

  m <- motif_table(g)

  # Founding inversions. Their carrier counts are safe to pin exactly: the
  # bottleneck reciprocal overlap of each motif -- the highest ro_min at which it
  # stays one connected group -- is 0.9799 (A), 1.0 (B) and 1.0 (C), so none of
  # them rests on a link near the 0.95 threshold, and each has a single
  # breakpoint mode. None crosses the origin, so the circular branch must leave
  # them untouched.
  expect_equal(sort(m$span[m$n_carriers == 357]), 856840)
  expect_equal(sort(m$span[m$n_carriers == 144]), 547029)
  expect_equal(sort(m$span[m$n_carriers == 23]),  1531388)
  expect_equal(sum(m$n_carriers == 357), 1L)
  expect_equal(sum(m$n_carriers == 144), 1L)
  expect_equal(sum(m$n_carriers == 23),  1L)
})

test_that("the recurrent motifs get the short arc, not the complement arc", {
  # This is the assertion the test exists for. Span is what the missing circular
  # branch breaks, by a factor of 4.7 on P1, and unlike a carrier count it is
  # independent of breakpoint mode and insensitive to the threshold.
  sr <- sr_fixture()
  g <- group_svs(
    canon_sr_short_arc(sr, genome_len = L_SALMONELLA),
    min_overlap_bp = 1L, ro_min = 0.95, genome_len = L_SALMONELLA
  )
  m <- motif_table(g)

  expect_true(2262244 %in% m$span)   # P2; complement arc would be 2,341,143
  expect_true(812747 %in% m$span)    # P1; complement arc would be 3,790,640
  expect_false(any(m$span > L_SALMONELLA / 2))

  # Carrier counts of the two recurrent motifs are NOT pinned exactly.
  # P1's bottleneck reciprocal overlap is 0.9537, clearing ro_min = 0.95 by
  # 0.0037 -- about 3 kb on an 812 kb span -- so its 129th carrier hangs on one
  # borderline link. At ro_min = 0.955 the motif splits 126 + 3, the three being a
  # separate rrn variant. Pinning 129 would therefore fail on a one-base change in
  # overlap or breakpoint arithmetic that has nothing to do with the wrap bug.
  # P2's bottleneck is 0.9631, a margin of 0.0131, and it holds at ro_min = 0.96,
  # so its 67 is pinned; it splits 65 + 2 only above 0.96.
  p1 <- m$n_carriers[m$span == 812747]
  p2 <- m$n_carriers[m$span == 2262244]
  expect_gte(p1, 126L)               # 129 in the published bundle
  expect_lte(p1, 136L)               # the broken route chained in 136
  expect_equal(p2, 67L)
})

test_that("group_svs() matches origin-crossing intervals with their shifted copies", {
  # Two intervals that overlap only across the origin: 4.55-4.70 Mbp (wrapped
  # past L) and 4.56-4.69 Mbp. Reciprocal overlap is 0.97 on the circle and 0 if
  # the coordinates are read linearly.
  circ <- data.frame(
    qid   = c("a", "b"),
    start = c(4550000L, 4560000L),
    end   = c(4700000L, 4690000L),         # both run past L_SALMONELLA
    width = c(150001L, 130001L)
  )

  g_circ <- group_svs(circ, min_overlap_bp = 1L, ro_min = 0.85,
                      genome_len = L_SALMONELLA)
  expect_equal(nrow(g_circ), 2L)
  expect_equal(length(unique(g_circ$sv_group)), 1L)

  # A row given as a true wrap (start > end) must survive, not be filtered away.
  wrapped <- data.frame(qid = "c", start = 4550000L, end = 96613L, width = 150001L)
  expect_equal(nrow(group_svs(wrapped, genome_len = L_SALMONELLA)), 1L)
})

test_that("the orchestration call sites match the function signatures they call", {
  # svcm_step2_post_summary() calls group_svs(..., genome_len = L); classify_svs_one()
  # calls annotate_SVs(..., breakpoint_min_width =, genome_len =); three call sites
  # call dnaA_from_gff(gff_path) with one argument. Each of these errored against
  # the signature the package shipped.
  expect_true("genome_len" %in% names(formals(group_svs)))
  expect_true(all(c("breakpoint_min_width", "genome_len") %in% names(formals(annotate_SVs))))
  expect_equal(sum(vapply(formals(dnaA_from_gff), function(a) identical(a, quote(expr = )),
                          logical(1))), 1L)

  # and Step C must keep passing genome_len through to group_svs()
  expect_true(any(grepl("genome_len = L", deparse(body(sv_stepC_pcoa_safe)), fixed = TRUE)))
})

test_that("the SR branch of svcm_step2_post_summary can call sv_rec2()", {
  # It passed ro_thresh =, which is ambiguous between sv_rec2()'s
  # ro_thresh_noninsert and ro_thresh_inv, and genome_len =, which sv_rec2() has
  # no parameter for. Either one aborts the SR half of the step-2 summary.
  body_txt <- paste(deparse(body(svcm_step2_post_summary)), collapse = " ")
  expect_false(grepl("ro_thresh = ", body_txt, fixed = TRUE))
  expect_false(grepl("sv_rec2", sub(".*sv_rec2", "", body_txt)) &&
                 grepl("genome_len = L\\s*\\)", body_txt))

  sr <- sr_fixture()
  sr2 <- canon_sr_short_arc(sr, genome_len = L_SALMONELLA)
  sr2$refmid <- sr2$refmid_circ
  rec <- sv_rec2(sr2, ref_acc = "NZ_CP148880.1", by_rid = TRUE, size_min_bp = 0L,
                 match_variant_specific = TRUE, ro_thresh_noninsert = 0.95)
  expect_true(nrow(rec) > 0)
  expect_true("recurrence_group" %in% names(rec))
})
