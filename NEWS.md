# SVMC 0.1.2

* `inst/extdata/salmonella_example.rds` and the Salmonella vignette now use the
  published `ro_min = 0.95` motifs. They were built from the older 0.90 run, where
  the UIDs differ: `MOTIF|Structural_rearrangement|16` is the 0.55 Mbp Typhi
  inversion at 0.90 but the recurrent 2.26 Mbp inversion at 0.95. Carrier counts
  change from 361 to 357 (0.86 Mbp) and from 68 to 67 (2.26 Mbp).
* The vignette reads motif UIDs from the example data and no longer hard-codes them.
* New `svmc_motif_by_span()` finds a motif by its median span, and optionally its
  carrier count, and stops unless exactly one matches.
* New `data-raw/make_salmonella_example.R` rebuilds the example, and
  `tests/testthat/test-salmonella-example.R` checks its UIDs against a fresh
  grouping.

# SVMC 0.1.1

* **The packaged pipeline now reproduces the published results.** Ten functions
  existed twice, once in a `NN-*.R` file and once in a `NNb-*-documented.R` file.
  R sources `R/` alphabetically, so the `b` copy won — and in every one of the ten
  cases the `b` copy was the older code while the plain file held the version that
  matches `SVCM.R`, the script the published analysis was run from. The stale
  copies have been removed.
* `group_svs()` gains the `genome_len` argument and its circular branch, ported
  from `SVCM.R`. Without it an inversion whose short arc crosses the origin could
  not be matched with its shifted equivalent, and its `start <= end` filter dropped
  wrapped rows outright. The argument defaults to `NULL` (the previous linear
  behaviour), so the signature is backward compatible.
* `delta_substructural_inversions()` again counts `outer` and `inner_compound_all`
  rearrangements as enclosing context, as `SVCM.R` does. The packaged version
  called different substructural inversions on 7 of 12 genomes checked.
* `annotate_SVs()` is the current version, which takes `breakpoint_min_width` and
  `genome_len`; `classify_svs_one()` passes both and errored against the old one.
* `dnaA_from_gff()` again takes one argument, as all three of its call sites pass.
* `assign_kde_peaks()` uses the package's own `.find_local_maxima()` rather than an
  unqualified `findpeaks()` from pracma, which is only a suggested dependency.
* New `sv_stepC_pcoa_safe()` (`R/18-stepc.R`), ported from `SVCM.R`. This is the
  Step C driver that built the published bundles; it was missing, so the package
  had no route to the published motif table. On the Salmonella SV table at
  `ro_min = 0.95` it reproduces `stepC_sv_pcoa_bundle_ro095.rds` exactly: same
  1642 x 1528 `M_all` to the cell, identical `motif_meta`, distance matrix
  difference 0, PCoA Axis.1 correlation 1.
* `svcm_step2_post_summary()` passed `ro_thresh =` to `sv_rec2()`, which is ambiguous
  between that function's `ro_thresh_noninsert` and `ro_thresh_inv` so partial
  matching aborted rather than resolving, plus a `genome_len =` that `sv_rec2()` has
  no parameter for. The structural-rearrangement half of the step-2 summary could
  not run at all. `SVCM.R` carries the same call; the published bundle does not go
  through this function, so no published number is affected.
* `.datatable.aware <- TRUE`. `sv_rec2()` builds data.table joins, but data.table
  only honours `[.data.table` for calls from a namespace it considers aware, and
  SVMC's NAMESPACE declares no imports. Inside the installed package those calls
  fell through to `[.data.frame` and `sv_rec2()` aborted with "object 'blk' not
  found"; it works when `SVCM.R` is source()d because the global environment is
  aware by default.
* New regression test (`tests/testthat/test-group-svs-circular.R`). It gates on the
  median spans of the two origin-crossing motifs, 812,747 and 2,262,244 bp, which is
  what the missing circular branch breaks (4.7x out on the first), and on exact
  carrier counts for the three founding inversions, whose bottleneck reciprocal
  overlap is 0.98 to 1.00. P1's carrier count is bounded rather than pinned: its
  bottleneck is 0.9537, so the 129th carrier hangs on one link 0.0037 above the
  threshold and splits off at ro_min = 0.955.

# SVMC 0.1.0

* First packaged release. The original `functions.R` is split into themed
  files under `R/` (utils, oric, identity, alignment, sv_calling,
  sv_size_modes, annotation).
* New `svmc_cohesion()` and `svmc_cohesion_screen()`: motif cohesion scoring,
  the package's headline methodology.
* Cleanup: removed superseded `annotate_SVs2/3` and three `*_prev` functions;
  `annotate_SVs4` renamed to `annotate_SVs`; duplicate `mash_commands` and
  `GC_check_R` definitions de-duplicated; inline `require()`/`library()` calls
  removed in favour of declared dependencies.
* Known gap: `oriC_scores_v2()` (called by `locate_OriC()`) is an unimplemented
  stub that errors with an explanatory message.
