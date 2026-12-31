#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom dplyr filter
#' @importFrom tidyr pivot_longer
#' @importFrom stringr str_detect
#' @importFrom purrr map
#' @importFrom ggplot2 ggplot
#' @importFrom igraph graph_from_data_frame
#' @importFrom data.table data.table
#' @importFrom ape read.tree
## usethis namespace: end
NULL

# sv_rec2() builds data.table joins (XDT[blk == b], on = .(mid >= lo, ...)).
# data.table only honours `[.data.table` for calls from a namespace it considers
# "data.table aware" (data.table:::cedta()); SVMC's NAMESPACE declares no imports,
# so inside the package those calls silently fell through to `[.data.frame` and
# sv_rec2() aborted with "object 'blk' not found". It works when SVCM.R is
# source()d because the global environment is aware by default.
.datatable.aware <- TRUE
