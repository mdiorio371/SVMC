# 19-focal-motifs.R
# Look motifs up by what they are (span) rather than by UID.

#' Find motif UIDs by inversion span
#'
#' Motif UIDs such as `MOTIF|Structural_rearrangement|16` are running numbers
#' assigned by [group_svs()]. They change whenever the grouping changes, so the
#' same UID can name different inversions at different `ro_min`. This function
#' finds each motif from its median span instead, and stops unless exactly one
#' motif matches.
#'
#' @param motif_meta The `motif_meta` table of a Step C bundle, with columns
#'   `motif_uid`, `n_carriers` and `width_median`.
#' @param span_bp Named numeric vector of expected median spans in bp.
#' @param n_carriers Optional named integer vector of expected carrier counts.
#'   When given, a motif whose count differs is an error.
#' @param tol_bp Allowed difference from `span_bp`, in bp.
#' @param class Motif class to search, as it appears in the UID.
#'
#' @return Character vector of motif UIDs, with the names of `span_bp`.
#'
#' @examples
#' meta <- data.frame(
#'   motif_uid    = paste0("MOTIF|Structural_rearrangement|", c(16, 17)),
#'   n_carriers   = c(67, 144),
#'   width_median = c(2262244, 547029)
#' )
#' svmc_motif_by_span(meta, c(B = 547029))
#'
#' @export
svmc_motif_by_span <- function(motif_meta, span_bp, n_carriers = NULL,
                               tol_bp = 100, class = "Structural_rearrangement") {
  need <- c("motif_uid", "n_carriers", "width_median")
  if (!all(need %in% names(motif_meta))) {
    stop("`motif_meta` needs columns: ", paste(need, collapse = ", "), call. = FALSE)
  }
  if (is.null(names(span_bp)) || any(names(span_bp) == "")) {
    stop("`span_bp` must be named.", call. = FALSE)
  }
  if (!is.null(n_carriers) && !all(names(span_bp) %in% names(n_carriers))) {
    stop("`n_carriers` must have an entry for every name in `span_bp`.", call. = FALSE)
  }

  in_class <- startsWith(as.character(motif_meta$motif_uid), paste0("MOTIF|", class, "|"))
  meta <- motif_meta[in_class, , drop = FALSE]

  vapply(names(span_bp), function(nm) {
    hit <- which(abs(meta$width_median - span_bp[[nm]]) <= tol_bp)
    if (length(hit) != 1L) {
      stop(sprintf("%s: expected one motif with span %.0f bp, found %d.",
                   nm, span_bp[[nm]], length(hit)), call. = FALSE)
    }
    if (!is.null(n_carriers) && meta$n_carriers[hit] != n_carriers[[nm]]) {
      stop(sprintf("%s: %s has %d carriers, expected %d. Is this the right bundle?",
                   nm, meta$motif_uid[hit], as.integer(meta$n_carriers[hit]),
                   as.integer(n_carriers[[nm]])), call. = FALSE)
    }
    as.character(meta$motif_uid[hit])
  }, character(1))
}
