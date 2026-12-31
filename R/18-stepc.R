# 18-stepc.R
# Step C: motif presence/absence matrix + Jaccard PCoA ordination.
#
# Ported verbatim from code/SVMC/Ch2/SVCM.R (sv_stepC_pcoa_safe, the later of its two
# definitions, line 4679 — the one R itself uses and the one that built the
# published bundle, which carries the plot_class column it adds), the
# function that built the published Salmonella bundles. It was missing from the
# package, so the packaged route had no way to reach the published motif table:
# it is the only caller that canonicalises structural rearrangements to the short
# arc before grouping, and that passes genome_len to group_svs().
#
# Note the ro_min default of 0.90 is SVCM.R's; the published Salmonella bundle was
# built at ro_min = 0.95, passed by the caller.

sv_stepC_pcoa_safe <- function(
    sv, ref_path, out_dir,
    indel_min_bp = 50e3,
    other_min_bp = 10e3,
    ro_min = 0.90,
    min_present = 5L,
    max_present_frac = 0.98,
    species_name = NA_character_
) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  ref <- Biostrings::readDNAStringSet(ref_path)
  L <- as.integer(Biostrings::width(ref)[which.max(Biostrings::width(ref))])
  
  canon_sr_short_arc <- function(sr_tbl, genome_len) {
    L <- as.integer(genome_len)
    sr_tbl %>%
      dplyr::mutate(
        width = as.integer(.data$width),
        start = as.integer(.data$start),
        end   = as.integer(.data$end),
        width_short = dplyr::if_else(.data$width > (L / 2), as.integer(L - .data$width), .data$width),
        start2  = dplyr::if_else(.data$width > (L / 2), as.integer(.data$end + 1L), .data$start),
        end2raw = dplyr::if_else(.data$width > (L / 2), as.integer(.data$start - 1L), .data$end),
        end2    = dplyr::if_else(.data$width > (L / 2) & end2raw < start2, as.integer(end2raw + L), end2raw),
        start = start2,
        end   = end2,
        refmid_lin = as.integer(floor((start + end) / 2)),
        refmid = as.integer(((refmid_lin - 1L) %% L) + 1L),
        width = width_short
      ) %>%
      dplyr::select(-width_short, -start2, -end2raw, -end2, -refmid_lin)
  }
  
  normalize_variant <- function(x) {
    x0 <- as.character(x)
    x1 <- trimws(tolower(x0))
    
    dplyr::case_when(
      grepl("inversion|structural_rearrangement|substructural_inversion", x1) ~ "Inversion",
      grepl("translocation", x1) ~ "Translocation",
      grepl("duplication", x1) ~ "Duplication",
      grepl("indel|insertion|deletion", x1) ~ "Indel",
      TRUE ~ x0
    )
  }
  
  sv0 <- sv %>%
    dplyr::mutate(
      qid = as.character(.data$qid),
      variant = as.character(.data$variant),
      width = as.numeric(.data$width)
    ) %>%
    dplyr::filter(!is.na(.data$qid), nzchar(.data$qid), is.finite(.data$width)) %>%
    dplyr::filter(
      dplyr::case_when(
        .data$variant %in% c("Insertion", "Deletion") ~ .data$width >= indel_min_bp,
        TRUE ~ .data$width >= other_min_bp
      )
    )
  
  if (nrow(sv0) == 0) {
    stop("After size filter, 0 SV rows remain. Relax thresholds.", call. = FALSE)
  }
  
  is_sr <- sv0$variant == "Structural_rearrangement"
  if (any(is_sr, na.rm = TRUE)) {
    sv0[is_sr, ] <- canon_sr_short_arc(sv0[is_sr, ], genome_len = L)
  }
  
  motifs <- sv0 %>%
    dplyr::group_by(.data$variant) %>%
    dplyr::group_modify(~ group_svs(.x, min_overlap_bp = 1L, ro_min = ro_min, genome_len = L)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      motif_uid = paste0("MOTIF|", .data$variant, "|", .data$sv_group)
    ) %>%
    dplyr::distinct(.data$qid, .data$motif_uid, .keep_all = TRUE)
  
  qids  <- sort(unique(motifs$qid))
  feats <- sort(unique(motifs$motif_uid))
  
  ii <- match(motifs$qid, qids)
  jj <- match(motifs$motif_uid, feats)
  ok <- !is.na(ii) & !is.na(jj)
  
  M <- Matrix::sparseMatrix(
    i = ii[ok],
    j = jj[ok],
    x = 1L,
    dims = c(length(qids), length(feats)),
    dimnames = list(qids, feats)
  )
  M@x[M@x > 0] <- 1L
  
  M_all <- M
  
  motif_meta <- motifs %>%
    dplyr::mutate(
      plot_class = normalize_variant(.data$variant)
    ) %>%
    dplyr::group_by(.data$motif_uid) %>%
    dplyr::summarise(
      plot_class = dplyr::first(.data$plot_class),
      n_carriers = dplyr::n_distinct(.data$qid),
      width_median = stats::median(.data$width, na.rm = TRUE),
      width_min = min(.data$width, na.rm = TRUE),
      width_max = max(.data$width, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::arrange(.data$plot_class, dplyr::desc(.data$n_carriers), .data$motif_uid)
  
  rs0 <- Matrix::rowSums(M_all)
  keep_r0 <- which(rs0 > 0)
  M_work <- M_all[keep_r0, , drop = FALSE]
  
  n_present <- Matrix::colSums(M_work)
  p <- as.numeric(n_present / nrow(M_work))
  keep_c <- which(n_present >= as.integer(min_present) & p <= max_present_frac)
  
  if (!length(keep_c)) {
    stop("No features pass filters; try min_present=2 or lower size thresholds.", call. = FALSE)
  }
  
  M_sel <- M_work[, keep_c, drop = FALSE]
  
  rs1 <- Matrix::rowSums(M_sel)
  keep_r1 <- which(rs1 > 0)
  M_sel <- M_sel[keep_r1, , drop = FALSE]
  
  if (nrow(M_sel) < 3) {
    stop("Too few genomes remain after filtering: ", nrow(M_sel), call. = FALSE)
  }
  
  D <- vegan::vegdist(as.matrix(M_sel), method = "jaccard", binary = TRUE)
  pcoa <- ape::pcoa(D, correction = "cailliez")
  
  scores <- as.data.frame(pcoa$vectors[, 1:2, drop = FALSE]) %>%
    tibble::rownames_to_column("qid")
  
  p_plot <- ggplot2::ggplot(scores, ggplot2::aes(x = Axis.1, y = Axis.2)) +
    ggplot2::geom_point(alpha = 0.85, size = 1.8) +
    ggplot2::theme_classic(base_size = 14) +
    ggplot2::labs(
      title = paste0(species_name, ": SV PCoA (Jaccard)"),
      subtitle = sprintf("genomes=%d | features=%d | min_present=%d", nrow(M_sel), ncol(M_sel), min_present),
      x = "SV PCoA 1",
      y = "SV PCoA 2"
    )
  
  ggplot2::ggsave(
    file.path(out_dir, "stepC_sv_pcoa.png"),
    p_plot,
    width = 7,
    height = 5.8,
    dpi = 300
  )
  
  bundle <- list(
    params = list(
      indel_min_bp = indel_min_bp,
      other_min_bp = other_min_bp,
      ro_min = ro_min,
      min_present = min_present,
      max_present_frac = max_present_frac
    ),
    ref_path = ref_path,
    genome_len = L,
    M_all = M_all,
    M_sel = M_sel,
    motif_meta = motif_meta,
    dist = D,
    pcoa = pcoa,
    scores = scores
  )
  
  saveRDS(bundle, file.path(out_dir, "stepC_sv_pcoa_bundle.rds"))
  
  invisible(bundle)
}
