# ==========================================================================
# SVMC: OriC localization & genome orientation
# dnaA detection, dnaA-box scoring, GC-skew disparity, OriC localization.
# ==========================================================================



id_dnaA_boxes <- 
  function(
    genome_seq,
    dnaA_box = 
      DNAString("TTATCCACA")
  ){
    
    forward_matches <-
      matchPattern(dnaA_box, unlist(genome_seq), max.mismatch = 1) %>%
      #matchPattern(dnaA_box, unlist(genome_seq), fixed = F) %>%
      as.data.frame() %>%
      rowwise() %>%
      mutate(
        midpt = round((end+start)/2),
        dbh1 = abs(midpt-1),
        dbh2 = abs(width(genome_seq)-midpt),
        min_dist = min(c(dbh1, dbh2)),
        direction = "forward"
      ) %>% 
      as_tibble()
    
    reverse_matches <- 
      matchPattern(
        dnaA_box, 
        reverseComplement(unlist(genome_seq)), max.mismatch = 1
      ) %>%
      #matchPattern(dnaA_box, reverseComplement(unlist(genome_seq)), fixed = F) %>%
      as.data.frame() %>%
      rowwise() %>%
      mutate(
        midpt = 
          width(genome_seq) - round((end+start)/2) + 1,
        dbh1 = abs(midpt-1),
        dbh2 = abs(width(genome_seq)-midpt),
        min_dist = min(c(dbh1, dbh2)),
        direction = "rev"
      ) %>% 
      as_tibble()
    
    out_tib <- 
      bind_rows(
        forward_matches, 
        reverse_matches
      ) %>% 
      arrange(midpt) %>%
      mutate(
        prev_dist = midpt - lag(midpt, default = min(midpt)),  
        next_dist = lead(midpt, default = max(midpt)) - midpt,  
        d = prev_dist + next_dist, 
        b = 
          (1 / d)
      )
 
    
    return(out_tib)
  }

locate_OriC <- 
  function(
    fasta_file,
    disparity_file,
    fasta_len
  ){
    
    genome_seq <- 
      readDNAStringSet(
        fasta_file
      )

    rearranged_seq <- 
      xscat(
        subseq(genome_seq, start = round(fasta_len/2), end = fasta_len),
        subseq(genome_seq, start = 1, end = round(fasta_len/2)-1)
      )
    
    ### dnaA box check
    genome_seq <- 
      rearranged_seq
    
    dnaA_box_tib <- 
      id_dnaA_boxes(
        genome_seq
      )
    
    
    dbox <- 
      dnaA_box_tib %>%
      transmute(
        loc = midpt, 
        b
      )
    
    #dnaA_box_tib$b %>% boxplot
    
    ### GC check
    writeXStringSet(
      rearranged_seq,
      sprintf(
        "%s/%s.txt",
        oriC_dir, 
        st2$accession[j]
      )
    )
    GC_info <- 
      GC_check(
        sprintf(
          "%s/%s.txt",
          oriC_dir, 
          st2$accession[j]
        ), 
        disparity_file
      )
    
    GC_disp <- 
      fread(
        disparity_file
      ) %>%
      mutate(
        Loci = 
          row_number()
      )
    
    GC_tib <- 
      GC_disp %>%
      transmute(
        GC = `G-C`,
        loc = Loci*1e4
      )
    
    #dbox
    #GC_tib
    dgene <- 
      round(fasta_len/2)
    
    
    
    ### agreement metric
    # ori_score_tib <- 
    #     OriC_score(
    #         GC_disp, dnaA_box_tib, dnaA_gene_pos= fasta_len, 
    #         genome_len = fasta_len
    #         )
    
    # FIXME(SVMC): oriC_scores_v2() is called below but is NOT defined anywhere in
    # the original functions.R. Recreate it or remove this call before the
    # package can pass R CMD check. See handoff 'Known gaps' #1.
    ori_scores <- 
      oriC_scores_v2(
        dbox = dbox,
        GC_tib = GC_tib,
        dgene = round(fasta_len / 2),
        genome_len = fasta_len
      ) 
    #
    # ori_score_plot <- 
    #     ori_scores %>%
    #     select(mid, box_z, gc_z, gene_z, ori_score) %>%
    #     pivot_longer(cols = -mid, names_to = "component", values_to = "value") %>%
    #     ggplot(aes(x = mid / 1000, y = value, color = component)) +
    #     geom_line(size = 1) +
    #     labs(x = "Genome position (Kb)", y = "Normalized score",
    #          title = "Component contributions to OriC agreement score") +
    #     theme_classic()
    
    tier_colors <-
      c(
        High = "#B2D8B2",    # faint green
        Moderate = "#FFCC66",# amber
        Low = "#D3D3D3"      # light grey
      )
    top_regions <- 
      ori_scores %>% 
      dplyr::slice(1:3) %>%#
      mutate(
        rank_label = as.character(rank),
        fill_color = tier_colors[confidence_tier]
      )
    top_regions
    plot_OriC_markers
    
    
    
    dnaA_gene_box_GC_disp <- 
      plot_OriC_markers(
        GC_disp,
        dnaA_box_tib,
        fasta_len,
        top_regions
      )
    
    oriC_plot_dir <- 
      sprintf(
        "%s/OriC",
        plot_dir
      )
    if (!dir.exists(oriC_plot_dir)){dir.create(oriC_plot_dir)}
    ggsave(
      sprintf(
        "%s/%s.png",
        oriC_plot_dir,
        st2$accession[j]
      ),
      plot = dnaA_gene_box_GC_disp, 
      width = 8, height = 6, dpi = 300
    )
  }

compute_disparities <- function(fasta_file, output_file, sample_n = 10000) {
  #' Compute cumulative G-C and A-T disparities along a genome sequence.
  #' Drop-in replacement for nucleotide_disparities.py — runs ~10-20x faster.
  #'
  #' @param fasta_file Path to FASTA file (.txt or .fna or .fna.gz)
  #' @param output_file Path to write CSV with columns G-C and A-T
  #' @param sample_n Sample every N bases (default 10000)
  #' @return Tibble with G-C and A-T columns (also written to output_file)
  
  
  seq <- readDNAStringSet(fasta_file)[[1]]
  seq_len <- nchar(seq)
  n_windows <- floor(seq_len / sample_n)
  
  if (n_windows == 0) {
    af <- alphabetFrequency(seq)  # named vector for DNAString
    out <- data.frame(`G-C` = af["G"] - af["C"],
                      `A-T` = af["A"] - af["T"],
                      check.names = FALSE)
    write.csv(out, output_file, row.names = FALSE)
    return(out)
  }
  
  # Vectorized: split into windows and count all at once
  starts <- seq(1, n_windows * sample_n, by = sample_n)
  ends   <- starts + sample_n - 1
  
  # Use Views for zero-copy subsetting
  v <- Views(seq, start = starts, end = pmin(ends, seq_len))
  af <- alphabetFrequency(v)
  
  # Cumulative sums (matching the Python behavior)
  gc <- cumsum(af[, "G"] - af[, "C"])
  at <- cumsum(af[, "A"] - af[, "T"])
  
  out <- data.frame(`G-C` = as.integer(gc),
                    `A-T` = as.integer(at),
                    check.names = FALSE)
  
  write.csv(out, output_file, row.names = FALSE)
  return(out)
}

GC_check_R <- function(fasta_file, disparity_file) {
  #' Compute GC disparity and locate the GC-skew minimum.
  #' Drop-in replacement for GC_check() — no Python dependency.
  #'
  #' @param fasta_file Path to FASTA file
  #' @param disparity_file Path to write/read disparity CSV
  #' @return Tibble with accession, GC_ori_loc, and optionally ori_dist
  
  
  # Compute disparities (replaces python3 nucleotide_disparities.py)
  compute_disparities(fasta_file, disparity_file)
  
  skew_tib <- fread(disparity_file)
  
  acc_i <- basename(sub(".txt$", "", fasta_file))
  disparities_dir <- dirname(disparity_file)
  
  gc_values <- skew_tib$`G-C`
  min_idx <- which.min(gc_values)
  
  # Check if minimum is at position 1 (already oriented correctly)
  if (min_idx == 1) {
    return(
      tibble(
        accession  = acc_i,
        GC_ori_loc = 1
      )
    )
  }
  
  # Zoom in for precise localization
  minima_coords <- c(
    1e4 * (min_idx - 1),
    1e4 * (min_idx + 1)
  )
  
  original_ff <- readDNAStringSet(fasta_file)
  
  if (minima_coords[2] > width(original_ff)) {
    minima_coords[2] <- width(original_ff)
  }
  if (minima_coords[1] < 1) {
    minima_coords[1] <- 1
  }
  
  disp_regions_dir <- sprintf("%s/regions", disparities_dir)
  if (!dir.exists(disp_regions_dir)) dir.create(disp_regions_dir, recursive = TRUE)
  
  ori_region_file <- sprintf("%s/%s_ori.txt", disp_regions_dir, acc_i)
  
  ori_region <- subseq(original_ff, minima_coords[1], minima_coords[2])
  names(ori_region) <- paste0(acc_i, "_ori_region")
  writeXStringSet(ori_region, ori_region_file)
  
  # Fine-grained disparity at single-base resolution
  ori_disparity_file <- sprintf("%s/%s_ori_region.csv", disp_regions_dir, acc_i)
  compute_disparities(ori_region_file, ori_disparity_file, sample_n = 1)
  
  ori_disp <- fread(ori_disparity_file)
  GC_min_region_idx <- which.min(ori_disp$`G-C`)[1]
  ori_location <- minima_coords[1] + GC_min_region_idx
  
  tibble(
    accession     = acc_i,
    GC_ori_loc    = ori_location,
    ori_dist      = min(abs(1 - ori_location), abs(ori_location - width(original_ff))),
    ori_dist_frac = round(100 * ori_dist / width(original_ff), 4),
    genome_len    = as.numeric(width(original_ff))
  )
}

# --------------------------------------------------------------------------
# Internal placeholder for the multi-marker OriC scorer.
#
# locate_OriC() calls oriC_scores_v2() to combine dnaA-box density and GC-skew
# into a single OriC score, but the original functions.R never defined it
# (see handoff 'Known gaps' #1). This stub keeps the package self-consistent
# (no undefined globals) and fails loudly rather than returning wrong results.
# Recreate the real implementation, or supply OriC coordinates directly,
# before relying on locate_OriC().
# Not exported.
# --------------------------------------------------------------------------
oriC_scores_v2 <- function(dbox, GC_tib, dgene, genome_len) {
  stop(
    "oriC_scores_v2() is not yet implemented. It is required by locate_OriC() ",
    "to merge dnaA-box density and GC-skew into multi-marker OriC scores. ",
    "Recreate it (or provide OriC coordinates directly) before using ",
    "locate_OriC(). See the package issue tracker.",
    call. = FALSE
  )
}
