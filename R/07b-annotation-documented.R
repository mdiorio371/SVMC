# ==========================================================================
# SVMC: gene annotation of SVs
# Prokka GFF import and SV-to-gene annotation (canonical annotate_SVs).
# ==========================================================================

# Note: annotate_SVs() lived here as the former annotate_SVs4 (renamed). That copy
# shadowed the current one in 07-annotation.R, which is where it now lives alone.

read_prokka_gff2 <- function(path,
                             keep_types = c("gene","CDS","rRNA","tRNA","tmRNA")) {
  gr <- rtracklayer::import(path)                 # auto-detects GFF3
  if (!is.null(keep_types)) {
    has_type <- "type" %in% names(mcols(gr))
    if (has_type) gr <- gr[mcols(gr)$type %in% keep_types]
  }
  
  df <- as_tibble(as.data.frame(gr))
  # Ensure expected columns exist
  for (nm in c("ID","Parent","gene","Name","locus_tag","product","phase","type","source")) {
    if (!nm %in% names(df)) df[[nm]] <- NA
  }
  
  features <- df %>%
    transmute(
      seqid     = as.character(seqnames),
      source    = as.character(source),
      type      = as.character(type),
      start     = as.integer(start),
      end       = as.integer(end),
      strand    = as.character(strand),
      phase     = suppressWarnings(as.integer(phase)),
      ID        = as.character(ID),
      Parent    = as.character(Parent),
      # prefer gene, else Name, else locus_tag/product as a last resort
      gene      = coalesce_chr(as.character(gene), as.character(Name)),
      locus_tag = as.character(locus_tag),
      product   = as.character(product)
    )
  
  # --- collapse CDS fragments to one row per locus_tag (gene-level) ---
  cds_collapsed <- features %>%
    filter(type == "CDS") %>%
    group_by(seqid, locus_tag) %>%
    summarise(
      start     = min(start, na.rm = TRUE),
      end       = max(end, na.rm = TRUE),
      strand    = na.omit(strand)[1],
      n_parts   = dplyr::n(),
      gene      = na.omit(gene)[1],
      product   = na.omit(product)[1],
      .groups   = "drop"
    ) %>%
    mutate(length = end - start + 1L)
  
  list(features = features, cds = cds_collapsed)
}

