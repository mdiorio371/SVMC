# ==========================================================================
# SVMC: whole-genome alignment (MUMmer/nucmer)
# nucmer command generation, delta parsing/filtering/plotting, benchmarking.
# ==========================================================================

simple_nucmer <- function(
    ref,
    qry,
    alignment_dir,
    output,
    minmatch   = 32,
    nuc_remove = FALSE,
    check_nuc  = TRUE
){
  unfiltered_dir <- file.path(alignment_dir, "unfiltered")
  dir.create(unfiltered_dir, showWarnings = FALSE, recursive = TRUE)
  
  prefix <- file.path(alignment_dir, output)
  delta  <- sprintf("%s.delta", prefix)
  filt   <- file.path(alignment_dir, sprintf("%s_filtered.delta", output))
  unf    <- file.path(unfiltered_dir, sprintf("%s.delta", output))
  
  # back to --mumreference (no --maxmatch)
  nuc_params <- sprintf("--maxgap=500 --mincluster=100 --minmatch=%d", minmatch)
  
  mkdir_cmd  <- sprintf("mkdir -p %s %s", alignment_dir, unfiltered_dir)
  nucmer_cmd <- sprintf("nucmer %s --prefix=%s %s %s",
                        nuc_params, prefix, ref, qry)
  filter_cmd <- sprintf("delta-filter -r -q %s > %s", delta, filt)
  post_cmd   <- if (isTRUE(nuc_remove)) {
    sprintf("rm -f %s", delta)
  } else {
    sprintf("mv %s %s", delta, unf)
  }
  
  core <- paste(mkdir_cmd, nucmer_cmd, filter_cmd, post_cmd, sep = " && ")
  
  if (isTRUE(check_nuc)) {
    sprintf("if [ ! -e %s ]; then %s ; fi", filt, core)
  } else {
    core
  }
}

generate_nucmer_commands <- function(
    genome_matrix, delta_dir, sync_dir,
    minmatch = 32,
    nuc_remove = FALSE,
    check_nuc = TRUE
) {
  # Also create unfiltered dir on the R side (harmless if it already exists)
  unfiltered_dir <- file.path(delta_dir, "unfiltered")
  dir.create(unfiltered_dir, showWarnings = FALSE, recursive = TRUE)
  
  cmds <- apply(genome_matrix, 1, function(x) {
    ref <- x[1]; qry <- x[2]
    
    prefix <- file.path(delta_dir, sprintf("%s_v_%s", ref, qry))
    delta  <- sprintf('%s.delta', prefix)
    filt   <- file.path(delta_dir, sprintf("%s_v_%s_filtered.delta", ref, qry))
    unf    <- file.path(unfiltered_dir, sprintf("%s_v_%s.delta", ref, qry))
    
    nuc_params <- sprintf('--maxmatch --maxgap=500 --mincluster=100 --minmatch=%s', minmatch)
    mkdir_cmd  <- sprintf('mkdir -p "%s" "%s"', delta_dir, unfiltered_dir)
    nucmer_cmd <- sprintf('nucmer %s --prefix="%s" "%s/%s.txt" "%s/%s.txt"',
                          nuc_params, prefix, sync_dir, ref, sync_dir, qry)
    filter_cmd <- sprintf('delta-filter -r -q "%s" > "%s"', delta, filt)
    post_cmd   <- if (isTRUE(nuc_remove)) sprintf('rm -f "%s"', delta) else sprintf('mv "%s" "%s"', delta, unf)
    
    # core pipeline: no leading/trailing semicolons
    core <- paste(mkdir_cmd, nucmer_cmd, filter_cmd, post_cmd, sep = " && ")
    
    if (isTRUE(check_nuc)) {
      sprintf('if [ ! -e "%s" ]; then %s ; fi', filt, core)
    } else {
      core
    }
  })
  
  unname(cmds)
}




