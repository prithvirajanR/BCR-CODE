#!/usr/bin/env Rscript
# Calculate donor-wise SHazaM nearest-neighbour distances only.
# Threshold estimation is performed separately by run_shazam_default.R.
suppressPackageStartupMessages(library(shazam))
base <- normalizePath(commandArgs(trailingOnly=TRUE)[1])
input_dir <- file.path(base, "input", "by_donor")
out_dir <- file.path(base, "shazam")
dir.create(out_dir, showWarnings=FALSE)
dir.create(file.path(out_dir, "by_donor"), showWarnings=FALSE)
files <- sort(list.files(input_dir, pattern="[.]tsv$", full.names=TRUE))
all_dist <- list()
for (f in files) {
  donor <- sub("[.]tsv$", "", basename(f))
  message("SHazaM distances: ", donor)
  cached_file <- file.path(out_dir, "by_donor", paste0(donor, "_distances.tsv"))
  if (file.exists(cached_file)) {
    keep <- read.delim(cached_file, stringsAsFactors=FALSE, check.names=FALSE)
  } else {
    db <- read.delim(f, stringsAsFactors=FALSE, check.names=FALSE)
    dist <- distToNearest(db, sequenceColumn="junction", vCallColumn="v_call",
                          jCallColumn="j_call", model="ham", normalize="len",
                          symmetry="avg", first=TRUE, VJthenLen=TRUE,
                          nproc=4, onlyHeavy=TRUE, keepVJLgroup=TRUE,
                          progress=FALSE)
    stopifnot(nrow(dist) == nrow(db), !anyDuplicated(dist$cell_id))
    keep <- dist[, c("sequence_id", "cell_id", "donor_id", "sample_id", "tissue",
                     "v_call", "j_call", "dist_nearest")]
    write.table(keep, cached_file, sep="\t", quote=FALSE, row.names=FALSE)
  }
  all_dist[[donor]] <- keep
}
combined <- do.call(rbind, all_dist)
gz <- gzfile(file.path(out_dir, "nearest_distances.tsv.gz"), "w")
write.table(combined, gz, sep="\t", quote=FALSE, row.names=FALSE)
close(gz)
message("Saved distances for ", nrow(combined), " cells; ",
        sum(is.finite(combined$dist_nearest)), " are finite")
