#!/usr/bin/env Rscript
# Estimate the threshold using SHazaM findThreshold defaults: density, edge=0.9, no subsample.
suppressPackageStartupMessages(library(shazam))
suppressPackageStartupMessages(library(jsonlite))
base <- normalizePath(commandArgs(trailingOnly=TRUE)[1])
out_dir <- file.path(base, "shazam_default_density")
dir.create(out_dir, showWarnings=FALSE)
combined <- read.delim(gzfile(file.path(base, "shazam", "nearest_distances.tsv.gz")),
                       stringsAsFactors=FALSE, check.names=FALSE)
distances <- combined$dist_nearest[is.finite(combined$dist_nearest)]
message("Default density threshold from ", length(distances), " finite distances")
threshold <- findThreshold(distances)
value <- slot(threshold, "threshold")
stopifnot(length(value) == 1, is.finite(value), value >= 0)
pdf(file.path(out_dir, "threshold_distribution.pdf"), width=8, height=6)
print(plot(threshold, binwidth=0.01) + ggplot2::ggtitle("SHazaM default density threshold"))
dev.off()
details <- list(software=list(R=R.version.string, shazam=as.character(packageVersion("shazam"))),
                distance=list(model="ham", normalization="len", symmetry="average",
                              VJ_then_length=TRUE, multiple_assignments="first",
                              calculated_separately_within_donor=TRUE),
                threshold=list(value=value, method="density", edge=0.9, subsample="none",
                               note="SHazaM findThreshold defaults"),
                input_cells=nrow(combined), finite_distances=length(distances),
                missing_distances=nrow(combined)-length(distances))
write_json(details, file.path(out_dir, "threshold_details.json"), auto_unbox=TRUE,
           pretty=TRUE, digits=10)
message("Default density threshold: ", value)
