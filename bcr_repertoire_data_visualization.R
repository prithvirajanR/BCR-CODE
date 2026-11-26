# =====================================================================
# Heatmap of per-sample BCR features with donor annotations (RStudio)
# Rows = samples, columns = features (colour = column z-score).
# Left-hand colour bars = tissue, disease state, age, sex (if in the metadata file).
# Inputs: filtered_paired_bcr_cells.csv
#         donor_metadata.csv  (optional: sample_id, disease_state, age, sex, donor_id)
#         clone_summary_per_sample.csv  (optional: adds % cells in expanded clones)
# =====================================================================

CELLS_FILE    <- "bcr_output/filtered_paired_bcr_cells.csv"
META_FILE     <- "donor_metadata.csv"
CLONE_SUMMARY <- "clone_output/clone_summary_per_sample.csv"
OUT_DIR       <- "stats_plots"
MIN_CELLS     <- 100        # samples below this are kept but marked with * (noisy fractions)
CLUSTER_ROWS  <- FALSE      # TRUE = cluster samples by similarity; FALSE = group by tissue

dir.create(OUT_DIR, showWarnings = FALSE)
pkgs <- c("dplyr", "pheatmap")
new  <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(new)) install.packages(new, repos = "https://cloud.r-project.org")
suppressPackageStartupMessages({ library(dplyr); library(pheatmap) })

# ---- per-sample features ----
cells <- read.csv(CELLS_FILE, stringsAsFactors = FALSE)

# corrected tissue labels from donor_metadata.csv (fixes samples 1BCR-6BCR, which were "Unknown")
if (file.exists(META_FILE)) {
  tm <- read.csv(META_FILE, stringsAsFactors = FALSE, na.strings = c("", "NA"))
  if ("tissue" %in% colnames(tm)) {
    t2 <- tm$tissue[match(cells$sample_id, tm$sample_id)]
    cells$tissue <- ifelse(is.na(t2), cells$tissue, t2)
  }
}

ps <- cells %>%
  group_by(sample_id, tissue) %>%
  summarise(n_cells        = n(),
            IgM            = mean(isotype == "IgM"),
            IgG            = mean(isotype == "IgG"),
            IgA            = mean(isotype == "IgA"),
            IgD            = mean(isotype == "IgD"),
            CDR3_heavy     = median(cdr3_length_heavy, na.rm = TRUE),
            CDR3_light     = median(cdr3_length_light, na.rm = TRUE),
            lambda_frac    = mean(light_chain == "IGL"),
            .groups = "drop") %>%
  mutate(log10_cells = log10(n_cells))

if (file.exists(CLONE_SUMMARY)) {
  cs <- read.csv(CLONE_SUMMARY, stringsAsFactors = FALSE) %>%
    select(sample_id, pct_expanded = pct_cells_in_expanded)
  ps <- left_join(ps, cs, by = "sample_id")
}

# ---- donor metadata (optional) ----
if (file.exists(META_FILE)) {
  meta <- read.csv(META_FILE, stringsAsFactors = FALSE, na.strings = c("", "NA"))
  keep <- intersect(c("sample_id", "donor_id", "disease_state", "age", "sex"), colnames(meta))
  meta <- meta[, keep, drop = FALSE]
  if ("age" %in% colnames(meta)) meta$age <- suppressWarnings(as.numeric(meta$age))
  ps <- left_join(ps, meta, by = "sample_id")
}

# ---- order rows: tissue, then sample ----
ps$tissue <- factor(ps$tissue, levels = c("Nasal", "PBMC", "Unknown"))
if ("disease_state" %in% colnames(ps)) {        # within each tissue: healthy, active, convalescent
  ps$disease_state <- factor(ps$disease_state, levels = c("healthy", "active", "convalescent"))
  ps <- ps %>% arrange(tissue, disease_state, sample_id)
} else {
  ps <- ps %>% arrange(tissue, sample_id)
}

lab <- sub("^GSM[0-9]+_", "", ps$sample_id)
lab <- sub("Subject_", "", lab)
lab <- ifelse(ps$n_cells < MIN_CELLS, paste0(lab, " *"), lab)

feat <- intersect(c("log10_cells", "IgM", "IgG", "IgA", "IgD", "CDR3_heavy", "CDR3_light",
                    "lambda_frac", "pct_expanded"), colnames(ps))
mat <- as.matrix(ps[, feat]); rownames(mat) <- lab

# ---- row annotations ----
ann <- data.frame(Tissue = as.character(ps$tissue), row.names = lab)
ann_cols <- list(Tissue = c(Nasal = "#2a9d8f", PBMC = "#e76f51", Unknown = "grey60"))
for (v in c("disease_state", "sex", "age")) {
  if (v %in% colnames(ps) && any(!is.na(ps[[v]]))) {
    ann[[v]] <- ps[[v]]
    if (v == "disease_state") {
      ann[[v]] <- as.character(ps[[v]])
      ann_cols[[v]] <- c(healthy = "#6c757d", active = "#d62828", convalescent = "#2a6f97")
    } else if (v != "age") {
      lv <- sort(unique(na.omit(ps[[v]])))
      ann_cols[[v]] <- setNames(c("#264653", "#e9c46a", "#9b5de5", "#f15bb5", "#00bbf9")[seq_along(lv)], lv)
    }
  }
}
names(ann)[names(ann) == "disease_state"] <- "Disease state"
names(ann_cols)[names(ann_cols) == "disease_state"] <- "Disease state"
names(ann)[names(ann) == "sex"] <- "Sex"
names(ann_cols)[names(ann_cols) == "sex"] <- "Sex"
names(ann)[names(ann) == "age"] <- "Age"

gaps <- if (!CLUSTER_ROWS) cumsum(table(ps$tissue))[-nlevels(ps$tissue)] else NULL
gaps <- gaps[gaps > 0 & gaps < nrow(mat)]

# ---- heatmap ----
png(file.path(OUT_DIR, "heatmap_samples.png"), width = 1500, height = 1700, res = 170)
pheatmap(mat,
         scale             = "column",                       # z-score each feature
         cluster_rows      = CLUSTER_ROWS,
         cluster_cols      = FALSE,
         gaps_row          = if (CLUSTER_ROWS) NULL else gaps,
         annotation_row    = ann,
         annotation_colors = ann_cols,
         color             = colorRampPalette(c("#2c7bb6", "white", "#d7191c"))(100),
         display_numbers   = round(mat, 2),
         number_color      = "black", fontsize_number = 6,
         main              = "Per-sample BCR profile (colour = column z-score)\n* = fewer than 100 paired cells",
         border_color      = NA)
dev.off()

write.csv(ps, file.path(OUT_DIR, "heatmap_values.csv"), row.names = FALSE)
cat("Saved", file.path(OUT_DIR, "heatmap_samples.png"), "\n")


