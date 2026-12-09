
library(dplyr)
library(tidyr)
library(readr)
library(stringr)

# Work from this script's own folder, however it is run: the active RStudio tab,
# Rscript, or source().
local({
  d <- NULL
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- rstudioapi::getActiveDocumentContext()$path
    if (nzchar(p)) d <- dirname(p)
  }
  if (is.null(d)) {
    a <- commandArgs(trailingOnly = FALSE)
    p <- sub("^--file=", "", a[grepl("^--file=", a)])
    if (length(p)) d <- dirname(normalizePath(p[1]))
  }
  if (is.null(d)) {
    p <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NULL)
    if (!is.null(p)) d <- dirname(p)
  }
  if (is.null(d)) stop("Could not determine the script folder: setwd() to it manually.")
  setwd(d)
})

STAGE1 <- "../../01_assay_datasets"

FIG5_SRC <- c(
  "merge_finalfig.csv"                = "mo_icc",
  "53bp1_finalfig.csv"                = "mo_icc",
  "h2ax_finalfig.csv"                 = "mo_icc",
  "01005_finalfig.csv"                = "mo_qpcr",
  "01006_finalfig.csv"                = "mo_qpcr",
  "lipidomics_mainclass_finalfig.csv" = "mo_lipidomics"
)

fig5_in <- function(filename) {
  key <- basename(filename)
  folder <- unname(FIG5_SRC[key])
  if (is.na(folder)) stop("No stage-1 source registered for: ", key)
  p <- file.path(STAGE1, folder, "processed_data", "datasets", key)
  if (!file.exists(p)) stop("Stage-1 dataset not found (run the ", folder,
                            " script first): ", p)
  p
}

for (d in c("processed_data/datasets", "processed_data/results")) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

META_COLS <- c("Line", "Treatment", "Batch", "Sample_Type", "Sample_Type_split",
               "Condition", "Condition_split", "Condition_split_new", "Dataset")

JOIN_KEYS <- c(META_COLS, "Sample", "Passage", "Genotype")

MERGE_FEATURES <- c(
  "NucMask_mean", "NucPicnotic_over_NucArea_mean", "GFAPMaskByNuc_mean", "THMaskByNuc_mean",
  "THFragmentation_mean", "NodesNormTH_mean", "LinksNormTH_mean",
  "SkelGFAP_mean", "LinksGFAP_mean", "LinksNormGFAP_mean"
)

BP1_FEATURES <- c(
  "v53BP1Mask_mean", "v53BP1MaskByNuc_mean",
  "v53BP1_InGFAP_mean", "v53BP1_InTH_mean",
  "v53BP1_Mask_in_Nuc_mean",
  "v53BP1_Mask_in_GFAPNuc_by_GFAPMask_mean",
  "v53BP1_Mask_in_GFAPNuc_by_GFAPSkel_mean",
  "v53BP1_Mask_in_THNuc_by_THMask_mean",
  "v53BP1_Mask_in_THNuc_by_THSkel_mean",
  "v53BP1_Mask_in_GFAPNuc_by_NucMask_mean"
)

H2AX_FEATURES <- c(
  "H2AXMask_mean", "H2AXMaskByNuc_mean",
  "H2AX_InGFAP_mean", "H2AX_InTH_mean",
  "H2AX_Mask_in_Nuc_mean",
  "H2AX_Mask_in_GFAPNuc_by_GFAPMask_mean",
  "H2AX_Mask_in_GFAPNuc_by_GFAPSkel_mean",
  "H2AX_Mask_in_THNuc_by_THMask_mean",
  "H2AX_Mask_in_THNuc_by_THSkel_mean",
  "H2AX_Mask_in_GFAPNuc_by_NucMask_mean"
)

ICC_FEATURES <- c(MERGE_FEATURES, BP1_FEATURES, H2AX_FEATURES)

QPCR_FEATURES <- c("HMGB1", "LAMB1", "TP53BP1", "TH")

LIPID_FEATURES <- c(
  "Acidic glycosphingolipids",
  "Ceramides",
  "Diradylglycerols",
  "Fatty esters",
  "Glycerophosphocholines",
  "Glycerophosphoethanolamines",
  "Glycerophosphoglycerols",
  "Glycerophosphoinositols",
  "Glycerophosphoserines",
  "Monoradylglycerols",
  "Neutral glycosphingolipids",
  "Phosphosphingolipids",
  "Quinones and hydroquinones",
  "Sphingoid bases",
  "Sterols",
  "Triradylglycerols"
)


add_meta_mo <- function(df) {
  df %>%
    mutate(
      Line = case_when(
        Line == "GC"     ~ "T4GC",
        Line == "MUT"    ~ "T4M",
        Line == "T4 MUT" ~ "T4M",
        TRUE             ~ Line
      ),
      Treatment   = if_else(Treatment == "OLD", "AGED", Treatment),
      Sample_Type = if_else(Sample_Type == "HEALTHY", "HT", Sample_Type),
      Passage = case_when(
        Treatment == "YOUNG" & Batch == "B1" ~ "5",
        Treatment == "YOUNG" & Batch == "B2" ~ "6",
        Treatment == "YOUNG" & Batch == "B3" ~ "7",
        Treatment == "AGED"  & Batch == "B1" ~ "17",
        Treatment == "AGED"  & Batch == "B2" ~ "18",
        Treatment == "AGED"  & Batch == "B3" ~ "19",
        TRUE ~ NA_character_
      ),
      .line_lbl = if_else(Line == "338", "C338", Line),
      .trt_code = if_else(Treatment == "YOUNG", "Y", "O"),
      Sample    = paste(.line_lbl, Passage, .trt_code, Sample_Type, sep = "_"),
      Genotype  = case_when(
        Line == "A13"  ~ "HT",
        Line == "T4GC" ~ "GC",
        Line == "T4M"  ~ "PD",
        Line == "338"  ~ "PD",
        TRUE           ~ NA_character_
      ),
      Condition           = paste(Sample_Type, Treatment),
      Sample_Type_split   = Sample_Type,
      Condition_split     = Condition,
      Condition_split_new = Condition
    ) %>%
    dplyr::select(-.line_lbl, -.trt_code)
}

log_pos <- function(x) { out <- rep(NA_real_, length(x)); ok <- is.finite(x) & x > 0; out[ok] <- log(x[ok]); out }

zscore_numeric <- function(df, log_scale = FALSE) {
  tf <- if (log_scale) log_pos else identity
  df %>% mutate(across(where(is.numeric), ~ as.numeric(scale(tf(.x)))))
}

ref_score_numeric <- function(df, log_scale = FALSE) {
  num_cols <- df %>% dplyr::select(where(is.numeric)) %>% names()
  if (log_scale) df <- df %>% mutate(across(all_of(num_cols), log_pos))
  ht_young <- df %>% filter(Sample_Type == "HT", Treatment == "YOUNG")
  df %>%
    mutate(across(
      all_of(num_cols),
      ~ {
        ref <- ht_young[[cur_column()]]
        m   <- mean(ref, na.rm = TRUE)
        s   <- sd(ref,   na.rm = TRUE)
        if (is.na(s) || s == 0) NA_real_ else (.x - m) / s
      }
    ))
}


COLLAPSE_KEYS <- c(META_COLS, "Sample", "Sample_ID", "Target", "Pathway",
                   "Passage", "Genotype")

mean_finite <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) NA_real_ else mean(x)
}

collapse_fields <- function(df) {
  keys <- intersect(COLLAPSE_KEYS, names(df))
  nums <- names(df)[vapply(df, is.numeric, logical(1))]
  if (length(keys) == 0L) return(df)
  df %>%
    dplyr::select(dplyr::all_of(c(keys, nums))) %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(keys))) %>%
    dplyr::summarise(dplyr::across(dplyr::all_of(nums), mean_finite),
                     .groups = "drop")
}

read_idx <- function(filename) {
  read_csv(fig5_in(filename), show_col_types = FALSE) %>% dplyr::select(-1) %>%
    collapse_fields()
}

read_no_drop <- function(filename) {
  read_csv(fig5_in(filename), show_col_types = FALSE) %>%
    collapse_fields()
}

full_join_all <- function(df_list) {
  result <- df_list[[1]]
  for (df in df_list[-1]) {
    result <- full_join(result, df, by = JOIN_KEYS, suffix = c("", "_DUP"))
    result <- dplyr::select(result, -ends_with("_DUP"))
  }
  result
}

join_avg <- function(left, right, avg_cols = character(0)) {
  result <- full_join(left, right, by = JOIN_KEYS, suffix = c("_A", "_B"))
  for (col in avg_cols) {
    col_a <- paste0(col, "_A")
    col_b <- paste0(col, "_B")
    if (col_a %in% names(result) && col_b %in% names(result)) {
      result[[col]] <- rowMeans(cbind(result[[col_a]], result[[col_b]]),
                                na.rm = TRUE)
      result <- dplyr::select(result, -all_of(c(col_a, col_b)))
    }
  }
  result
}

pivot_long <- function(raw_wide, z_wide, ref_wide, features, modality) {
  long_raw <- raw_wide %>%
    pivot_longer(cols = where(is.numeric),
                 names_to = "feature", values_to = "Score")
  
  long_z <- z_wide %>%
    pivot_longer(cols = where(is.numeric),
                 names_to = "feature", values_to = "Score_z")
  
  long_ref <- ref_wide %>%
    pivot_longer(cols = where(is.numeric),
                 names_to = "feature", values_to = "Score_ref")
  
  long_raw %>%
    left_join(long_z,   by = c(JOIN_KEYS, "feature")) %>%
    left_join(long_ref, by = c(JOIN_KEYS, "feature")) %>%
    filter(feature %in% features) %>%
    mutate(Modality = modality) %>%
    dplyr::select(feature, Sample, Score, Line, Passage, Treatment, Sample_Type, Batch,
           Sample_Type_split, Condition, Condition_split, Condition_split_new,
           Dataset, Score_z, Score_ref, Modality, Genotype)
}


cat("Reading ICC files...\n")

merge_full <- read_idx("merge_finalfig.csv") %>%
  dplyr::select(-any_of("OrganoidID")) %>%
  mutate(Dataset = "01") %>%
  add_meta_mo()
merge_z_full   <- zscore_numeric(merge_full, log_scale = TRUE)
merge_ref_full <- ref_score_numeric(merge_full, log_scale = TRUE)
merge_raw <- merge_full     %>% dplyr::select(all_of(c(JOIN_KEYS, MERGE_FEATURES)))
merge_z   <- merge_z_full   %>% dplyr::select(all_of(c(JOIN_KEYS, MERGE_FEATURES)))
merge_ref <- merge_ref_full %>% dplyr::select(all_of(c(JOIN_KEYS, MERGE_FEATURES)))

bp1_full <- read_idx("53bp1_finalfig.csv") %>%
  mutate(Dataset = "01") %>%
  add_meta_mo()
bp1_z_full   <- zscore_numeric(bp1_full, log_scale = TRUE)
bp1_ref_full <- ref_score_numeric(bp1_full, log_scale = TRUE)
bp1_raw <- bp1_full     %>% dplyr::select(all_of(c(JOIN_KEYS, BP1_FEATURES)))
bp1_z   <- bp1_z_full   %>% dplyr::select(all_of(c(JOIN_KEYS, BP1_FEATURES)))
bp1_ref <- bp1_ref_full %>% dplyr::select(all_of(c(JOIN_KEYS, BP1_FEATURES)))

h2ax_full <- read_idx("h2ax_finalfig.csv") %>%
  mutate(Dataset = "01") %>%
  add_meta_mo()
h2ax_z_full   <- zscore_numeric(h2ax_full, log_scale = TRUE)
h2ax_ref_full <- ref_score_numeric(h2ax_full, log_scale = TRUE)
h2ax_raw <- h2ax_full     %>% dplyr::select(all_of(c(JOIN_KEYS, H2AX_FEATURES)))
h2ax_z   <- h2ax_z_full   %>% dplyr::select(all_of(c(JOIN_KEYS, H2AX_FEATURES)))
h2ax_ref <- h2ax_ref_full %>% dplyr::select(all_of(c(JOIN_KEYS, H2AX_FEATURES)))

icc_raw_wide <- full_join_all(list(merge_raw, bp1_raw, h2ax_raw))
icc_z_wide   <- full_join_all(list(merge_z,   bp1_z,   h2ax_z))
icc_ref_wide <- full_join_all(list(merge_ref, bp1_ref, h2ax_ref))

cat(sprintf("  ICC merged: %d rows x %d columns\n",
            nrow(icc_z_wide), ncol(icc_z_wide)))


cat("Reading qPCR files...\n")


d1d2_full <- read_no_drop("01006_finalfig.csv") %>%
  mutate(Dataset = if_else(str_sub(Sample, 1, 2) == "G1", "01", "02")) %>%
  add_meta_mo()
q06 <- intersect(c("IL6", "IL1B", "CDNK2A", "TP53BP1", "NR2F1", "NR2F2"), names(d1d2_full))
d1d2_full <- d1d2_full %>%
  mutate(across(all_of(q06), ~ log2(.x))) %>%
  group_by(across(all_of(setdiff(JOIN_KEYS, "Dataset")))) %>%
  summarise(across(all_of(q06), ~ { v <- .x[is.finite(.x)]; if (length(v)) mean(v) else NA_real_ }),
            .groups = "drop") %>%
  mutate(Dataset = "02")
d1d2_z_full   <- zscore_numeric(d1d2_full)
d1d2_ref_full <- ref_score_numeric(d1d2_full)
d1d2_raw <- d1d2_full     %>% dplyr::select(all_of(JOIN_KEYS),
                                     any_of(c("IL6", "IL1B", "CDNK2A",
                                              "TP53BP1", "NR2F1", "NR2F2",
                                              "RPL37A")))
d1d2_z   <- d1d2_z_full   %>% dplyr::select(all_of(JOIN_KEYS),
                                     any_of(c("IL6", "IL1B", "CDNK2A",
                                              "TP53BP1", "NR2F1", "NR2F2",
                                              "RPL37A")))
d1d2_ref <- d1d2_ref_full %>% dplyr::select(all_of(JOIN_KEYS),
                                     any_of(c("IL6", "IL1B", "CDNK2A",
                                              "TP53BP1", "NR2F1", "NR2F2",
                                              "RPL37A")))

cat("  qPCR 01006 used directly (01003+01004 dropped)...\n")
qpcr12_raw <- d1d2_raw
qpcr12_z   <- d1d2_z
qpcr12_ref <- d1d2_ref

d2_full <- read_no_drop("01005_finalfig.csv") %>%
  dplyr::select(-any_of("Sample")) %>%
  mutate(Dataset = "02") %>%
  add_meta_mo() %>%
  mutate(across(any_of(c("HMGB1", "LAMB1", "TH")), ~ log2(.x)))
d2_z_full   <- zscore_numeric(d2_full)
d2_ref_full <- ref_score_numeric(d2_full)
d2_raw <- d2_full     %>% dplyr::select(all_of(JOIN_KEYS),
                                 any_of(c("HMGB1", "LAMB1", "RPL37A", "TH")))
d2_z   <- d2_z_full   %>% dplyr::select(all_of(JOIN_KEYS),
                                 any_of(c("HMGB1", "LAMB1", "RPL37A", "TH")))
d2_ref <- d2_ref_full %>% dplyr::select(all_of(JOIN_KEYS),
                                 any_of(c("HMGB1", "LAMB1", "RPL37A", "TH")))

qpcr_raw_wide <- full_join_all(list(qpcr12_raw, d2_raw))
qpcr_z_wide   <- full_join_all(list(qpcr12_z,   d2_z))
qpcr_ref_wide <- full_join_all(list(qpcr12_ref, d2_ref))

cat(sprintf("  qPCR merged: %d rows x %d columns\n",
            nrow(qpcr_z_wide), ncol(qpcr_z_wide)))


cat("Reading lipidomics file...\n")

lipid_full <- read_idx("lipidomics_mainclass_finalfig.csv") %>%
  dplyr::select(-any_of(c("Sample_ID", "Sample_ID_long", "Condition_split_GC"))) %>%
  add_meta_mo()
lipid_z_full   <- zscore_numeric(lipid_full)
lipid_ref_full <- ref_score_numeric(lipid_full)
lipid_raw <- lipid_full     %>% dplyr::select(all_of(c(JOIN_KEYS, LIPID_FEATURES)))
lipid_z   <- lipid_z_full   %>% dplyr::select(all_of(c(JOIN_KEYS, LIPID_FEATURES)))
lipid_ref <- lipid_ref_full %>% dplyr::select(all_of(c(JOIN_KEYS, LIPID_FEATURES)))

cat(sprintf("  Lipidomics: %d rows x %d columns\n",
            nrow(lipid_raw), ncol(lipid_raw)))


cat("Building unformatted wide table...\n")

mo_z_wide <- full_join_all(list(icc_z_wide, qpcr_z_wide, lipid_z))

cat(sprintf("  Merged: %d rows x %d columns\n",
            nrow(mo_z_wide), ncol(mo_z_wide)))

write_csv(mo_z_wide, "processed_data/datasets/mo_z_finalfig_unformatted.csv")
cat("Saved: mo_z_finalfig_unformatted.csv\n")


cat("Pivoting to long format...\n")

icc_long   <- pivot_long(icc_raw_wide,  icc_z_wide,  icc_ref_wide,
                         ICC_FEATURES,  "icc")
qpcr_long  <- pivot_long(qpcr_raw_wide, qpcr_z_wide, qpcr_ref_wide,
                         QPCR_FEATURES, "qpcr")
lipid_long <- pivot_long(lipid_raw,     lipid_z,     lipid_ref,
                         LIPID_FEATURES, "lipids")

mo_formatted <- bind_rows(icc_long, qpcr_long, lipid_long)

write_csv(mo_formatted, "processed_data/datasets/mo_z_finalfig_formatted.csv")
cat("Saved: mo_z_finalfig_formatted.csv\n")


cat("\n-- Summary ------------------------------------------------------------------\n")
cat(sprintf("mo_z_finalfig_unformatted : %d rows x %d cols (wide, all z-scored features)\n",
            nrow(mo_z_wide), ncol(mo_z_wide)))
cat(sprintf("mo_z_finalfig_formatted   : %d rows x %d cols (incl. Score_ref)\n",
            nrow(mo_formatted), ncol(mo_formatted)))
cat(sprintf("  icc      rows : %d  (%d features x 24 samples)\n",
            nrow(icc_long),   n_distinct(icc_long$feature)))
cat(sprintf("  qpcr     rows : %d  (%d features x samples)\n",
            nrow(qpcr_long),  n_distinct(qpcr_long$feature)))
cat(sprintf("  lipids   rows : %d  (%d features x 24 samples)\n",
            nrow(lipid_long), n_distinct(lipid_long$feature)))
cat(sprintf("  Total unique features : %d\n", n_distinct(mo_formatted$feature)))
cat("-----------------------------------------------------------------------------\n")