
library(dplyr)
library(tidyr)
library(readr)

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
  "53bp1_finalfig.csv"              = "nesc_icc",
  "cc3ki67_finalfig.csv"            = "nesc_icc",
  "lamb1_finalfig.csv"              = "nesc_icc",
  "tom20_skel_finalfig.csv"         = "nesc_icc",
  "sox2_foxa2_finalfig.csv"         = "nesc_icc",
  "tom20_finalfig.csv"              = "nesc_icc",
  "h2ax_finalfig.csv"               = "nesc_icc",
  "gsva_scores_nesc_z_finalfig.csv" = "nesc_rnaseq"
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
               "Condition", "Condition_split", "Condition_split_new")

JOIN_KEYS <- c(META_COLS, "Sample", "Passage", "Genotype")

DROP_COLS <- c("Well")

FEATURES_KEEP <- c(
  "X53BP1_foci_per_nucleus",
  "CC3_n_positive_cells_per_nucleus",
  "KI67_n_positive_cells_per_nucleus",
  "H2AX_foci_per_nucleus",
  "SOX2_area_per_nuclear_area",
  "FOXA2_area_per_nuclear_area",
  "LAMINB1_area_per_nuclear_area",
  "TOM20_area_px_per_nucleus",
  "Link_per_SkelPixel"
)


add_sample_passage <- function(df) {
  df %>%
    mutate(
      Line = if_else(Line == "T4MUT", "T4M", Line),
      Passage = case_when(
        Treatment == "YOUNG" & Batch == "B1" ~ "5",
        Treatment == "YOUNG" & Batch == "B2" ~ "6",
        Treatment == "YOUNG" & Batch == "B3" ~ "7",
        Treatment == "AGED"  & Batch == "B1" ~ "19",
        Treatment == "AGED"  & Batch == "B2" ~ "20",
        Treatment == "AGED"  & Batch == "B3" ~ "21",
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
      )
    ) %>%
    dplyr::select(-.line_lbl, -.trt_code)
}

log_pos <- function(x) { out <- rep(NA_real_, length(x)); ok <- is.finite(x) & x > 0; out[ok] <- log(x[ok]); out }

zscore_numeric <- function(df, log_scale = TRUE) {
  tf <- if (log_scale) log_pos else identity
  df %>% mutate(across(where(is.numeric), ~ as.numeric(scale(tf(.x)))))
}

ref_score_numeric <- function(df, log_scale = TRUE) {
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

geo_mean_pos <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  p <- x[x > 0]
  if (length(p)) exp(mean(log(p))) else 0
}
mean_finite <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) NA_real_ else mean(x)
}

collapse_fields <- function(df) {
  keys <- intersect(COLLAPSE_KEYS, names(df))
  nums <- setdiff(names(df)[vapply(df, is.numeric, logical(1))], "Area")
  if (length(keys) == 0L) return(df)
  if ("Well" %in% names(df))
    df <- df %>%
      dplyr::group_by(dplyr::across(dplyr::all_of(c(keys, "Well")))) %>%
      dplyr::summarise(dplyr::across(dplyr::all_of(nums), geo_mean_pos), .groups = "drop")
  df %>%
    dplyr::select(dplyr::all_of(c(keys, nums))) %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(keys))) %>%
    dplyr::summarise(dplyr::across(dplyr::all_of(nums), geo_mean_pos),
                     .groups = "drop")
}

read_icc <- function(filename) {
  read_csv(fig5_in(filename), show_col_types = FALSE) %>%
    dplyr::select(-1) %>%
    collapse_fields() %>%
    dplyr::select(-any_of(DROP_COLS))
}

full_join_all <- function(df_list) {
  result <- df_list[[1]]
  for (df in df_list[-1]) {
    result <- full_join(result, df, by = JOIN_KEYS, suffix = c("", "_DUP"))
    result <- dplyr::select(result, -ends_with("_DUP"))
  }
  result
}


cat("Reading ICC CSV files...\n")

bp1_raw       <- read_icc("53bp1_finalfig.csv")        %>% add_sample_passage()
cc3_raw       <- read_icc("cc3ki67_finalfig.csv")       %>% add_sample_passage()
lamb1_raw     <- read_icc("lamb1_finalfig.csv")         %>% add_sample_passage()
skel_raw      <- read_icc("tom20_skel_finalfig.csv")    %>% add_sample_passage()
sox2foxa2_raw <- read_icc("sox2_foxa2_finalfig.csv")    %>% add_sample_passage()
tom20_raw     <- read_icc("tom20_finalfig.csv")         %>% add_sample_passage()

h2ax_raw <- read_icc("h2ax_finalfig.csv") %>%
  add_sample_passage() %>%
  dplyr::select(-starts_with("SOX2"))

raw_list <- list(bp1_raw, cc3_raw, h2ax_raw, lamb1_raw,
                 skel_raw, sox2foxa2_raw, tom20_raw)


cat("Z-scoring and ref-scoring numeric columns (per file)...\n")

z_list   <- lapply(raw_list, zscore_numeric)
ref_list <- lapply(raw_list, ref_score_numeric)

icc_z_wide   <- full_join_all(z_list)
icc_ref_wide <- full_join_all(ref_list)
icc_raw_wide <- full_join_all(raw_list)

cat(sprintf("  Merged: %d rows x %d columns\n", nrow(icc_z_wide), ncol(icc_z_wide)))

extra_char <- icc_raw_wide %>%
  dplyr::select(-all_of(JOIN_KEYS)) %>%
  dplyr::select(where(is.character)) %>%
  names()
if (length(extra_char) > 0) {
  warning("Unexpected character columns outside JOIN_KEYS: ",
          paste(extra_char, collapse = ", "))
}


write_csv(icc_z_wide, "processed_data/datasets/nesc_z_finalfig_unformatted.csv")
cat("Saved: nesc_z_finalfig_unformatted.csv\n")


cat("Pivoting to long format...\n")

icc_long_z <- icc_z_wide %>%
  pivot_longer(cols      = where(is.numeric),
               names_to  = "feature",
               values_to = "Score_z")

icc_long_ref <- icc_ref_wide %>%
  pivot_longer(cols      = where(is.numeric),
               names_to  = "feature",
               values_to = "Score_ref")

icc_long_raw <- icc_raw_wide %>%
  pivot_longer(cols      = where(is.numeric),
               names_to  = "feature",
               values_to = "Score")

icc_formatted <- icc_long_raw %>%
  left_join(icc_long_z,   by = c(JOIN_KEYS, "feature")) %>%
  left_join(icc_long_ref, by = c(JOIN_KEYS, "feature")) %>%
  filter(feature %in% FEATURES_KEEP) %>%
  mutate(Modality = "icc") %>%
  dplyr::select(feature, Sample, Score, Line, Passage, Treatment, Sample_Type, Batch,
         Sample_Type_split, Condition, Condition_split, Condition_split_new,
         Score_z, Score_ref, Modality, Genotype)


cat("Loading gsva_scores_nesc_z_finalfig.csv...\n")

gsva <- read_csv(fig5_in("gsva_scores_nesc_z_finalfig.csv"), show_col_types = FALSE) %>%
  dplyr::select(-any_of("libSize")) %>%
  dplyr::rename(feature = Pathway) %>%
  mutate(
    Passage  = as.character(as.integer(sub("^P", "", Passage))),
    Modality = "rnaseq",
    Genotype = case_when(
      Line == "A13"  ~ "HT",
      Line == "T4GC" ~ "GC",
      Line == "T4M"  ~ "PD",
      Line == "338"  ~ "PD",
      TRUE           ~ NA_character_
    )
  )

gsva <- gsva %>%
  group_by(feature) %>%
  mutate(
    Score_ref = {
      ref <- Score_z[Sample_Type == "HT" & Treatment == "YOUNG"]
      m   <- mean(ref, na.rm = TRUE)
      s   <- sd(ref,   na.rm = TRUE)
      if (is.na(s) || s == 0) NA_real_ else (Score_z - m) / s
    }
  ) %>%
  ungroup()


icc_nesc_formatted <- bind_rows(icc_formatted, gsva) %>%
  dplyr::select(feature, Sample, Score, Line, Passage, Treatment, Sample_Type, Batch,
         Sample_Type_split, Condition, Condition_split, Condition_split_new,
         Score_z, Score_ref, Modality, Genotype)

write_csv(icc_nesc_formatted, "processed_data/datasets/nesc_z_finalfig_formatted.csv")
cat("Saved: nesc_z_finalfig_formatted.csv\n")


cat("\n-- Summary ------------------------------------------------------------------\n")
cat(sprintf("nesc_z_finalfig_unformatted : %d rows x %d cols (wide, all z-scored features)\n",
            nrow(icc_z_wide), ncol(icc_z_wide)))
cat(sprintf("nesc_z_finalfig_formatted   : %d rows x %d cols\n",
            nrow(icc_nesc_formatted), ncol(icc_nesc_formatted)))
cat(sprintf("  ICC rows  : %d  (%d features x 24 samples)\n",
            nrow(icc_formatted), n_distinct(icc_formatted$feature)))
cat(sprintf("  GSVA rows : %d  (%d pathways x 24 samples)\n",
            nrow(gsva), n_distinct(gsva$feature)))
cat(sprintf("  Total unique features : %d\n", n_distinct(icc_nesc_formatted$feature)))
cat("-----------------------------------------------------------------------------\n")
