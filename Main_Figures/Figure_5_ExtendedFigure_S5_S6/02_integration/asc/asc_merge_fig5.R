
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

FIG2 <- "../../../Figure_2"
EXT2 <- "../../../../Extended_Figures/ExtendedFigure_S2"
SRC <- tribble(
  ~feature,                        ~prefix,    ~panel, ~root, ~folder,            ~column,                         ~modality,
  "AreaLamin_over_AreaNuclei",     "Fig2",     "g",    FIG2,  "Panel_C_G_K",   "Lamin_area_per_nuclear_area",   "icc",
  "CC3ByNc_mean",                  "Fig2",     "c",    FIG2,  "Panel_C_G_K",   "CC3ByNc_mean",                  "icc",
  "Ki67ByNc_mean",                 "ExtFig2",  "b",    EXT2,  "Panel_B",       "Ki67ByNc_mean",                 "icc",
  "a53BP1ByNc_mean",               "Fig2",     "i",    FIG2,  "Panel_C_G_K",   "a53BP1ByNc_mean",               "icc",
  "BP21ByNuc_mean",                "Fig2",     "k",    FIG2,  "Panel_C_G_K",   "BP21ByNuc_mean",                "icc",
  "MitoArea_per_nucleus",          "Fig2",     "m",    FIG2,  "Panel_M_N_O",   "MitoArea_per_nucleus",          "icc",
  "TotalLinkCount_per_skel",       "Fig2",     "n",    FIG2,  "Panel_M_N_O",   "TotalLinkCount_per_skel",       "icc",
  "MitoShapeBySurface_mean",       "Fig2",     "o",    FIG2,  "Panel_M_N_O",   "MitoShapeBySurface_mean",       "icc",
  "MitoBodycountByMitocount_mean", "Fig2",     "m",    FIG2,  "Panel_M_N_O",   "MitoBodycountByMitocount_mean", "icc",
  "betaGalAreaTotal_mean",         "Fig2",     "e",    FIG2,  "Panel_E",       "betaGalAreaTotal_mean",         "betagal",
  "NucAreaTotal_norm_mean",        "Fig2",     "e",    FIG2,  "Panel_E",       "NucAreaTotal_norm_mean",        "betagal",
  "Mitophagy_fraction_area",       "Fig2",     "q",    FIG2,  "Panel_Q",       "Mitophagy_fraction_area",       "livecell"
)

for (d in c("processed_data/datasets", "processed_data/results"))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

read_panel <- function(root, folder, prefix, panel) {
  p <- file.path(root, folder, "processed_data", "datasets",
                 paste0(prefix, "_", panel, "_fields.csv"))
  if (!file.exists(p)) stop("Panel table not found (knit the panel script first): ", p)
  read.csv(p, check.names = FALSE, stringsAsFactors = FALSE)
}

well_key <- function(a) {
  if ("folder_id" %in% names(a)) paste(a$folder_id, a$Well) else
  if ("Barcode" %in% names(a))   paste(a$Barcode, a$Well) else
  if ("PlateID" %in% names(a))   paste(a$dataset, a$PlateID, a$Well) else
  if ("Plate_number" %in% names(a)) paste(a$Plate_number, a$Replicate_number) else a$Well
}

geo_mean_pos <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  p <- x[x > 0]
  if (length(p)) exp(mean(log(p))) else 0
}
sample_values <- function(src_row) {
  a <- read_panel(src_row$root, src_row$folder, src_row$prefix, src_row$panel)
  a$value <- a[[src_row$column]]
  a$WellKey <- well_key(a)
  a %>%
    filter(is.finite(value)) %>%
    group_by(Condition, Batch, WellKey) %>%
    summarise(value = mean(value), .groups = "drop") %>%
    group_by(Condition, Batch) %>%
    summarise(Score = geo_mean_pos(value), n_wells = n(), .groups = "drop") %>%
    mutate(feature = src_row$feature, Modality = src_row$modality)
}

add_meta <- function(df) {
  df %>%
    mutate(
      Condition   = as.character(Condition),
      Sample_Type = sub(" .*$", "", Condition),
      Treatment   = sub("^.* ", "", Condition),
      Batch       = recode(as.character(Batch), "B1" = "D1", "B2" = "D2", "B3" = "D3"),
      Line        = if_else(Sample_Type == "HT", "A13", "338"),
      Passage = case_when(
        Treatment == "YOUNG" & Batch == "D1" ~ "3",
        Treatment == "YOUNG" & Batch == "D2" ~ "4",
        Treatment == "YOUNG" & Batch == "D3" ~ "5",
        Treatment == "AGED"  & Batch == "D1" ~ "11",
        Treatment == "AGED"  & Batch == "D2" ~ "12",
        Treatment == "AGED"  & Batch == "D3" ~ "13",
        TRUE ~ NA_character_
      ),
      Sample   = paste(if_else(Line == "338", "C338", Line), Passage,
                       if_else(Treatment == "YOUNG", "Y", "O"), Sample_Type, sep = "_"),
      Genotype = if_else(Line == "A13", "HT", "PD"),
      Sample_Type_split   = Sample_Type,
      Condition_split     = Condition,
      Condition_split_new = Condition
    )
}

long <- bind_rows(lapply(seq_len(nrow(SRC)), function(i) sample_values(SRC[i, ]))) %>%
  add_meta()

counts <- long %>% count(feature, Treatment, Sample_Type)
if (any(counts$n != 3)) {
  warning("Not 3 derivations in every line x age for: ",
          paste(unique(counts$feature[counts$n != 3]), collapse = ", "))
}

log_pos <- function(x) { out <- rep(NA_real_, length(x)); ok <- is.finite(x) & x > 0; out[ok] <- log(x[ok]); out }

long <- long %>%
  group_by(feature) %>%
  mutate(
    .lv       = log_pos(Score),
    Score_z   = as.numeric(scale(.lv)),
    Score_ref = {
      ref <- .lv[Sample_Type == "HT" & Treatment == "YOUNG"]
      s <- sd(ref, na.rm = TRUE)
      if (is.na(s) || s == 0) NA_real_ else (.lv - mean(ref, na.rm = TRUE)) / s
    }
  ) %>%
  dplyr::select(-.lv) %>%
  ungroup()

asc_formatted <- long %>%
  dplyr::select(feature, Sample, Score, Line, Passage, Treatment, Sample_Type, Batch,
                Sample_Type_split, Condition, Condition_split, Condition_split_new,
                Score_z, Score_ref, Modality, Genotype)
write_csv(asc_formatted, "processed_data/datasets/asc_z_finalfig_formatted.csv")

asc_z_wide <- long %>%
  dplyr::select(Line, Treatment, Batch, Sample_Type, Sample_Type_split, Condition,
                Condition_split, Condition_split_new, Sample, Passage, Genotype, feature, Score_z) %>%
  pivot_wider(names_from = feature, values_from = Score_z)
write_csv(asc_z_wide, "processed_data/datasets/asc_z_finalfig_unformatted.csv")

cat(sprintf("asc_z_finalfig_formatted : %d rows (%d readouts x %d samples)\n",
            nrow(asc_formatted), n_distinct(asc_formatted$feature), n_distinct(asc_formatted$Sample)))
