
for (p in c("openxlsx", "officer", "flextable"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Please install the package '", p, "'")

root <- if (file.exists("R/make_supplementary_statistics.R")) "." else ".."
out_dir <- file.path(root, "Supplementary_Tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

files <- list.files(file.path(root, c("Main_Figures", "Extended_Figures")),
                    pattern = "_stats_nested\\.csv$", recursive = TRUE, full.names = TRUE)
files <- files[grepl("processed_data/results", files) &
                 !grepl("Figure_5|_removed|_backup|_superseded", files)]
if (!length(files)) stop("No *_stats_nested.csv found - knit the figure scripts first.")

cell_type <- function(f) {
  if (grepl("Figure_1/|ExtendedFigure_S1/", f)) "NESC" else
  if (grepl("Figure_2/|ExtendedFigure_S2/", f)) "Astrocytes" else
  if (grepl("Figure_3/|ExtendedFigure_S3/", f)) "hMO" else NA_character_
}

EXPERIMENT_FALLBACK <- c(
  "Fig2_e" = "SA-beta-gal plates", "Fig2_m" = "TOM20 staining", "Fig2_n" = "TOM20 staining",
  "Fig2_o" = "TOM20 staining", "Fig2_q" = "mitophagy sensor",
  "ExtFig2_a" = "SA-beta-gal plates", "ExtFig2_c" = "TOM20 staining",
  "Fig3_c" = "merged stainings (morphology)", "Fig3_d" = "merged stainings (morphology)",
  "Fig3_e" = "merged stainings (morphology)", "Fig3_f" = "merged stainings (morphology)",
  "Fig3_i" = "gH2AX staining", "Fig3_k" = "53BP1 staining",
  "ExtFig1_d" = "FOXA2/SOX2/Lamin B1 staining", "ExtFig1_f" = "TOM20 staining",
  "ExtFig1_g" = "TOM20 staining")

tabs <- lapply(files, function(f) {
  x <- utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  x$cell_type <- cell_type(f)
  x$panel_letter <- sub("_.*$", "", x$panel)
  key <- paste0(x$figure[1], "_", x$panel_letter[1])
  if (!"experiment" %in% names(x) || all(is.na(x$experiment) | x$experiment == "")) {
    fam <- if ("correction_family_global" %in% names(x))
      sub("^.* of the (.*) dataset.*$", "\\1", x$correction_family_global[!is.na(x$correction_family_global)][1]) else NA
    x$experiment <- if (!is.na(fam) && length(fam)) fam else
                    if (key %in% names(EXPERIMENT_FALLBACK)) EXPERIMENT_FALLBACK[[key]] else key
  }
  keep <- c("figure", "panel_letter", "parameter", "comparison", "line", "n_young", "n_aged",
            "scale", "estimate", "conf.low", "conf.high", "df", "t", "p_raw", "p_BH_across_lines",
            "model", "random_effects", "n_zero_excluded", "unit", "role", "experiment", "cell_type")
  for (k in setdiff(keep, names(x))) x[[k]] <- NA
  x[, keep]
})
all <- do.call(rbind, tabs)

READOUT <- c(
  SOX2_area_per_nuclear_area = "SOX2+ area / nuclear area",
  FOXA2_area_per_nuclear_area = "FOXA2+ area / nuclear area",
  KI67_n_positive_cells_per_nucleus = "Ki-67+ cells per nucleus",
  CC3_n_positive_cells_per_nucleus = "Cleaved caspase-3+ cells per nucleus",
  H2AX_foci_per_nucleus = "gH2AX foci per nucleus",
  X53BP1_foci_per_nucleus = "53BP1 foci per nucleus",
  LAMINB1_area_per_nuclear_area = "Lamin B1+ volume / nuclear area",
  TOM20_area_px_per_nucleus_area_px = "TOM20+ area / nuclear area",
  Link_per_SkelPixel = "Mitochondrial links / skeleton pixel",
  CC3ByNc_mean = "Cleaved caspase-3 area / nuclear area",
  betaGalAreaTotal_mean = "SA-beta-gal area",
  NucAreaTotal_norm_mean = "Nuclear area",
  Lamin_area_per_nuclear_area = "Lamin B1 area / nuclear area",
  Ki67ByNc_mean = "Ki-67 area / nuclear area",
  a53BP1ByNc_mean = "53BP1 area / nuclear area",
  BP21ByNuc_mean = "p21 area / nuclear area",
  MitoArea_per_nucleus = "Mitochondrial area per nucleus",
  TotalLinkCount_per_skel = "Mitochondrial links / skeleton",
  MitoShapeBySurface_mean = "Mitochondrial surface-to-volume index",
  MitoBodycountByMitocount_mean = "Mitochondrial bodies / mitochondria",
  Mitophagy_fraction_area = "Mitophagy fraction (area)",
  NucMask = "Nuclear area",
  TH_area_per_nuclear_area = "TH area / nuclear area",
  GFAP_area_per_nuclear_area = "GFAP area / nuclear area",
  LinksGFAP_over_SkelGFAP = "GFAP links / GFAP skeleton",
  H2AX_Mask_in_GFAPNuc_over_GFAPMask = "gH2AX in GFAP+ nuclei / GFAP area",
  v53BP1_Mask_in_GFAPNuc_over_GFAPMask = "53BP1 in GFAP+ nuclei / GFAP area",
  NucPicnotic_over_NucArea = "Pyknotic area / nuclear area",
  LinksTH_over_SkelTH = "TH links / TH skeleton",
  THFragmentation = "TH network fragmentation",
  H2AX_Mask_in_THNuc_over_THMask = "gH2AX in TH+ nuclei / TH area",
  v53BP1_Mask_in_THNuc_over_THMask = "53BP1 in TH+ nuclei / TH area",
  LAMB1 = "LMNB1 mRNA", TH = "TH mRNA", HMGB1 = "HMGB1 mRNA", TP53BP1 = "TP53BP1 mRNA")
LINE <- c("HT" = "HT", "T4 GC" = "PD1 GC", "T4 MUT" = "PD1", "PD" = "PD2", "ALL" = "all lines")
FIG <- c(Fig1 = "Fig. 1", Fig2 = "Fig. 2", Fig3 = "Fig. 3",
         ExtFig1 = "Ext. Fig. 1", ExtFig2 = "Ext. Fig. 2", ExtFig3 = "Ext. Fig. 3")
FIG_ORDER <- names(FIG)

all$readout  <- ifelse(all$parameter %in% names(READOUT), READOUT[all$parameter], all$parameter)
all$line_lab <- ifelse(all$line %in% names(LINE), LINE[all$line], all$line)
all$fig_lab  <- ifelse(all$figure %in% names(FIG), FIG[all$figure], all$figure)
all$what <- ifelse(grepl("GLOBAL aging effect$", all$comparison), "Overall aging effect",
            ifelse(grepl("^per line", all$comparison), "Aged vs young",
            ifelse(grepl("^Line x Age", all$comparison), "Line x Age interaction",
            ifelse(grepl("^Generation effect", all$comparison), "Generation effect", all$comparison))))
all$effect_type <- ifelse(grepl("odds ratio", all$scale), "odds ratio (aged/young)", "ratio (aged/young)")

fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, formatC(p, format = "e", digits = 1),
                                                 formatC(p, format = "f", digits = 3)))
fmt_r <- function(x) ifelse(is.na(x), "", formatC(x, format = "f", digits = 2))
all$effect_ci <- ifelse(is.na(all$estimate), "",
                        paste0(fmt_r(all$estimate), " [", fmt_r(all$conf.low), ", ", fmt_r(all$conf.high), "]"))
is_glmm <- grepl("^glmer", all$model)
all$statistic <- ifelse(is.na(all$t), "",
  ifelse(all$what %in% c("Line x Age interaction", "Generation effect"),
         ifelse(is_glmm, sprintf("chi2(%s) = %.2f", round(all$df), all$t), sprintf("F = %.2f", all$t)),
         ifelse(!is.finite(all$df), sprintf("z = %.2f", all$t), sprintf("t(%.0f) = %.2f", all$df, all$t))))
short_n <- function(s) {
  vapply(s, function(x) {
    if (is.na(x) || x == "") return("")
    x <- sub(",.*$", "", x); p <- trimws(strsplit(x, "/", fixed = TRUE)[[1]])
    p <- p[!grepl("nuclei$", p)]
    if (length(p) <= 1) return(p[1])
    paste0(p[length(p)], " (", paste(rev(p[-length(p)]), collapse = ", "), ")")
  }, character(1), USE.NAMES = FALSE)
}
all$n_young_s <- short_n(all$n_young); all$n_aged_s <- short_n(all$n_aged)

all$p_BH_experiment <- NA_real_
g <- all$role == "primary" & all$what == "Overall aging effect"
key <- paste(all$cell_type, all$experiment)
for (k in unique(key[g])) { i <- which(g & key == k); all$p_BH_experiment[i] <- p.adjust(all$p_raw[i], "BH") }

ord <- order(match(all$figure, FIG_ORDER), all$panel_letter,
             match(all$what, c("Overall aging effect", "Aged vs young", "Line x Age interaction", "Generation effect")),
             match(all$line_lab, c("all lines", "HT", "PD1 GC", "PD1", "PD2")))
all <- all[ord, ]
prim <- all[all$role %in% c("primary", "secondary"), ]
sens <- all[all$role == "sensitivity", ]

results <- data.frame(
  Figure = prim$fig_lab, Panel = prim$panel_letter, `Cell type` = prim$cell_type,
  Readout = prim$readout, Comparison = prim$what, Line = prim$line_lab,
  `n young` = prim$n_young_s, `n aged` = prim$n_aged_s,
  Effect = prim$effect_type, `Estimate [95% CI]` = prim$effect_ci, Statistic = prim$statistic,
  `P` = fmt_p(prim$p_raw), `P BH (lines)` = fmt_p(prim$p_BH_across_lines),
  `P BH (experiment)` = fmt_p(prim$p_BH_experiment),
  `Zero values excluded` = ifelse(is.na(prim$n_zero_excluded) | prim$n_zero_excluded == 0, "", prim$n_zero_excluded),
  Experiment = prim$experiment, check.names = FALSE)

sensitivity <- data.frame(
  Figure = sens$fig_lab, Panel = sens$panel_letter, Readout = sens$readout,
  Model = sens$model, Comparison = sub("^SENSITIVITY[^:]*: ", "", sens$comparison), Line = sens$line_lab,
  `Estimate [95% CI]` = sens$effect_ci, Statistic = sens$statistic, P = fmt_p(sens$p_raw),
  check.names = FALSE)

OBS <- list(NESC = "imaged areas (fields), in wells, in passages",
            Astrocytes = "wells (mean of the imaged fields of each well)",
            hMO = "sections, in organoid batches")
REP <- list(NESC = "passage (3 per line and age); wells = technical replicates (random effect)",
            Astrocytes = "derivation (3 per line and age); wells = split from one derivation (random effect)",
            hMO = "organoid batch (3 per line and age)")
qpcr_obs <- "RNA samples (one per line, age and differentiation round)"
qpcr_rep <- "RNA sample; differentiation round = block shared by all lines (random effect)"
pp <- prim[prim$role == "primary" & prim$what == "Overall aging effect", ]
pp <- pp[order(match(pp$cell_type, c("NESC", "Astrocytes", "hMO")), match(pp$figure, FIG_ORDER), pp$panel_letter), ]
mkey <- paste(pp$cell_type, pp$experiment, pp$model)
models <- do.call(rbind, lapply(unique(mkey), function(k) {
  s <- pp[mkey == k, ]
  is_q <- grepl("RNA", s$unit[1])
  data.frame(`Cell type` = s$cell_type[1], Experiment = s$experiment[1],
             Panels = paste(unique(paste0(s$fig_lab, s$panel_letter)), collapse = ", "),
             Observations = if (is_q) qpcr_obs else OBS[[s$cell_type[1]]],
             `Replicate unit (n of the aging test)` = if (is_q) qpcr_rep else REP[[s$cell_type[1]]],
             `Statistical unit` = s$unit[1],
             `n (young / aged)` = paste0(s$n_young_s[1], " / ", s$n_aged_s[1]),
             Model = s$model[1],
             `Random effects` = ifelse(is.na(s$random_effects[1]), "none", s$random_effects[1]),
             check.names = FALSE)
}))

change_txt <- function(r, odds = FALSE) {
  if (is.na(r)) return("")
  if (odds) return(if (r >= 1) sprintf("%+.0f%% odds", 100 * (r - 1)) else sprintf("%+.0f%% odds", -100 * (1 - r)))
  if (abs(r - 1) < 0.005) return("no change")
  if (r >= 2) sprintf("%.1f-fold increase", r) else
  if (r >= 1) sprintf("%+.0f%%", 100 * (r - 1)) else sprintf("%+.0f%%", -100 * (1 - r))
}
p_txt <- function(p) ifelse(p < 0.001, "P < 0.001", sprintf("P = %.3f", p))
sentences <- do.call(rbind, lapply(split(prim, paste(prim$figure, prim$panel_letter, sep = "|")), function(s) {
  odds <- grepl("odds", s$scale[1])
  o <- s[s$what == "Overall aging effect" & s$role == "primary", ][1, ]
  L <- s[s$what == "Aged vs young" & s$role == "primary", ]
  ia <- s[s$what == "Line x Age interaction", ][1, ]
  sig <- L[L$p_raw < 0.05, ]; ns <- L[L$p_raw >= 0.05, ]
  up <- sig$line_lab[sig$estimate > 1]; dn <- sig$line_lab[sig$estimate < 1]
  part_lines <- c(
    if (length(up)) paste0("increased in ", paste(sprintf("%s (%s, %s)", up, sapply(sig$estimate[sig$estimate > 1], change_txt, odds = odds),
                                                         p_txt(sig$p_raw[sig$estimate > 1])), collapse = ", ")),
    if (length(dn)) paste0("decreased in ", paste(sprintf("%s (%s, %s)", dn, sapply(sig$estimate[sig$estimate < 1], change_txt, odds = odds),
                                                         p_txt(sig$p_raw[sig$estimate < 1])), collapse = ", ")),
    if (nrow(ns)) paste0("not significantly changed in ", paste(ns$line_lab, collapse = ", ")))
  same_sign <- all(L$estimate > 1) || all(L$estimate < 1)
  pattern <- if (length(up) && length(dn)) "OPPOSITE significant changes between lines - describe per line, not as an overall effect" else
             if (!length(up) && !length(dn)) (if (same_sign) "no line significant; all lines trend the same way" else "no line significant; lines trend in different directions") else
             if (nrow(ns) == 0) "significant and consistent in all lines" else
             if (same_sign) "same direction in all lines, significant in a subset" else
             "significant in a subset; the other lines trend the opposite way (not significant)"
  txt <- sprintf("%s (%s%s): overall aging effect %s (%s %s [95%% CI %s-%s], %s); %s; Line x Age %s.",
                 o$readout, o$fig_lab, o$panel_letter, change_txt(o$estimate, odds),
                 ifelse(odds, "OR", "ratio"), fmt_r(o$estimate), fmt_r(o$conf.low), fmt_r(o$conf.high), p_txt(o$p_raw),
                 paste(part_lines, collapse = "; "),
                 ifelse(is.na(ia$p_raw), "not tested", p_txt(ia$p_raw)))
  data.frame(Figure = o$fig_lab, Panel = o$panel_letter, Readout = o$readout,
             `Overall P` = fmt_p(o$p_raw), `Line x Age P` = fmt_p(ia$p_raw), Pattern = pattern,
             `Draft sentence` = txt, check.names = FALSE)
}))
sentences <- sentences[order(match(names(FIG)[match(sentences$Figure, FIG)], FIG_ORDER), sentences$Panel), ]

rd <- function(path, ...) {
  f <- file.path(root, path)
  if (!file.exists(f)) { message("Not found (knit the script first): ", path); return(NULL) }
  if (grepl("\\.txt$", f)) utils::read.delim(f, check.names = FALSE, stringsAsFactors = FALSE, ...)
  else utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE, ...)
}
LINE_OMICS <- c(HT = "HT", "T4 GC" = "PD1 GC", T4_GC = "PD1 GC", T4GC = "PD1 GC", "T4 MUT" = "PD1",
                T4_MUT = "PD1", T4MUT = "PD1", T4M = "PD1", PD = "PD2", C338 = "PD2", A13 = "HT")
f3 <- function(x) ifelse(is.na(x), "", formatC(x, format = "f", digits = 2))
fp <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, formatC(p, format = "e", digits = 1),
                                             formatC(p, format = "f", digits = 3)))
RNA_DIR <- "Main_Figures/Figure_1/Panel_C_F_G_K_L/processed_data/results"
LIP_DIR <- "Main_Figures/Figure_4/Panel_A_B_C_D/processed_data/results"

de <- rd(file.path(RNA_DIR, "DE_AGED_vs_YOUNG.csv"))
MARKERS <- list("Fig. 1c" = c("SOX1", "SOX2", "NES", "HES5", "HES1", "MSI1", "PAX6",
                              "OTX2", "EN1", "EN2", "WNT1", "WNT5A", "FGF8",
                              "FOXA2", "FOXA1", "SHH", "LMX1A", "LMX1B", "CORIN"),
                "Fig. 1g" = "TERT", "Fig. 1k" = "GLB1", "Fig. 1l" = "LMNB1")
rna_genes <- NULL
if (!is.null(de)) {
  rna_genes <- do.call(rbind, lapply(names(MARKERS), function(fg) {
    g <- MARKERS[[fg]]
    x <- de[match(g, de$gene_name), ]
    data.frame(Figure = fg, Gene = g,
               `log2 FC (aged/young)` = f3(x$log2FoldChange),
               `95% CI` = ifelse(is.na(x$lfcSE), "not tested (filtered)",
                                 paste0("[", f3(x$log2FoldChange - 1.96 * x$lfcSE), ", ",
                                        f3(x$log2FoldChange + 1.96 * x$lfcSE), "]")),
               P = fp(x$pvalue), `P adj (genome-wide BH)` = fp(x$padj), check.names = FALSE)
  }))
}
gsea <- rd(file.path(RNA_DIR, "GSEA_GO_BP_AGED_vs_YOUNG.csv"))
TERMS_1F <- c("RNA localization to Cajal body", "telomerase RNA localization to Cajal body",
              "telomerase RNA localization",
              "transforming growth factor beta receptor superfamily signaling pathway",
              "negative regulation of cell cycle process",
              "cell cycle checkpoint signaling", "mitotic cell cycle checkpoint signaling",
              "negative regulation of metaphase/anaphase transition of cell cycle",
              "negative regulation of chromosome separation")
rna_gsea <- NULL
if (!is.null(gsea)) {
  x <- gsea[match(TERMS_1F, gsea$Description), ]
  rna_gsea <- data.frame(Figure = "Fig. 1f", `GO-BP term` = TERMS_1F, ID = ifelse(is.na(x$ID), "", x$ID),
                         `Set size` = ifelse(is.na(x$setSize), "", x$setSize), NES = f3(x$NES),
                         P = fp(x$pvalue),
                         `P adj (BH)` = ifelse(is.na(x$p.adjust), "not in the GSEA result table", fp(x$p.adjust)),
                         check.names = FALSE)
}
tel <- rd(file.path(RNA_DIR, "TelomeraseScores.txt")); rna_tel <- NULL
if (!is.null(tel)) {
  tel$line <- unname(LINE_OMICS[sub("_.*", "", tel$sample)])
  tel$age  <- factor(ifelse(grepl("_O_", tel$sample), "Aged", "Young"), c("Young", "Aged"))
  ft <- stats::lm(NormEXTENDScores ~ line + age, data = tel)
  ci <- stats::confint(ft)["ageAged", ]
  rna_tel <- data.frame(Figure = "Fig. 1g (right)", Readout = "Telomerase activity score (EXTEND, 0-1)",
                        `Difference aged - young` = f3(coef(ft)[["ageAged"]]),
                        `95% CI` = paste0("[", f3(ci[1]), ", ", f3(ci[2]), "]"),
                        P = fp(summary(ft)$coefficients["ageAged", "Pr(>|t|)"]),
                        n = paste0(sum(tel$age == "Young"), "/", sum(tel$age == "Aged"), " samples"),
                        Model = "lm(score ~ line + age)", check.names = FALSE)
}
pw <- rd("Extended_Figures/ExtendedFigure_S1/Panel_B/processed_data/results/limma_pathway_aging.csv")
rna_pw <- NULL
if (!is.null(pw)) {
  pw$line <- unname(LINE_OMICS[pw$contrast])
  cellv <- function(r) if (!nrow(r)) "" else sprintf("%s\nP %s; adj %s", formatC(r$logFC, format = "f", digits = 3),
                                                   fp(r$P.Value), fp(r$adj.P.Val))
  rna_pw <- do.call(rbind, lapply(unique(pw$Pathway), function(k) {
    s <- pw[pw$Pathway == k, ]
    data.frame(Figure = "Ext. Fig. 1b", Pathway = k, HT = cellv(s[s$line == "HT", ]),
               `PD1 GC` = cellv(s[s$line == "PD1 GC", ]), PD1 = cellv(s[s$line == "PD1", ]),
               PD2 = cellv(s[s$line == "PD2", ]), check.names = FALSE)
  }))
}

sub <- rd(file.path(LIP_DIR, "limma_subclass_4pairwise.csv")); lip_sub <- NULL
if (!is.null(sub)) {
  sub$line <- unname(LINE_OMICS[sub(" AGED - .*", "", sub$contrast)])
  cells <- function(r) if (!nrow(r)) "" else sprintf("%s\nFDR %s", formatC(r$logFC, format = "f", digits = 2), fp(r$adj.P.Val))
  lip_sub <- do.call(rbind, lapply(sort(unique(sub$Subclass)), function(k) {
    s <- sub[sub$Subclass == k, ]
    data.frame(Figure = "Fig. 4a", Subclass = k, HT = cells(s[s$line == "HT", ]),
               `PD1 GC` = cells(s[s$line == "PD1 GC", ]), PD1 = cells(s[s$line == "PD1", ]),
               PD2 = cells(s[s$line == "PD2", ]), check.names = FALSE)
  }))
}
mods <- rd(file.path(LIP_DIR, "Fig4_b_module_models.csv"))
if (is.null(mods)) {
  mods <- rd("Extended_Figures/ExtendedFigure_S4/processed_data/results/module_LM.csv")
  if (!is.null(mods)) { message("Fig. 4b statistics taken from Extended Figure 4 module_LM.csv")
    names(mods) <- sub("_FDR$", "_p_adj", names(mods)) }
}
lip_mod <- if (is.null(mods)) NULL else
  data.frame(Figure = "Fig. 4b", Module = mods$Module, `Aging beta (aged - young, mean over lines)` = f3(mods$Aging_beta),
             `Aging P` = fp(mods$Aging_p), `Aging P adj (BH)` = fp(mods$Aging_p_adj),
             `Line x Age P` = fp(mods$Interaction_p), `Line x Age P adj (BH)` = fp(mods$Interaction_p_adj),
             check.names = FALSE)
kme <- rd(file.path(LIP_DIR, "module_top10_kME.csv"))
lip_kme <- if (is.null(kme)) NULL else
  data.frame(Figure = "Fig. 4c, d", Module = kme$module, Lipid = kme$lipid, kME = f3(kme$kME),
             `log2 FC (aged/young)` = f3(kme$log2FC), P = fp(kme$FC_p_raw), `P adj (BH, all lipids)` = fp(kme$FC_p_adj),
             check.names = FALSE)
lip_species <- rd(file.path(LIP_DIR, "limma_lipid_AGEDvsYOUNG.csv"))
ext4c <- rd("Extended_Figures/ExtendedFigure_S4/processed_data/results/ExtFig4_c_module_expression_stats.csv")
ext4c_g <- rd("Extended_Figures/ExtendedFigure_S4/processed_data/results/ExtFig4_c_module_expression_global.csv")

omics_models <- data.frame(
  `Cell type` = c("NESC", "NESC", "NESC", "NESC", "hMO", "hMO", "hMO"),
  Experiment = c("RNA-seq", "RNA-seq (GSEA)", "RNA-seq (telomerase score)", "RNA-seq (pathway scores)",
                 "Lipidomics (species, subclasses)", "Lipidomics (WGCNA modules)", "Lipidomics (module expression)"),
  Panels = c("Fig. 1c, 1g left, 1k, 1l", "Fig. 1f", "Fig. 1g right", "Ext. Fig. 1b", "Fig. 4a, 4c", "Fig. 4b", "Ext. Fig. 4c"),
  Observations = c("RNA samples, one per line, age and passage (24)", "genes ranked by the DESeq2 Wald statistic",
                   "RNA samples (24)", "ssGSEA scores of the RNA samples (24)",
                   "lipid samples, one pool per line, age and batch (24)", "module eigengenes of the 24 samples",
                   "mean log2 abundance of each module's lipids per sample (24)"),
  `Replicate unit (n of the aging test)` = c(rep("passage (3 per line and age)", 4), rep("organoid batch (3 per line and age)", 3)),
  Model = c("DESeq2, ~ line + age; Wald test of age; BH across all genes",
            "GSEA (clusterProfiler) on GO-BP; BH across terms",
            "lm(score ~ line + age)",
            "limma, aged vs young within each line; BH across pathways",
            "limma; species: ~ line + age (BH across lipids); subclass totals (log2(x + 1)): aged vs young within each line (BH across subclasses)",
            "lm(eigengene ~ Line x Age), sum-to-zero contrasts for Line; BH across modules (grey module excluded)",
            "limma per line (BH across modules) and lm(mean ~ Line x Age) (BH across modules)"),
  check.names = FALSE)

wb <- openxlsx::createWorkbook()
hs <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#DDE5EE", wrapText = TRUE, valign = "top")
for (nm in c("Models", "Results", "Sensitivity", "Text")) {
  d <- switch(nm, Models = models, Results = results, Sensitivity = sensitivity, Text = sentences)
  openxlsx::addWorksheet(wb, nm)
  openxlsx::writeData(wb, nm, d, headerStyle = hs)
  openxlsx::freezePane(wb, nm, firstRow = TRUE)
  openxlsx::setColWidths(wb, nm, cols = seq_along(d), widths = "auto")
}
if (nrow(results)) {
  sigrow <- which(suppressWarnings(as.numeric(prim$p_raw)) < 0.05) + 1
  openxlsx::addStyle(wb, "Results", openxlsx::createStyle(fontColour = "#1F4E79", textDecoration = "bold"),
                     rows = sigrow, cols = which(names(results) == "P"), gridExpand = TRUE)
}
openxlsx::setColWidths(wb, "Text", cols = 7, widths = 120)
openxlsx::writeData(wb, "Models", omics_models[, intersect(names(omics_models), names(models))],
                    startRow = nrow(models) + 3, headerStyle = hs)
omics_sheets <- list(`RNAseq panels` = rna_genes, `RNAseq Fig1f GSEA` = rna_gsea, `RNAseq telomerase` = rna_tel,
                     `RNAseq ExtFig1b pathways` = if (!is.null(pw)) pw[, setdiff(names(pw), "line")],
                     `RNAseq DE all genes` = de, `RNAseq GSEA all terms` = gsea,
                     `Lipid Fig4a subclasses` = if (!is.null(sub)) sub[, setdiff(names(sub), "line")],
                     `Lipid Fig4b modules` = lip_mod, `Lipid Fig4c top kME` = lip_kme,
                     `Lipid all species` = lip_species, `Lipid ExtFig4c modules` = ext4c,
                     `Lipid ExtFig4c overall` = ext4c_g)
for (nm in names(omics_sheets)) {
  d <- omics_sheets[[nm]]; if (is.null(d) || !nrow(d)) next
  openxlsx::addWorksheet(wb, nm)
  openxlsx::writeData(wb, nm, d, headerStyle = hs)
  openxlsx::freezePane(wb, nm, firstRow = TRUE)
  openxlsx::setColWidths(wb, nm, cols = seq_along(d), widths = "auto")
}
openxlsx::saveWorkbook(wb, file.path(out_dir, "Supplementary_statistics.xlsx"), overwrite = TRUE)

library(officer); library(flextable)
set_flextable_defaults(font.family = "Arial", font.size = 7, padding = 1.5)

methods_txt <- c(
  "Each readout was analysed with a model that respects the experimental hierarchy, so that the replicate unit of the test is the independently derived culture and not the individual image. Values were log-transformed and effects are reported as the ratio aged/young (ratio of geometric means) with its 95% confidence interval.",
  "NESC: linear mixed model log(value) ~ Line x Age on the imaged areas, with random intercepts for passage and for well within passage; the passage (3 per line and age) is the replicate unit of the aging comparison, wells being technical replicates of one culture. Astrocytes: linear mixed model log(well mean) ~ Line x Age + (1 | Line:Age:Derivation), the imaged fields being averaged into one value per well and the wells being nested within the derivation from which they were split; the derivation (3 per line and age, young and aged derivations produced at separate times and entered as separate levels) is the replicate unit of the aging comparison. A model treating wells as independent units, and a field-level nested model with the differentiation round and the well as random effects, are reported as sensitivity analyses. Midbrain organoids (hMO), imaging: linear mixed model log(section value) ~ Line x Age with a random intercept for each organoid batch (Line:Age:Batch). qPCR: linear mixed model on the log relative expression (2^-ddCt) with the differentiation round (batch block shared by the lines) as random intercept; for TP53BP1, measured in two organoid generations, generation was added as a fixed effect.",
  "From each model three planned comparisons were derived: the overall aging effect (aged vs young, averaged over lines), the aged-vs-young contrast within each line (estimated marginal means, emmeans) and the Line x Age interaction, which tests whether the aging effect differs between lines (F test). Figure panels show the uncorrected P values of these comparisons. Benjamini-Hochberg-adjusted P values are given in the accompanying Excel file, (i) across the lines of each panel and (ii) for the overall aging effect, across the readouts of the same experiment (one staining or one qPCR run), including readouts shown in the extended figures; the Excel file also lists the sensitivity models.",
  "RNA-seq (NESC, 24 samples: three passages per line and age): differential expression with DESeq2 using the design ~ line + age, one Wald test of age, Benjamini-Hochberg correction across all genes; effects are log2 fold changes (aged/young) with 95% confidence intervals (log2 FC +/- 1.96 standard errors). GO-BP enrichment by GSEA on genes ranked by the Wald statistic (BH across terms). Telomerase activity (EXTEND score): linear model score ~ line + age. Pathway activity scores (ssGSEA, Ext. Fig. 1b): limma, aged vs young within each line, BH across pathways.",
  "Lipidomics (hMO, 24 samples: three organoid batches per line and age, each a pool of organoids): lipid species, limma ~ line + age with BH across lipids; subclass totals (log2(x + 1)), limma aged vs young within each line with BH across subclasses; WGCNA module eigengenes, linear model eigengene ~ Line x Age with sum-to-zero contrasts for line (the age coefficient is the aged - young difference averaged over lines), BH across modules, the grey (unassigned) module excluded.",
  "Analyses were performed in R (lme4, lmerTest, emmeans, DESeq2, clusterProfiler, limma, WGCNA). Lines: HT, healthy control; PD1 GC, gene-corrected isogenic control of PD1; PD1 and PD2, LRRK2-G2019S lines (astrocytes: HT and PD2).")

cell_fmt <- function(r) if (is.null(r) || !nrow(r) || is.na(r$estimate[1])) "" else
  sprintf("%s [%s, %s]\nP %s", fmt_r(r$estimate[1]), fmt_r(r$conf.low[1]), fmt_r(r$conf.high[1]),
          ifelse(r$p_raw[1] < 0.001, "< 0.001", paste("=", formatC(r$p_raw[1], format = "f", digits = 3))))
wide <- do.call(rbind, lapply(split(prim, paste(prim$figure, prim$panel_letter, sep = "|")), function(s) {
  s <- s[s$role %in% c("primary", "secondary"), ]
  o  <- s[s$what == "Overall aging effect", ]
  ia <- s[s$what == "Line x Age interaction", ]
  ln <- function(L) cell_fmt(s[s$what == "Aged vs young" & s$line_lab == L, ])
  data.frame(Figure = s$fig_lab[1], Panel = s$panel_letter[1], `Cell type` = s$cell_type[1],
             Readout = s$readout[1], n = paste0(o$n_young_s[1], " / ", o$n_aged_s[1]),
             `Overall aging` = cell_fmt(o), HT = ln("HT"), `PD1 GC` = ln("PD1 GC"), PD1 = ln("PD1"),
             PD2 = ln("PD2"),
             `Line x Age P` = ifelse(nrow(ia), ifelse(ia$p_raw[1] < 0.001, "< 0.001",
                                                      formatC(ia$p_raw[1], format = "f", digits = 3)), ""),
             fig_order = match(s$figure[1], FIG_ORDER), check.names = FALSE)
}))
wide <- wide[order(wide$fig_order, wide$Panel), ]; wide$fig_order <- NULL

bold_cells <- function(ft, d) {
  for (j in c("Overall aging", "HT", "PD1 GC", "PD1", "PD2")) {
    i <- which(grepl("P < 0.001|P = 0\\.0[0-4]", d[[j]]))
    if (length(i)) ft <- bold(ft, i = i, j = j)
  }
  i <- which(d[["Line x Age P"]] == "< 0.001" | suppressWarnings(as.numeric(d[["Line x Age P"]])) < 0.05)
  if (length(i)) ft <- bold(ft, i = i, j = "Line x Age P")
  ft
}
ft_res <- flextable(wide) |> theme_booktabs() |> bold(part = "header") |>
  fontsize(size = 6.5, part = "all") |> merge_v(j = c("Figure")) |> valign(valign = "top", part = "body") |>
  align(j = c("Overall aging", "HT", "PD1 GC", "PD1", "PD2", "Line x Age P"), align = "center", part = "all") |>
  bold_cells(wide) |>
  width(j = "Figure", width = 0.55) |> width(j = "Panel", width = 0.35) |> width(j = "Cell type", width = 0.6) |>
  width(j = "Readout", width = 1.45) |> width(j = "n", width = 1.25) |>
  width(j = c("Overall aging", "HT", "PD1 GC", "PD1", "PD2"), width = 0.95) |> width(j = "Line x Age P", width = 0.6)

mod_doc <- rbind(models[, c("Cell type", "Experiment", "Panels", "Observations", "Replicate unit (n of the aging test)", "Model")],
                 omics_models)
ft_models <- flextable(mod_doc) |> theme_booktabs() |> bold(part = "header") |> fontsize(size = 6.5, part = "all") |>
  merge_v(j = "Cell type") |> valign(valign = "top", part = "body") |>
  width(j = "Cell type", width = 0.65) |> width(j = "Experiment", width = 1.3) |> width(j = "Panels", width = 1.5) |>
  width(j = "Observations", width = 1.5) |> width(j = "Replicate unit (n of the aging test)", width = 1.7) |>
  width(j = "Model", width = 3.1)

landscape <- prop_section(page_size = page_size(orient = "landscape"),
                          page_margins = page_mar(top = 0.6, bottom = 0.6, left = 0.6, right = 0.6))
title_p <- function(doc, txt, size = 11) body_add_fpar(doc, fpar(ftext(txt, fp_text(bold = TRUE, font.size = size, font.family = "Arial"))))
text_p  <- function(doc, txt, size = 8.5) body_add_fpar(doc, fpar(ftext(txt, fp_text(font.size = size, font.family = "Arial")),
                                                                 fp_p = fp_par(padding.bottom = 4)))
doc <- read_docx() |> title_p("Supplementary Information: statistical analysis of the imaging, qPCR, RNA-seq and lipidomics data", 12)
doc <- title_p(doc, "Statistical analysis", 10)
for (m in methods_txt) doc <- text_p(doc, m)
doc <- doc |>
  title_p("Supplementary Table S1. Statistical model of each experiment", 10) |>
  body_add_flextable(ft_models) |>
  text_p("Observations: the values entering the model. Replicate unit: the level at which young and aged differ, which sets the n (and degrees of freedom) of the aging test. NESC wells of one passage were plated from the same culture and are modelled as technical replicates; astrocyte wells were split from one derivation a few days before staining and are modelled as nested within it, the derivation being the replicate unit, with the imaged fields of a well averaged into the well value; a model treating wells as independent units and a field-level model with random effects for the differentiation round and the well are given as sensitivity analyses.", 7.5) |>
  title_p("Supplementary Table S2. Aging effects per panel", 10) |>
  body_add_flextable(ft_res) |>
  text_p(paste("Each cell gives the ratio aged/young [95% confidence interval] and the uncorrected P value.",
               "Overall aging: aged vs young averaged over the lines; HT to PD2: aged vs young within each line; Line x Age P: test of whether the lines age differently.",
               "Bold: P < 0.05. n: statistical units young / aged for the overall comparison. Benjamini-Hochberg-adjusted P values, test statistics and sensitivity models are in Supplementary Data (Excel)."), 7.5) |>
  body_end_block_section(block_section(landscape))

ft_small <- function(d, widths = NULL) {
  ft <- flextable(d) |> theme_booktabs() |> bold(part = "header") |> fontsize(size = 6.5, part = "all") |>
    valign(valign = "top", part = "body")
  if (!is.null(widths)) for (j in names(widths)) ft <- width(ft, j = j, width = widths[[j]])
  ft
}
note <- function(doc, txt) text_p(doc, txt, 7.5)
if (!is.null(rna_genes) || !is.null(rna_gsea) || !is.null(rna_tel) || !is.null(rna_pw)) {
  doc <- title_p(doc, "Supplementary Table S3. RNA-seq (NESC): statistics of the genes, terms and scores shown in the figures", 10)
  if (!is.null(rna_genes)) doc <- doc |> body_add_flextable(ft_small(rna_genes, c(Figure = 0.7, Gene = 0.8, `95% CI` = 1.4))) |>
    note("DESeq2, design ~ line + age (24 samples); log2 fold change aged/young with 95% CI (+/- 1.96 SE); P adjusted across all tested genes (Benjamini-Hochberg). Fig. 1c shows VST counts of these markers; no test is displayed on the panel.")
  if (!is.null(rna_gsea)) doc <- doc |> body_add_flextable(ft_small(rna_gsea, c(Figure = 0.6, `GO-BP term` = 3.2))) |>
    note("GSEA on genes ranked by the DESeq2 Wald statistic of age. NES > 0: enriched among genes higher in aged NESCs.")
  if (!is.null(rna_tel)) doc <- doc |> body_add_flextable(ft_small(rna_tel)) |> note("Linear model on the normalised EXTEND score with line as covariate.")
  if (!is.null(rna_pw)) doc <- doc |> body_add_flextable(ft_small(rna_pw, c(Pathway = 2.2, HT = 1.3, `PD1 GC` = 1.3, PD1 = 1.3, PD2 = 1.3))) |>
    note("ssGSEA pathway scores; limma, aged vs young within each line: difference in score, P and BH-adjusted P (across pathways, per line).")
}
if (!is.null(lip_mod) || !is.null(lip_kme) || !is.null(lip_sub)) {
  doc <- title_p(doc, "Supplementary Table S4. Lipidomics (hMO): statistics of the modules, lipids and subclasses shown in the figures", 10)
  if (!is.null(lip_mod)) doc <- doc |> body_add_flextable(ft_small(lip_mod)) |>
    note("lm(module eigengene ~ Line x Age), sum-to-zero contrasts for line (24 samples); aging beta = aged - young averaged over the four lines; Line x Age = F test of the interaction; BH across modules.")
  if (!is.null(lip_kme)) doc <- doc |> body_add_flextable(ft_small(lip_kme, c(Lipid = 1.4))) |>
    note("kME: correlation with the module eigengene. log2 FC and P from limma ~ line + age on all lipid species; P adjusted across all lipids.")
  if (!is.null(lip_sub)) doc <- doc |> body_add_flextable(ft_small(lip_sub, c(Subclass = 0.9, HT = 1.1, `PD1 GC` = 1.1, PD1 = 1.1, PD2 = 1.1))) |>
    note("Subclass totals, log2(x + 1); limma, aged vs young within each line: log2 fold change and BH-adjusted P (across subclasses, per line). Full tables, including all lipid species, all genes and all GSEA terms, are in Supplementary Data (Excel).")
}
print(doc, target = file.path(out_dir, "Supplementary_statistics.docx"))

cat(sprintf("Read %d results files: %d panels, %d result rows, %d sensitivity rows.\n",
            length(files), nrow(wide), nrow(results), nrow(sensitivity)))
cat("Written:", file.path(out_dir, "Supplementary_statistics.xlsx"), "and",
    file.path(out_dir, "Supplementary_statistics.docx"), "\n")
