# Replicative senescence of neural progenitors induces astrocyte senescence in 2D cultures and human midbrain organoids

## Manuscript

**Authors**

Virginia Cora<sup>1,#</sup>, Daniele Ferrante<sup>2,#</sup>, Nika Lu-Yang<sup>1</sup>, Javier Jarazo<sup>3</sup>, Alise Zagare<sup>3</sup>, Jens C. Schwamborn<sup>2</sup>, Silvia Bolognin<sup>1,*</sup>

<sup>1</sup> MERLN Institute for Technology-Inspired Regenerative Medicine, Maastricht University, Maastricht, The Netherlands

<sup>2</sup> Luxembourg Centre for Systems Biomedicine (LCSB), University of Luxembourg, Belvaux, Luxembourg

<sup>3</sup> OrganoTherapeutics SARL, Esch-sur-Alzette, Luxembourg

**#** Equal contribution

**\*** Corresponding author: Silvia Bolognin (silvia.bolognin@maastrichtuniversity.nl)

**bioRxiv:** https://doi.org/10.64898/2026.06.17.732317

---

## Repository organization

The repository follows the figures of the manuscript. There is one folder per figure and,
inside it, one folder per panel group: the set of panels produced by a single script. A script,
its raw inputs and its outputs therefore always sit together.

```text
Main_Figures/
├── Figure_1/
│   ├── Panel_C_F_G_K_L/      RNASeq_NESC.Rmd             NESC RNA-seq: heatmap, GSEA, marker genes
│   ├── Panel_D_E_I_J_N_P/    icc_nesc_main.Rmd           NESC immunocytochemistry
│   └── Panel_B, H, M, O/     micrographs only
├── Figure_2/
│   ├── Panel_C_G_K/          icc_asc_main.Rmd            astrocyte immunocytochemistry
│   ├── Panel_E/              betagal_asc_main.Rmd        SA-β-gal
│   ├── Panel_M_N_O/          mitochondria_asc_main.Rmd   TOM20 mitochondrial morphology
│   ├── Panel_Q/              mitophagy_sensor_asc_main.Rmd
│   ├── Panel_B, D, F, H_J, L, P/   micrographs only
│   └── H2AX_removed/         the astrocyte γH2AX panel withdrawn during revision
├── Figure_3/
│   ├── Panel_C_D_E_F_I_K/    icc_hmo_main.Rmd            organoid immunohistochemistry
│   ├── Panel_G/              qpcr_mo_main_01.Rmd         organoid qPCR
│   └── Panel_B, H, J/        micrographs only
├── Figure_4/
│   └── Panel_A_B_C_D/        lipidomics_mo_main.Rmd      organoid lipidomics, WGCNA
└── Figure_5_ExtendedFigure_S5_S6/
                              four-stage integration pipeline (see below)

Extended_Figures/
├── ExtendedFigure_S1/        rnaseq_nesc_extended.Rmd (Panel_B),
│                             icc_nesc_extended.Rmd (Panel_D_F_G)
├── ExtendedFigure_S2/        betagal_asc_extended.Rmd (Panel_A),
│                             icc_asc_extended.Rmd (Panel_B),
│                             mitochondria_asc_extended.Rmd (Panel_C)
├── ExtendedFigure_S3/        icc_mo_extended.Rmd (Panel_A_B_C_G_H),
│                             qpcr_mo_extended_01.Rmd (Panel_D_E),
│                             qpcr_mo_02_extended.Rmd (Panel_F)
└── ExtendedFigure_S4/        lipidomics_mo_extended.Rmd

R/                            shared code used by every panel script
Supplementary_Tables/         the supplementary tables as submitted
Rebuttal/                     revision analyses, checks and response documents
Revision_1/ … Revision_3/   manuscript and supplement per revision round
```

Only `R/`, `Main_Figures/` and `Extended_Figures/` are tracked in Git; the other folders are
local working directories. See *Data availability and how to reproduce*.

> **Naming.** `Extended_Figures/ExtendedFigure_SN` corresponds to **Supplementary Figure N** in
> the manuscript. The folder names predate the journal's terminology and were kept so that file
> paths stay stable across revisions.

The `.ai` files in each figure folder are the Illustrator assemblies; `_rev2` and `_rev3` are the
versions submitted in the second and third revision rounds.

### Inside a panel-group folder

```text
Panel_C_G_K/
├── icc_asc_main.Rmd
├── raw_data/                 instrument exports and plate layouts
└── processed_data/
    ├── datasets/             annotated tables; <prefix>_<panel>_fields.csv is the
    │                         measurement-level table that enters the model
    ├── results/              <prefix>_<panel>_stats_nested.csv, one per panel
    └── figures/              <prefix>_<panel>.pdf/.png and <prefix>_<panel>_log.pdf/.png
```

Each script reads only from its own `raw_data/` and writes only into its own `processed_data/`,
so knitting a script regenerates every output it owns and nothing else. The one exception is the
Figure 5 pipeline, which deliberately reads the published panel tables of Figures 1–4 (see
below).

---

## Shared code (`R/`)

| File | Purpose |
|---|---|
| `nested_stats.R` | The statistical model used by every imaging and qPCR panel. Its header documents the design hierarchy, the random-effects structure, the output columns and the handling of zeros. |
| `experiment_bh.R` | Benjamini–Hochberg adjustment of the overall aging effect within one experiment (one staining, one qPCR run), shared between main and supplementary figures. |
| `make_supplementary_statistics.R` | Collects every `*_stats_nested.csv` together with the RNA-seq, lipidomics and Figure 5 result tables and builds the supplementary statistics documents. |
| `knit_all.R` | Re-runs every analysis script in dependency order, one fresh R session each. See *Data availability and how to reproduce*. |

### The model

All imaging and qPCR panels are fitted on the log scale, so every reported effect is a ratio of
aged to young. The replicate unit is the passage (NESCs), the well or derivation (astrocytes),
the organoid batch (organoids) and the acquisition round (qPCR):

```r
# imaging, mixed model
lmer(log(y) ~ Line * Age + (1 | passage / well))          # NESC
lm (log(well mean) ~ Line * Age)                          # ASC
lmer(log(section) ~ Line * Age + (1 | Line:Age:Batch))    # hMO
# qPCR
lmer(log(2^-ddCt) ~ Line * Age + (1 | Round))
```

Degrees of freedom are Satterthwaite, so the aging contrast is tested against culture-to-culture
and round-to-round variation rather than field scatter. Random terms that cannot be estimated
are dropped automatically. Line-specific aging contrasts come from `emmeans`; the overall aging
effect is estimated from the additive model (`~ Line + Age`, or the equal-weight average of the
line-specific log fold changes where no single model is fitted), and the `Line × Age` term is
reported separately as a secondary test of whether the lines differ in the size of the effect.
Zeros cannot be log-transformed: they are excluded from the log model, counted in
`n_zero_excluded`, and where frequent a presence/absence model with the same random structure is
added.

---

## Figure 5 pipeline

Figure 5 and Supplementary Figures 5 and 6 are built in four stages, each reading the previous
stage's outputs. They must be run in order.

```text
01_assay_datasets/    nesc_icc, nesc_rnaseq, asc_icc, asc_betagal, asc_mito, asc_sensors,
                      mo_icc, mo_qpcr, mo_lipidomics
                      one folder per cell type and assay; each recomputes its readouts
02_integration/       nesc, asc, mo
                      aggregate to one value per line × age x replicate (geometric mean for
                      the imaging readouts), log-transform and z-score
03_panels/            nesc, asc, mo, combined
                      category scores, lm(score ~ Genotype * Age), emmeans contrasts,
                      BH within cell type and contrast
04_scores/            PES_all_celltypes.Rmd
                      the Proliferative Exhaustion Score and its leave-one-line-out validation
```

The astrocyte readouts in stage 02 are read directly from the Figure 2 and Supplementary
Figure 2 panel tables (`Fig2_<panel>_fields.csv`, `ExtFig2_b_fields.csv`), so Figure 5 uses
exactly the quantities, fields, wells and acquisition rounds of the published panels. A change
to a panel script therefore propagates: re-knit the panel, then its stage-01 folder, then
`02_integration`, then `03_panels`, then `04_scores`.

`Figure_5_ExtendedFigure_S5_S6/README.md` documents the pipeline in more detail.

---

## Figure conventions

**Complete axes.** Every quantification panel shows all measured fields or sections. The axis
runs from zero to the highest observed value. Where individual measurements exceed
`SV_BREAK_AT` (2.5) times the range that contains all replicate means and their dispersion bars,
the axis is broken at that point and the higher values are drawn on a row above the break, with
the tick labelled `>cap`. The decision is made from the data inside `sv_panel()` and reported at
knit time; no measurement is ever removed from a panel or from a model.

**Log versions.** Every quantification panel is also exported as `<panel>_log.pdf/.png` with a
log10 axis, which is the scale on which the models are fitted.

**Points and bars.** Violins show all fields, sections or areas; dots show the replicate unit;
the open symbol is the geometric mean and the bar is ×/÷ one geometric standard deviation.

**P values.** Panels show uncorrected P for the planned comparisons, written as `P<0.001`, as
two decimals when 0.001 ≤ P < 0.05, or as `ns`. No significance asterisks are used.
Benjamini–Hochberg-adjusted values are reported in the supplementary statistics tables.

---

## Supplementary tables

`Supplementary_Tables/` holds the submitted versions (local only; deposited with the data). Table 4 (model, sample sizes, effect
estimate, uncorrected and adjusted P for every panel, including the Figure 5 category scores and
the PES, and additionally the RNA-seq marker genes, the GSEA terms, the EXTEND telomerase score
and the ssGSEA pathway scores) and Table 5 (the Figure 5 feature-to-category mapping) are
rebuilt from the knitted outputs rather than edited by hand.

---

## Software

Analyses were performed in **R (≥ 4.3)**. Main packages: `tidyverse`, `lme4`, `lmerTest`,
`emmeans`, `limma`, `edgeR`, `DESeq2`, `clusterProfiler`, `org.Hs.eg.db`, `GSVA`, `WGCNA`,
`ComplexHeatmap`, `circlize`, `pheatmap`, `ggplot2`, `ggh4x`, `ggrepel`, `patchwork`,
`extrafont`. Each script loads its own dependencies at the top; versions are not pinned.

Image analysis was performed with custom MATLAB (Iris pipeline) and Python routines; the MATLAB
dependencies are distributed with each image-analysis output folder under the corresponding
`raw_data/`.

---

## Data availability and how to reproduce

Only code is tracked here: `R/`, `Main_Figures/`, `Extended_Figures/` and, inside them, the
`.Rmd` and `.R` scripts and the knitted `.html` reports. Every `raw_data/` and `processed_data/`
tree is excluded by `.gitignore`, together with the manuscript documents, the Illustrator
assemblies, the supplementary tables and the `Rebuttal/` working folder.

The data are deposited separately. The deposit mirrors this repository's folder structure, so to
reproduce the analysis:

1. Clone this repository.
2. Download the deposit and copy its `Main_Figures/` and `Extended_Figures/` trees over the
   cloned ones, so that each panel folder regains its `raw_data/` and `processed_data/`
   subfolders.
3. Run everything with one command from the repository root:

   ```bash
   Rscript R/knit_all.R
   ```

   `R/knit_all.R` re-runs all 36 analysis scripts in dependency order, each in a fresh R session
   with its own folder as the working directory, writes a per-script log into `knit_logs/`, and
   prints a pass/fail summary. It stops at the first failure, because the later stages depend on
   the earlier ones; `--continue` overrides that. Subsets: `panels` (Figures 1–4 and
   Supplementary 1–4), `fig5` (the four Figure 5 stages), `stats` (the two scripts in `R/`),
   `--only=<text>` for a path match, and `--list` to print the order without running anything.
   From the RStudio console, `source("R/knit_all.R")` does the same; set `KNIT_GROUPS <-
   "panels"` (or `KNIT_LIST <- TRUE`) before sourcing to pass an option.

4. To run a single script instead, knit it with its own folder as the working directory — the
   scripts use paths relative to their own location. The Figure 5 stages must then be run in
   order (see *Figure 5 pipeline* above): stage 02 reads the panel tables written by the Figure 2
   and Supplementary Figure 2 scripts, so those panels must be knitted first. The stage-02
   scripts are plain `.R` files that set their own working directory, so they run either from
   RStudio or with `Rscript <script>.R`.

The knitted `.html` reports are kept in the repository so that every number, model summary and
console message can be inspected without re-running the analysis.

Image segmentation was performed upstream in MATLAB and Python; the deposit contains the
per-field measurement tables those pipelines produced, which are the inputs to the R scripts.
The microscope image files themselves are not deposited.

---

## Changes made during peer review

Points that affect how the repository is read:

- **Statistics.** All imaging and qPCR panels were moved to the nested models described above,
  replacing the per-field tests of the preprint. Panels now report the overall aging effect from
  the additive model, with `Line × Age` as a separate secondary test.
- **Figure 2 relettering.** The astrocyte γH2AX panels were withdrawn and the figure relettered
  (`j→h, k→i, l→j, m→k, n→l, o→m, p→n, q→o, r→p, s→q`). Panel folder names follow the
  new letters; the withdrawn panel is kept under `Figure_2/H2AX_removed/` and is no longer read
  by any script.
- **Figure 5** consequently uses 12 astrocyte readouts instead of 13, and the astrocyte DNA
  damage category is now 53BP1 alone. Z-scoring is performed on the log scale.
- **Combo 2 (Fig. 2c)** uses the first young staining round only, consistent with Combos 1, 3 and 4.
- **Complete data distributions.** Panels are no longer cropped; see *Figure conventions*.
- **Log-scale exports** were added for all quantification panels.

---

## Citation

If you use this repository, please cite:

> *Replicative senescence of neural progenitors induces astrocyte senescence in 2D cultures and human midbrain organoids*

bioRxiv: https://doi.org/10.64898/2026.06.17.732317

---

## License

This project is licensed under the **MIT License**.
