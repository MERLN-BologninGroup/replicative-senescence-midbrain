# Passage-induced replicative exhaustion of neural progenitors yields astrocytes and human midbrain organoids with senescence-associated features

## Manuscript

**Authors**

Virginia Cora<sup>1,#</sup>, Daniele Ferrante<sup>2,#</sup>, Nika Lu-Yang<sup>1</sup>, Javier Jarazo<sup>3</sup>, Alise Zagare<sup>3</sup>, Kevin Achberger<sup>4</sup>, Jens C. Schwamborn<sup>2</sup>, Silvia Bolognin<sup>1,*</sup>

<sup>1</sup> MERLN Institute for Technology-Inspired Regenerative Medicine, Maastricht University, Maastricht, The Netherlands

<sup>2</sup> Luxembourg Centre for Systems Biomedicine (LCSB), University of Luxembourg, Belvaux, Luxembourg

<sup>3</sup> OrganoTherapeutics SARL, Esch-sur-Alzette, Luxembourg

<sup>4</sup> Institute of Neuroanatomy and Developmental Biology (INDB), University of Tuebingen, Tuebingen, Germany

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
│   ├── Panel_C_G_I_K/        icc_asc_main.Rmd            astrocyte immunocytochemistry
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
└── ExtendedFigure_S4/        lipidomics_mo_extended.Rmd (no panel subfolder)

ExtendedFigure_S1 `Panel_A`, `Panel_C`, `Panel_E` hold micrographs only.

R/                            shared code used by every panel script
Supplementary_Tables/         where the statistics builder writes its output
Rebuttal/                     revision analyses, checks and response documents
Revision_1/ … Revision_4/   manuscript and supplement per revision round
```

Only `R/`, `Main_Figures/` and `Extended_Figures/` are tracked in Git; the other folders are
local working directories. See *Data availability and how to reproduce*.

> **Naming.** `Extended_Figures/ExtendedFigure_SN` corresponds to **Supplementary Figure N** in
> the manuscript. The folder names predate the journal's terminology and were kept so that file
> paths stay stable across revisions.


### Inside a panel-group folder

```text
Panel_C_G_I_K/
├── icc_asc_main.Rmd
├── raw_data/                 instrument exports and plate layouts
└── processed_data/
    ├── datasets/             annotated tables; <prefix>_<panel>_fields.csv is the
    │                         measurement-level table that enters the model
    ├── results/              <prefix>_<panel>_stats_nested.csv, one per panel
    └── figures/              <prefix>_<panel>.pdf/.png and <prefix>_<panel>_log.pdf/.png
```

Each script reads only from its own `raw_data/` and writes only into its own `processed_data/`,
so knitting a script regenerates every output it owns and nothing else. The Figure 5 pipeline is
the one place where folders depend on each other, and only between its own four stages (see
below).

---

## Shared code (`R/`)

| File | Purpose |
|---|---|
| `nested_stats.R` | The statistical model used by every imaging and qPCR panel. Its header documents the design hierarchy, the random-effects structure, the output columns and the handling of zeros. |
| `experiment_bh.R` | Benjamini–Hochberg adjustment of the overall aging effect within one experiment (one staining, one qPCR run), shared between main and supplementary figures. |
| `make_supplementary_statistics.R` | Collects every `*_stats_nested.csv` of Figures 1–4 and Supplementary Figures 1–4, together with the RNA-seq and lipidomics result tables, and writes `Supplementary_Tables/Supplementary_statistics.docx` and `.xlsx`. **It deliberately excludes Figure 5** (see the file filter at the top of the script): the Figure 5 statistics are produced by `03_panels/combined/combined_heatmap_fig5.Rmd` and `04_scores/PES_all_celltypes.Rmd`, so the complete supplementary statistics table is an assembly of both sources. |
| `knit_all.R` | Re-runs every analysis script in dependency order, one fresh R session each. See *Data availability and how to reproduce*. |

### The model

All imaging and qPCR panels are fitted on the log scale, so every reported effect is a ratio of
aged to young. The replicate unit is the passage (NESCs), the derivation (astrocytes),
the organoid batch (organoids) and the acquisition round (qPCR):

```r
# imaging
lmer(log(area) ~ Line * Age + (1 | Line:Age:Passage)
                            + (1 | Line:Age:Passage:Well))   # NESC, areas in wells in passages
lmer(log(well mean) ~ Line * Age
                            + (1 | Line:Age:Derivation))     # ASC, fields per well, wells in derivations
lmer(log(section) ~ Line * Age + (1 | Line:Age:Batch))       # hMO, sections in batches
# qPCR
lmer(log(2^-ddCt) ~ Line * Age + (1 | Round))                # Round = Age:Batch
```

Degrees of freedom are Satterthwaite for the mixed models, so the aging contrast is tested
against culture-to-culture, derivation-to-derivation and round-to-round variation rather than
field or well scatter; the NESC global model is an ordinary linear model and uses residual
degrees of freedom.
A random term that the design cannot support is dropped before fitting; a term that is fitted but
whose variance is estimated at zero is kept, which lme4 reports as a boundary (singular) fit and
which the `singular` column of each results CSV records. In that case the estimates, standard
errors and degrees of freedom coincide with those of the corresponding fixed-effects model.

Line-specific aging contrasts come from `emmeans` (`~ Age | Line`). The overall aging effect is
the marginal `emmeans` contrast over Age (`~ Age`), which averages the line-specific effects with
equal weight; for the NESC readouts it is instead refitted as the additive model `~ Line + Age`.
The `Line × Age` term is reported separately as a secondary test of whether the lines differ in
the size of the effect.

Zeros cannot be log-transformed: they are excluded from the log model and counted in
`n_zero_excluded`. Where at least ten values and at least 10 % of them are exactly zero, an
additive presence/absence model is added as a secondary test —
`glmer(present ~ Line + Age + (1 | Round) + (1 | Culture))`, or `(1 | WellU)` for the astrocyte
wells — reported as an odds ratio.

---

## Figure 5 pipeline

Figure 5 and Supplementary Figures 5 and 6 are built in four stages, each reading the previous
stage's outputs. They must be run in order.

```text
01_assay_datasets/    nesc_icc, nesc_rnaseq, asc_icc, asc_betagal, asc_mito, asc_sensors,
                      mo_icc, mo_qpcr, mo_lipidomics
                      one folder per cell type and assay; each recomputes its readouts
02_integration/       nesc, asc, mo
                      aggregate to one value per line × age × replicate (geometric mean for
                      the imaging readouts), log-transform and z-score
03_panels/            nesc, asc, mo, combined
                      category scores, lm(score ~ Genotype * Age), emmeans contrasts,
                      BH within cell type and contrast
04_scores/            PES_all_celltypes.Rmd
                      the Proliferative Exhaustion Score and its leave-one-line-out validation
```

All three cell types follow the same route: stage 02 reads only the stage-01 outputs. Stage 01
recomputes each readout from its own `raw_data/` exactly as the corresponding manuscript panel
does, so Figure 5 uses the same quantities, fields, wells and acquisition rounds as the published
panels while remaining self-contained. Verified at field level against the Figure 2 tables for
the astrocyte readouts.

A change to a readout therefore propagates through the stages, not across figures: re-run the
stage-01 folder, then `02_integration`, then `03_panels`, then `04_scores`. The equivalent change
must be made in the manuscript panel script as well, since the two now compute the readout
independently.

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
two significant figures when 0.001 ≤ P < 0.05 (`sprintf("P=%.2g", p)`), and as `ns` at or above
0.05. No significance asterisks are used.
Benjamini–Hochberg-adjusted values are reported in the supplementary statistics tables.

---

## Supplementary tables

`Supplementary_Tables/` is the output folder of `R/make_supplementary_statistics.R` and
`R/experiment_bh.R` (local only; the submitted tables are deposited with the data).

The statistics table covers the model, sample sizes, effect estimate and uncorrected and adjusted
P for every panel, the RNA-seq marker genes, GSEA terms, EXTEND telomerase score and ssGSEA
pathway scores, the lipidomics modules and subclasses, the Figure 5 category scores, the
leave-one-modality-out analysis and the PES weights and validation. Every number is generated
from the knitted outputs, never typed by hand, but the document itself is **assembled from two
sources**: `make_supplementary_statistics.R` produces the Figures 1–4 sections, and the Figure 5
sections come from `Fig5_feature_mapping_tables.docx` and the `04_scores` result tables. Re-running
the builder alone therefore produces an incomplete table.

The feature-to-category mapping table is written directly by
`03_panels/combined/combined_heatmap_fig5.Rmd`.

---

## Software

Analyses were performed in **R (≥ 4.3)**. Main packages: `tidyverse`, `lme4`, `lmerTest`,
`emmeans`, `limma`, `edgeR`, `DESeq2`, `clusterProfiler`, `org.Hs.eg.db`, `GSVA`, `WGCNA`,
`ComplexHeatmap`, `circlize`, `pheatmap`, `ggplot2`, `ggh4x`, `ggrepel`, `patchwork`,
`extrafont`. Each script loads its own dependencies at the top.

Package versions are recorded rather than pinned: a full run of `R/knit_all.R` writes
`R/session_info.txt`, listing the R version, the platform and every package version that was
actually loaded, with the number of scripts that loaded each. There is no `renv.lock`.

Image analysis was performed with custom MATLAB and Python routines, which are not tracked in
this repository. They are distributed with the data: the Python segmentation and quantification
pipeline for the NESC immunostainings under `raw_data/scripts/` (one folder per staining
combination, with its `requirements.txt`), and the MATLAB dependencies of the high-content
astrocyte pipeline inside each image-analysis output folder under the corresponding `raw_data/`.

---

## Data availability and how to reproduce

Only the R code is tracked here: `R/`, `Main_Figures/`, `Extended_Figures/` and, inside them, the
`.Rmd` and `.R` scripts and the knitted `.html` reports. Every `raw_data/` and `processed_data/`
tree is excluded by `.gitignore`, together with the image-analysis pipelines, the manuscript
documents, the Illustrator assemblies, the supplementary tables and the `Rebuttal/` working
folder.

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

   `R/knit_all.R` re-runs the 36 analysis scripts in dependency order, followed by the two
   table builders in `R/` (38 items in total), each in a fresh R session
   with its own folder as the working directory, writes a per-script log into `knit_logs/`, and
   prints a pass/fail summary. It stops at the first failure, because the later stages depend on
   the earlier ones; `--continue` overrides that. Subsets: `panels` (Figures 1–4 and
   Supplementary 1–4), `fig5` (the four Figure 5 stages), `stats` (the two scripts in `R/`),
   `--only=<text>` for a path match, and `--list` to print the order without running anything.
   From the RStudio console, `source("R/knit_all.R")` does the same; set `KNIT_GROUPS <-
   "panels"` (or `KNIT_LIST <- TRUE`) before sourcing to pass an option.

4. To run a single script instead, knit it with its own folder as the working directory — the
   scripts use paths relative to their own location. The Figure 5 stages must then be run in
   order (see *Figure 5 pipeline* above), because each stage reads the previous one; the Figure 1–4
   panel scripts are not prerequisites. The stage-02
   scripts are plain `.R` files that set their own working directory, so they run either from
   RStudio or with `Rscript <script>.R`.

The knitted `.html` reports are kept in the repository so that every number, model summary and
console message can be inspected without re-running the analysis.

Image segmentation was performed upstream in MATLAB and Python; the deposit contains the
per-field measurement tables those pipelines produced, which are the inputs to the R scripts.
The microscope image files themselves are not deposited.

---

## Citation

If you use this repository, please cite:

> *Passage-induced replicative exhaustion of neural progenitors yields astrocytes and human midbrain organoids with senescence-associated features*

bioRxiv: https://doi.org/10.64898/2026.06.17.732317

---

## License

This project is licensed under the **MIT License**.
