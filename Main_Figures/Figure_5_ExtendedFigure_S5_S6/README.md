# Figure 5 — multi-omics senescence integration

Reorganised analysis tree for Figure 5, following the layout used elsewhere in
`replicative-senescence-midbrain`: each folder holds its script at the root,
its inputs in `raw_data/`, and its outputs in
`processed_data/{datasets,figures,results}/`.

Figure 5 differs from Figures 1–4 in one respect: it is not a single
self-contained panel script but a **three-stage chain**, where many assay
scripts feed a small number of integration scripts, which in turn feed the
panels. The numbered stage folders make that dependency explicit. Every
dataset exists in exactly one place — the folder of the script that produces
it — and downstream stages read it from there by relative path. Nothing is
hand-copied between stages.

```text
Figure_5/
├── 01_assay_datasets/      one folder per cell type + assay; each writes *_finalfig.csv
├── 02_integration/         per cell type: z-scores and joins the assay datasets
└── 03_panels/              per cell type + combined: the figure panels and statistics
```

---

## Stage 1 — assay datasets

Each folder runs independently and produces the `*_finalfig.csv` datasets for
one assay, and **nothing else**. `processed_data/datasets/` is the only output
folder a stage-1 script creates or writes to.

Intermediate outputs that earlier versions of these scripts saved — annotated
tables (`*_ann.csv`), QC tables, per-condition summaries, ΔΔCt tables, the
limma pathway table and the pathway-activity PDFs — are no longer written. The
objects still exist in the R session, so any chunk that needs them downstream
in the same script is unaffected; they simply do not reach disk. Figures that
were previously saved from stage 1 still render inline when the notebook is
knitted.

| Folder | Script | Produces | Used by stage 2 |
|---|---|---|---|
| `nesc_icc/` | `icc_nesc_fig5.Rmd` | `53bp1`, `cc3ki67`, `h2ax`, `lamb1`, `sox2_foxa2`, `tom20`, `tom20_skel` | yes; reads the raw files in the Figure 1 / Ext Fig 1 folders directly |
| `nesc_rnaseq/` | `rnaseq_nesc_fig5.Rmd` | `gsva_scores_nesc_z`, `gsva_matrix_nesc` | yes |
| `mo_icc/` | `icc_mo_fig5.Rmd` | `53bp1`, `h2ax`, `merge` | yes |
| `mo_qpcr/` | `qpcr_mo_fig5_02.Rmd`, `_03` | `01005`, `01006` | yes (technical-failure rule as in Fig 3 / Ext Fig 3) |
| `mo_lipidomics/` | `lipidomics_mo_fig5.Rmd` | `lipidomics_mainclass` | yes |
| `asc_betagal/`, `asc_icc/`, `asc_mito/`, `asc_sensors/` | — | — | **no**: since 24 Oct 2026 stage 2 reads the astrocyte values from the Figure 2 panel tables (`Figure_2/*/processed_data/datasets/Fig2_<panel>_fields.csv`) |

Raw-data check (26 Oct 2026): 506 of the 509 raw files in the stage-1 folders are byte-identical to the files
used by the manuscript scripts. The other three are `nesc_rnaseq/raw_data/TelomeraseScores.txt` (identical to
the Figure 1 output), `nesc_rnaseq/raw_data/dds_treatment.rds` and `mo_lipidomics/raw_data/lipidomics_ann.csv`
(same 491 lipids x 24 samples and identical main-class totals as the Figure 4 annotated table).

## Stage 2 — integration

Each script z-scores and full-joins the stage-1 datasets for one cell type.
Inputs are resolved through a `FIG5_SRC` lookup declared at the top of the
script, which maps every `*_finalfig.csv` to the stage-1 folder that produces
it; `fig5_in()` builds the path and fails loudly if the dataset has not been
generated yet. To add or move a dataset, edit that one table.

| Folder | Script | Reads from | Writes |
|---|---|---|---|
| `nesc/` | `nesc_merge_fig5.R` | `nesc_icc` (7), `nesc_rnaseq` (1) | `nesc_z_finalfig_{formatted,unformatted}.csv` |
| `asc/` | `asc_merge_fig5.R` | Figure 2 panel tables `Fig2_{c,e,g,i,k,m,o,p,q,s}_fields.csv` (knit Figure 2 first) | `asc_z_finalfig_{formatted,unformatted}.csv` |
| `mo/` | `mo_merge_fig5.R` | `mo_icc` (3), `mo_qpcr` (3), `mo_lipidomics` (1) | `mo_z_finalfig_{formatted,unformatted}.csv` |

## Stage 3 — panels

| Folder | Script | Reads |
|---|---|---|
| `nesc/` | `nesc_panels_fig5.Rmd` | `02_integration/nesc/.../icc_nesc_z_finalfig_formatted.csv` |
| `asc/` | `asc_panels_fig5.Rmd` | `02_integration/asc/.../asc_z_finalfig_formatted.csv` |
| `mo/` | `mo_panels_fig5.Rmd` | `02_integration/mo/.../mo_z_finalfig_formatted.csv` |
| `combined/` | `combined_heatmap_fig5.Rmd` | all three formatted tables |

Figures are written to `processed_data/figures/{PDF,PNG}/` and statistics
tables to `processed_data/results/`.

---

## Run order
1. Manuscript scripts first: Figure 2 (all four panel scripts, they write the `Fig2_*_fields.csv` tables used for astrocytes).
2. Stage 1: `nesc_icc`, `nesc_rnaseq`, `mo_icc`, `mo_qpcr` (02, 03), `mo_lipidomics`.
3. Stage 2: `nesc`, `asc`, `mo`.
4. Stage 3: `03_panels/nesc`, `asc`, `mo`, then `combined`.
5. `04_scores/PES_all_celltypes.Rmd`.

Only readouts shown elsewhere in the manuscript enter Figure 5 (NESC: Fig 1, Ext Fig 1; astrocytes: Fig 2,
Ext Fig 2; hMOs: Fig 3, Ext Fig 3, Fig 4 / Ext Fig 4 lipid classes). Feature labels follow the manuscript
wording (26 Oct 2026).
