# PathwayStageR

**From pathway results to experimental validation.**
Compare pathways across contrasts. Prioritize proteins.

PathwayStageR takes pathway enrichment results from **QIAGEN IPA** or **Reactome** for several
comparisons (for example `A_vs_B`, `B_vs_C`, `C_vs_D`) and:

1. groups the pathways by a curated functional category hierarchy;
2. compares categories and individual pathways across all comparisons (summary and detail figures);
3. links significant pathways to their molecules (proteins or genes);
4. scores and ranks candidate molecules with a transparent 100-point score that combines
   effect size, significance, abundance and pathway representation, giving a Top-N heatmap of
   candidates for experimental validation.

PathwayStageR can be used in two ways:

| | How | Who it is for |
|---|---|---|
| **Web application** | Open the hosted app, no installation needed: <https://connect.posit.cloud/fanlab/content/01a289fc-19e7-5f15-b812-9a4e6c393965> | Anyone; upload one Excel workbook and download the results |
| **Standalone R scripts** | `pipeline_scripts/PathwayStageR_IPA.R` and `pipeline_scripts/PathwayStageR_Reactome.R` | Users who want to run locally, in batch, or change settings |

The web app runs exactly the same two scripts, so both give the same results with the same settings.

---

## Contents

- [Repository layout](#repository-layout)
- [Requirements](#requirements)
- [Quick start: web application](#quick-start-web-application)
- [Quick start: standalone scripts](#quick-start-standalone-scripts)
- [Input files](#input-files)
- [Settings](#settings)
- [Outputs](#outputs)
- [Candidate molecule score](#candidate-molecule-score)
- [Tool summary (input, operations, output)](#tool-summary-input-operations-output)
- [Citation](#citation)
- [License](#license)

## Repository layout

```
PathwayStageR/
├── app.R                      # Shiny web application (entry point)
├── R/                         # Web app modules (analysis runner, results viewer, Protein Query)
├── www/                       # Web app CSS / JavaScript
├── pipeline_scripts/
│   ├── PathwayStageR_IPA.R        # IPA workflow (also runs standalone)
│   └── PathwayStageR_Reactome.R   # Reactome workflow (also runs standalone)
├── reference_data/
│   ├── IPA_category_tree.docx       # curated IPA category hierarchy
│   ├── Reactome_category_tree.csv   # Reactome pathway hierarchy (TopLevel / Parent / Child)
│   └── fonts/                       # Liberation Sans (SIL OFL) used for figures in the web app
├── example_data/              # Test data for all three input types
├── docs/INPUT_FORMAT.md       # Detailed input specification
├── run_example.R              # Runs a standalone workflow on the example data
├── install_packages.R         # Installs all R package dependencies
├── page_edits.json            # Saved text and layout edits for the web app pages
├── DESCRIPTION                # Web app metadata and dependencies
├── CITATION.cff
└── LICENSE
```

## Requirements

- R >= 4.1
- R packages: shiny, bslib, DT, zip, callr, base64enc, magick, png, ragg, readxl, readr, dplyr,
  stringr, purrr, tidyr, tibble, openxlsx, scales, ggplot2, patchwork, ggforce, svglite, officer,
  stringdist, qpdf, httr, jsonlite, showtext, sysfonts, systemfonts

Install them all with:

```r
source("install_packages.R")
```

The Reactome **identifier** workflow calls the Reactome Analysis Service
(`https://reactome.org/AnalysisService`), so it needs an internet connection.
The IPA workflow and the Reactome **pathway result** workflow run offline.

## Quick start: web application

**Hosted:** open the app URL above, choose *IPA* or *Reactome*, upload one `.xlsx` workbook
(the matching example workbook can be downloaded in the app and used as a template), set the cutoffs and click *Run analysis*. Results can be browsed in the
app and downloaded as a ZIP file.

**Run locally:**

```bash
git clone https://github.com/FanLab2019/PathwayStageR.git
cd PathwayStageR
Rscript install_packages.R
Rscript -e 'shiny::runApp(".", launch.browser = TRUE)'
```

## Quick start: standalone scripts

Run a workflow on the bundled example data (outputs are written to `example_run/`):

```bash
Rscript run_example.R ipa                # IPA example
Rscript run_example.R reactome_pathway   # Reactome website results example (offline)
Rscript run_example.R reactome_gene      # Reactome identifiers example (needs internet)
```

Each example run writes several hundred figures; on one CPU core the IPA example takes about
10 minutes and the Reactome pathway-results example about 16 minutes.

To analyse your own data, put the input workbook and the matching reference file in one folder
and point the script at it:

```bash
# IPA: folder holds Input_IPA.xlsx and IPA_category_tree.docx
PATHWAYSTAGER_INPUT_DIR=/path/to/folder Rscript pipeline_scripts/PathwayStageR_IPA.R

# Reactome: folder holds Input_Reactome_protein_or_gene.xlsx and/or Input_Reactome_pathway.xlsx,
# plus Reactome_category_tree.csv
PATHWAYSTAGER_INPUT_DIR=/path/to/folder Rscript pipeline_scripts/PathwayStageR_Reactome.R
```

If `PATHWAYSTAGER_INPUT_DIR` is not set, the current working directory is used, so the scripts
can also be opened and sourced in RStudio from the data folder.

## Input files

One Excel workbook per analysis. Sheet names are the comparison names.
See [docs/INPUT_FORMAT.md](docs/INPUT_FORMAT.md) for the full specification and
[`example_data/`](example_data) for working examples.

| Workflow | Workbook | Pathway sheets (one per comparison) | Optional evidence sheets |
|---|---|---|---|
| IPA | `Input_IPA.xlsx` | IPA *Canonical Pathways* export (cell A2 = `Ingenuity Canonical Pathways`) | differential (log2FC / p value) and abundance |
| Reactome, identifiers | `Input_Reactome_protein_or_gene.xlsx` | one column of molecule IDs; submitted to Reactome (projected to human) | differential and abundance |
| Reactome, pathway results | `Input_Reactome_pathway.xlsx` | pathway result CSV exported from the Reactome website ("Project to human" selected) | differential and abundance |

Molecule-level analysis and candidate scoring run only when **both** evidence sheets are present.
Missing values are kept as missing and are never imputed.

## Settings

Defaults are set at the top of each script. They can be overridden with environment variables
(the web app sets these from its form):

| Variable | Meaning | Script default |
|---|---|---|
| `PATHWAYSTAGER_INPUT_DIR` | input folder (outputs are written inside it) | working directory |
| `PATHWAYSTAGER_P_CUTOFF` | pathway p-value cutoff (p < cutoff) | 0.05 |
| `PATHWAYSTAGER_TOP_N` | candidates kept per comparison | 10 |
| `PATHWAYSTAGER_FC` | minimum \|log2FC\| for a Top-N candidate (`0` = no filter) | 1 |
| `PATHWAYSTAGER_PROTEIN_P` | molecule p-value cutoff for a Top-N candidate (p < cutoff; `1` = no filter) | 0.05 |
| `PATHWAYSTAGER_SCORE_WEIGHTS` | `E,S,A,P` weights; four numbers that sum to exactly 100, e.g. `20,20,20,40` | E = S = A = 50/3, P = 50 (built in; leave unset to use it) |
| `PATHWAYSTAGER_ABUNDANCE_SCALE` | IPA only: abundance values `linear`, `log` or `auto` | `auto` |
| `PATHWAYSTAGER_INPUT_MODE` | Reactome only: `gene`, `pathway` or `auto` | `auto` |
| `PATHWAYSTAGER_FIGURE_FORMATS` | figure formats, comma-separated from `png`, `pdf`, `svg` (PNG is always written) | `png,pdf,svg` |
| `PATHWAYSTAGER_FONT_REGULAR` / `_BOLD` | font files used for figures instead of Arial | system Arial |

The web app form starts with the same defaults (pathway p < 0.05, |log2FC| >= 1, molecule p < 0.05, Top 10,
weights 50/3, 50/3, 50/3, 50), so the web app and the standalone scripts give the same results by default.

## Outputs

Each run writes one output folder inside the input folder
(`IPA_R_output/`, `reactome_R_output_gene/` or `reactome_R_output_pathway/`):

```
<output>/
├── pathway_level_analysis/
│   ├── pathway_summary_plot/     # category summary across comparisons (bar and circle plots)
│   └── pathway_detailed_plot/    # significant pathways per category
├── molecule_level_analysis/
│   ├── molecule_summary_plot/    # molecules per category and comparison
│   ├── molecule_detailed_plot/   # pathway recovery, log2FC, p value and abundance per molecule
│   └── molecule_candidates/      # Candidate_Molecule_Prioritization_Results.xlsx and Top-N heatmap
└── related_excel/                # cleaned inputs and category assignments
```

Figures are written as PNG, PDF and SVG, each with an Excel file holding the plotted data.
The Reactome identifier workflow also saves the raw Reactome results in `reactome_each_sheet_results/`.

## Candidate molecule score

Within each comparison, every molecule linked to a significant pathway gets a score from 0 to 100:

```
FinalScore = wE*E + wS*S + wA*A + wP*P      (default wE = wS = wA = 50/3, wP = 50)
```

| Component | Definition (each scaled 0–1) |
|---|---|
| **E** effect size | \|log2FC\| / 95th percentile of \|log2FC\| in the comparison, capped at 1 |
| **S** significance | −log10(p) / 4, capped at 1 (0 <= p <= 0.0001 scores 1; a p value of 0, e.g. an underflowed adjusted p, scores 1) |
| **A** abundance | global abundance rank, higher abundance closer to 1 |
| **P** pathway representation | max over the molecule's categories of √(CategoryScore × ProteinCoverageRank) (see below) |

**How P is calculated** (within each comparison; IPA categories are ranked within their IPA class):

1. For each category: D = detected pathways / pathways of the category seen in any comparison;
   S = significant pathways / detected pathways; M = median −log10(p) of its significant pathways.
2. Each of D, S and M is converted to a rank score from 0 to 1 among the categories
   (highest value = 1, lowest = 0): D_rank, S_rank, P_rank.
3. CategoryScore = (D_rank × S_rank × P_rank)^(1/3) (geometric mean).
4. Coverage of a molecule in a category = significant pathways of the category that contain the molecule /
   all significant pathways of the category; ProteinCoverageRank is its 0–1 rank score within the category.
5. P_category = √(CategoryScore × ProteinCoverageRank); **P** = the highest P_category of the molecule.

If E, S or A is missing, the molecule gets no total score and no rank (no imputation).
In the Top-N heatmap (IPA and Reactome alike), a molecule that has no significant pathway link in a comparison
is still shown with its E/S/A contribution (P = 0); only cells with missing E, S or A are grey.
All formulas are also written to the `Scoring_Parameters` sheet of the results workbook.

## Tool summary (input, operations, output)

| Tool | Input | Operations | Output |
|---|---|---|---|
| `PathwayStageR_IPA.R` | IPA canonical pathway exports (one sheet per comparison); optional log2FC/p and abundance sheets; `IPA_category_tree.docx` | category assignment of pathways; filtering by p cutoff; cross-comparison category and pathway comparison; pathway–molecule linking (ID-based, with unique name-to-ID and fuzzy Jaro–Winkler name matching); candidate scoring | summary/detail figures (PNG/PDF/SVG), data workbooks, candidate ranking workbook and Top-N heatmap |
| `PathwayStageR_Reactome.R` | molecule ID lists **or** Reactome website pathway results (one sheet per comparison); optional log2FC/p and abundance sheets; `Reactome_category_tree.csv` | (identifier mode) submission to the Reactome Analysis Service with projection to human; mapping of pathways to top-level and parent categories; filtering; cross-comparison comparison; pathway–molecule linking; candidate scoring | as above, plus raw Reactome results per comparison |
| Web app (`app.R`) | one `.xlsx` workbook and settings from the form | runs the matching script in a separate R process; interactive results viewer; Protein Query tab for selected molecules | in-browser figures and tables; ZIP download of all results |

## Citation

Manuscript in preparation; full citation details will be added upon publication:

> Liu Y, Ning B, Fan J. PathwayStageR: Cross-Comparison Pathway Analysis and Evidence-Based Candidate Prioritization in Omics Studies.

To cite the software itself, use the *Cite this repository* button on GitHub (from [CITATION.cff](CITATION.cff)).
Please also cite IPA (QIAGEN) or Reactome, depending on the pathway source you used.

## License

PathwayStageR is released under the [MIT License](LICENSE).
The Liberation Sans fonts in `reference_data/fonts/` are under the SIL Open Font License
(see `reference_data/fonts/LICENSE_LiberationSans_OFL.txt`).
Reactome data are available under CC0 (https://reactome.org/license).
IPA is commercial software from QIAGEN; PathwayStageR reads IPA exports but does not include IPA.

## Contact

Questions and bug reports: please open an issue at <https://github.com/FanLab2019/PathwayStageR/issues>.

Maintainer: Jia Fan, Department of Biochemistry and Molecular Biology, Tulane University (jfan5@tulane.edu).
