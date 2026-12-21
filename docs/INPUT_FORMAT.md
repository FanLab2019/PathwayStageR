# Input format

Each analysis uses **one Excel workbook** (`.xlsx`). Sheet names are the comparison names
(for example `A_vs_B`); they are used in every figure and table.
Working examples of all three workbooks are in [`../example_data/`](../example_data).

The web app accepts any workbook file name. The standalone scripts expect the fixed names below,
together with the reference file, in the folder given by `PATHWAYSTAGER_INPUT_DIR`.

## 1. IPA workflow: `Input_IPA.xlsx` + `IPA_category_tree.docx`

### Pathway sheets (one per comparison)

The *Canonical Pathways* table exported from QIAGEN IPA, unchanged:

| Row | Content |
|---|---|
| 1 | IPA copyright line (ignored) |
| 2 | header: `Ingenuity Canonical Pathways`, `-log(p-value)`, `Ratio`, `z-score`, `Molecules` |
| 3+ | one pathway per row; `Molecules` is a comma-separated list |

IPA results are used exactly as exported (species and statistics are not changed).

### `IPA_category_tree.docx`

A numbered hierarchy (`1.`, `1.1`, `1.1.1`, ...). Level 1 names the IPA class
(Metabolic, Signaling, Broad biological). The curated tree used by the app is in
[`../reference_data/IPA_category_tree.docx`](../reference_data/IPA_category_tree.docx).

## 2. Reactome workflow, identifiers: `Input_Reactome_protein_or_gene.xlsx`

### Identifier sheets (one per comparison)

One column with a header in row 1 (for example `ensembl_ID`), then one molecule ID per row
(UniProt, Ensembl, gene symbols or any identifier Reactome accepts).
Each list is submitted to the Reactome Analysis Service with **projection to human**, and the
pathway results are downloaded automatically (internet connection required).

## 3. Reactome workflow, pathway results: `Input_Reactome_pathway.xlsx`

### Pathway sheets (one per comparison)

The pathway result CSV downloaded from the Reactome website analysis
(run with **"Project to human" selected**), pasted into one sheet per comparison, unchanged.
Header row: `Pathway identifier`, `Pathway name`, `#Entities found`, `#Entities total`,
`Entities ratio`, `Entities pValue`, `Entities FDR`, ...

### `Reactome_category_tree.csv` (both Reactome workflows)

Reactome pathway hierarchy with columns
`TopLevel_ID, TopLevel_Name, TopLevel_Species, Parent_ID, Parent_Name, Parent_Species, Child_ID, Child_Name, Child_Species`.
Only human (`R-HSA-`) entries are used. Provided in
[`../reference_data/Reactome_category_tree.csv`](../reference_data/Reactome_category_tree.csv).

## Optional evidence sheets (all workflows)

Molecule-level analysis and candidate scoring run only if **both** sheets are present.
They are recognised by their layout (sheet names such as `Log2FC_P` or `abundance` are typical but not required).
The ID and Name columns may be in either order, and typical headers are accepted
(e.g. `ID`/`Name`, `PG.ProteinGroups`/`PG.Genes`, `UniProt`/`Gene name`).

### Differential results

| Row | Content |
|---|---|
| 1 | `ID`, `Name`, then `Log2FC_<comparison>` and `Pvalue_<comparison>` for each comparison (case-insensitive; `p_value_<comparison>`, `<comparison>_log2FC` and `<comparison>_Pvalue` are also accepted) |
| 2+ | one molecule per row |

`<comparison>` must match the pathway sheet names exactly.

### Abundance

| Row | Content |
|---|---|
| 1 | sample group of each sample column (e.g. `A A A B B B ...`); first two cells empty |
| 2 | `ID`, `Name`, then the sample names |
| 3+ | one molecule per row, abundance values (IPA workflow: linear or log scale is detected automatically; override with `PATHWAYSTAGER_ABUNDANCE_SCALE=linear` or `log`) |

## Identifiers

Molecules are matched by **ID**. Names are used for display, and (IPA) to map IPA molecule names
to IDs when that mapping is unique; close spellings are matched with Jaro–Winkler similarity
(>= 0.93 high confidence, >= 0.88 medium, lower discarded).

Values such as empty, `NA`, `N/A`, `NaN`, `NULL`, `ND` are treated as missing and never imputed.
