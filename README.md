# EditR batch app

Run [EditR](https://github.com/MoriarityLab/EditR) on a whole folder (and subfolders) of Sanger `.ab1` files at once, view the results in a Shiny web page, and save them to Excel.

This is an unofficial add-on. EditR was written by the Moriarity Lab; please cite their paper (below) if you use the results.

**AI disclosure:** the code in `editr_batch_app.R` was written almost entirely by AI (Claude, by Anthropic), building on EditR's original code. It has been checked only informally (see [Checking results](#checking-results)). Verify important results with the original EditR app.

## What was changed

The original app analyses one file at a time. `editr_batch_app.R` is a new Shiny app that sits alongside it. No original analysis file is edited.

- **Reused from EditR:** the functions in `global.R` that build the trace table, fit the noise model, calculate p-values and draw the editing bar plots.
- **Adapted from `server.R`:** the order of the analysis steps and the automatic trimming.
- **Replaced:** guide matching. It follows EditR's method, but uses the real spacer length instead of assuming 20 nt for partial matches, and rejects poor or gapped matches.
- **Added:**
  - Folder and subfolder processing
  - A results table for all files and a heatmap comparing them
  - One Excel workbook per folder, with the spacer in its name
  - Optional per-file spacers and trimming through `guides.csv`
  - `OK`, `CHECK` and `FAILED` flags
**Where to find the plots:** the results table lists only significant edits. Open the **One file** tab for the chromatogram and the percentage of every base across the spacer. The chromatogram has no base letters or double-peak highlighting. 

## Screenshots

<img width="867" height="831" alt="edit r fail revcom" src="https://github.com/user-attachments/assets/39e2b203-c147-47c0-8406-d76eee132cdc" />
<img width="1002" height="859" alt="editR success" src="https://github.com/user-attachments/assets/a54415bd-b291-4260-9e89-8032817d2efa" />

## Setup

Install [R](https://cran.r-project.org/) and RStudio Desktop, then run this once in R:

```r
install.packages(c("BiocManager", "shiny", "gamlss", "magrittr", "dplyr", "tidyr",
                   "ggplot2", "cowplot", "gridExtra", "rmarkdown", "plotly",
                   "yaml", "openxlsx"))
BiocManager::install(c("sangerseqR", "Biostrings"))
```

## Usage

1. Download this repository. `editr_batch_app.R` must be in the same folder as `global.R`.
2. Open `editr_batch_app.R` in RStudio and click **Run App**.
3. Enter the folder that holds your `.ab1` files, or click **Browse**.
4. Enter the spacer (5'-3', no PAM). Tick the reverse complement box if the read is the opposite strand. If the setting looks wrong, the file is marked `FAILED` and **Notes** may suggest changing it. The app does not switch it for you.
5. Click **Analyse folder**.

The app runs on your own computer, so it can read your local folders.

## Output

Each folder that directly contains `.ab1` files gets its own workbook, named `<folder>_<spacer>_results.xlsx`. Running another spacer makes a new file. Running the same spacer again overwrites the earlier one (if it is open in Excel, a timestamped copy is saved).

| Sheet | Contents |
|---|---|
| Summary | One row per file: status, significant edits, notes |
| Editing | Percentages and p-values at each spacer position |
| Base info | Signal and noise statistics for each base |

Edits such as `C6>T 45.2%` are numbered along the spacer, 5' to 3'. For reverse complement reads, this differs from the original app, which numbers along the read.

| Status | Meaning |
|---|---|
| OK | No problems detected |
| CHECK | Many differences from the spacer, or a noisy read. Inspect it. |
| FAILED | Not analysed. The notes give the reason. |

## Different spacers in one folder

Add a `guides.csv` to that folder (see `guides_example.csv`). It overrides the spacer entered in the app, for that folder only, so list every file.

| Column | Meaning |
|---|---|
| file | File name, including `.ab1` |
| spacer | 5'-3', no PAM |
| revcomp | TRUE or FALSE |
| trim5, trim3 | Optional. Give both or leave both blank. |

Without them, the first 20 bases and positions with very low signal are removed automatically.

If the workbook covers more than one spacer, its name says `multiple_spacers`.

## Checking results

This add-on has not been formally validated. In informal checks, its results for the three files in `testfiles` matched the original EditR app and the reported values, and its results for some unpublished data also matched the original app.

## Citation and licence

Kluesner MG, Nedveck DA, Lahr WS, Garbe JR, Abrahante JE, Webber BR, Moriarity BS. EditR: A Method to Quantify Base Editing from Sanger Sequencing. *The CRISPR Journal*. 2018;1(3):239-250. https://doi.org/10.1089/crispr.2018.0014

EditR is licensed under the GNU General Public License v3. This add-on is shared under the same licence; see `LICENSE`.
