# Unified lncRNA catalog: comparison of lncRNA annotations

This directory contains analyses comparing human and mouse lncRNA catalogs with each other, with GENCODE and with the GENCODE CLS3 master tables.

## Contents

| Directory | Purpose | Species |
|---|---|---|
| [`catalog_comparison/`](catalog_comparison/) | Size and transcript support of each catalog | human, mouse |
| [`catalog_specificity/`](catalog_specificity/) | Catalog-specific versus shared intron chains | human |
| [`intron_chain_analysis/`](intron_chain_analysis/) | Targeting and detection of catalog intron chains | human, mouse |
| [`heatmap/`](heatmap/) | Pairwise overlap of loci between catalogs | human |
| [`upSet_plot/`](upSet_plot/) | Consensus loci shared among catalogs | human |
| [`data/`](data/) | Input catalogs, master table files and additional data | human, mouse |
| [`utils/`](utils/) | Helper scripts used by the analyses, including `tmerge`, `buildLoci.pl` and `extract.gtf.tags.sh` | |

## Requirements

* Linux with Bash, Perl, Python 3, `awk`, `bc` and `wget`
* [bedtools](https://bedtools.readthedocs.io/) v2.30.0, available on `PATH`
* [gffcompare](https://github.com/gpertea/gffcompare) v0.12.9, available on `PATH`
* R and RStudio, with packages `pacman`, `ggplot2`, `scales`, `dplyr`, `tidyr`, `ggrepel`, `ggh4x`
* For `upSet_plot` only: `gawk` and the Python packages `pandas`, `networkx`, `upsetplot`, `matplotlib`

## How to run

1. Clone the repository.
2. From this directory, run `./download_data.sh` to fetch the files too large for GitHub.
3. Open and run the R Notebook (`.Rmd`) of interest.

The analyses are independent of one another. Precomputed plot inputs are provided as `.tsv` files for `catalog_comparison`, `intron_chain_analysis` and `heatmap`, so their plotting sections can be run without repeating the processing steps.

## Data

| Location | Content |
|---|---|
| `data/H_catalogs/`, `data/M_catalogs/` | Human (hg38) and mouse (mm10) annotations: lncRNA catalogs, GENCODE, small RNAs, enhancers and other regions |
| `data/masterTable/` | CLS3 target designs and metadata; master tables are downloaded from [Zenodo](https://zenodo.org/records/15004659) |
| `data/additional/` | CAGE peaks, polyA signals, recount3 introns, GENCODE v47 and vM36, chromosome sizes (mostly downloaded) |

---

## Analyses

### 1. `catalog_comparison/`

`H_catalog_comparison.Rmd` and `M_catalog_comparison.Rmd` compare catalogs by number of loci, isoforms per locus, full-length support (CAGE peaks and polyA signals) and recount3 intron support.

**Output:** `H_catalog_comparison.pdf`, `M_catalog_comparison.pdf`. Each catalog is placed by its number of loci (x-axis) and proportion of full-length supported transcripts (y-axis). Point size reflects isoforms per locus, and pie charts show recount3 support.

### 2. `catalog_specificity/`

`catalog_specificity.Rmd` merges transcripts into non-redundant intron chains and determines which are specific to one catalog and which are shared, split by detection in CLS3.

**Output:** `catalog_specificity_plot.pdf`.

### 3. `intron_chain_analysis/`

`H_intron_chain_analysis.Rmd` and `M_intron_chain_analysis.Rmd` count the intron chains in each catalog that were targeted, detected in CLS3, present in GENCODE (v47 or vM36) or not detected, and assess their recount3 support. Long non-coding catalogs, small non-coding RNAs, putative regions and enhancers are included.

**Output:** `H_intron_chain_analysis.pdf`, `M_intron_chain_analysis.pdf`.

### 4. `heatmap/`

`heatmap.Rmd` builds loci for each catalog and compares them pairwise on the same strand. Two loci are counted as overlapping when either one is fully covered by the other.

**Output:** `heatmap.pdf`, showing the proportion of loci in one catalog that overlap loci in another.

### 5. `upSet_plot/`

Groups genes from different catalogs into consensus loci based on exon overlap on the same strand (at least 95% of the shorter gene), then shows how these loci are shared.

* `README.sh`: record of the commands used to prepare the inputs and run both scripts.
* `build_consensus_upset_matrix.refrmtd.py`: builds the presence/absence matrix.
* `generate_upset_plot.trimm.sort.size.bars.py`: draws the UpSet plot. Set-size bars show gene counts per catalog, while intersection bars count consensus loci, so the two do not add up.

Unlike the other analyses, this one is not a notebook.
