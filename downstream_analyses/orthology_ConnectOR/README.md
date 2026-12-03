# Orthology assessment of human and mouse lncRNAs (ConnectOR)

This directory contains the analyses of human–mouse lncRNA orthology predicted with [ConnectOR](https://github.com/cobRNA/ConnectOR-optimized). Predictions were generated for two annotation sets, which are compared throughout:

| Annotation set | Human       | Mouse        | Assemblies |
| -------------- | ----------- | ------------ | ---------- |
| Targeted       | GENCODE v27 | GENCODE vM16 | hg38, mm10 |
| Expanded       | GENCODE v47 | GENCODE vM36 | hg38, mm39 |

## Contents

| Directory                                                   | Purpose                                                                 |
| ----------------------------------------------------------- | ----------------------------------------------------------------------- |
| [`connectOR_output/`](connectOR_output/)                   | ConnectOR results and configuration files; input for the other analyses |
| [`connectOR_stats/`](connectOR_stats/)                     | Liftover and orthology class statistics                                 |
| [`connectOR_vs_Liftoff/`](connectOR_vs_Liftoff/)           | Comparison of ConnectOR orthologs with LiftOff mappings                 |
| [`disease_related_orthologs/`](disease_related_orthologs/) | Overlap of orthologs with disease-associated lncRNAs                    |

Keep the four directories side by side: the analysis notebooks read the ConnectOR tables through relative paths (`../connectOR_output/`).

## Requirements

* Linux (Ubuntu 22.04+ recommended)
* R and RStudio, to run the R Notebooks
* R packages: `pacman`, `dplyr`, `tidyr`, `scales`, `stringr`, `ggplot2`
* Command-line tools: `wget`, `awk`, `perl`, `bc`
* UCSC `liftOver` (for `connectOR_stats` only); set its path in the notebook before running

---

## 1. `connectOR_output/`

Output of two independent ConnectOR runs, one per annotation set. Only main chromosomes were considered, excluding `chrM`.

| File                               | Direction      | Annotation set |
| ---------------------------------- | -------------- | -------------- |
| `orthology.table.hg38tomm10.tsv` | human → mouse | Targeted       |
| `orthology.table.mm10tohg38.tsv` | mouse → human | Targeted       |
| `orthology.table.hg38tomm39.tsv` | human → mouse | Expanded       |
| `orthology.table.mm39tohg38.tsv` | mouse → human | Expanded       |

Configuration files:

* `dictionaries.json`: links to the required chain files.
* `config_content_for_v27-vM16_analysis` and `config_content_for_v47-vM36_analysis`: snapshots of the ConnectOR `config` file used for each run. Update the paths in the `annotation` column before reuse.

## 2. `connectOR_stats/`

Compares the two ConnectOR runs in both directions. `connector_stats.Rmd` processes the data and produces `connector_stats.pdf`. A visually edited version, `edited_connector_stats.pdf`, was used in the manuscript.

**Figure.** Stacked bar plots of orthology predictions for lncRNA genes in the targeted and expanded annotations. The first bar shows the proportion of genes successfully lifted to the target genome (dark blue) or not lifted (light blue). The second bar divides the lifted genes into orthology classes. Gene counts are shown on the plot, and in the edited version pink brackets mark the total number of orthologous genes recovered.

| Class        | Colour | Meaning                                                                     |
| ------------ | ------ | --------------------------------------------------------------------------- |
| one-to-one   | teal   | Single ortholog in each species                                             |
| one-to-half  | sage   | One-way (species-specific) prediction, not confirmed by reciprocal mapping  |
| one-to-many  | olive  | One gene with several orthologs                                             |
| many-to-many | yellow | Several genes matched to several genes                                      |
| one-to-none  | grey   | Lifted, but overlapping no annotated gene in the target genome (intergenic) |

## 3. `connectOR_vs_Liftoff/`

Compares ConnectOR lncRNA orthologs with LiftOff gene mappings for the expanded annotation set. `connector_vs_liftoff.Rmd` handles the analysis and visualization, and produces four heatmaps used in the manuscript.

Inputs:

* ConnectOR results at the default threshold (`../connectOR_output/`).
* ConnectOR results at a lower threshold of 0.05 (`connectOR_output_005_threshold/`).
* LiftOff mappings (`liftoff_output/`): human → mouse, mouse → human, reciprocal one-to-one and human → primates.

**Figures.** Heatmaps showing the proportion of genes shared between each pair of gene sets:

| File                              | Genes compared | Orthology classes |
| --------------------------------- | -------------- | ----------------- |
| `Human_lncRNA_heatmap.pdf`      | human          | all               |
| `Mouse_lncRNA_heatmap.pdf`      | mouse          | all               |
| `Human_lncRNA_heatmap_1to1.pdf` | human          | one-to-one only   |
| `Mouse_lncRNA_heatmap_1to1.pdf` | mouse          | one-to-one only   |

## 4. `disease_related_orthologs/`

Measures the overlap between human lncRNAs with mouse orthologs and disease-associated lncRNAs from three databases: Cancer lncRNA Census 3 (CLC3), LncBook 2.0 and LncRNADisease 3.0. `disease_related_orthologs.Rmd` produces `disease_orthologs_plot.pdf`; the edited version used in the manuscript is `edited_disease_orthologs_plot.pdf`.

See the [dedicated README](disease_related_orthologs/README.md) for how each database was downloaded and formatted.

**Figure.** Stacked bar plots, in the style of a Venn diagram, for the targeted and expanded annotation sets, shown for each database and their non-redundant union (Combined). Disease associations are restricted to lncRNA genes present in both v27 and v47. Each bar has three components:

* **dark blue:** lncRNA orthologs without a disease association;
* **green:** disease-associated lncRNAs with a mouse ortholog;
* **light green:** disease-associated lncRNAs without a mouse ortholog.

For example, in the Combined panel for the expanded annotation set, 9,153 human lncRNA genes have mouse orthologs. Of the 3,075 lncRNAs associated with disease in at least one database, 1,206 have a mouse ortholog.
