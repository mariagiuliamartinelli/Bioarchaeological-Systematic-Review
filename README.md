# Bioarchaeological Systematic Review Pipeline

An R framework designed for high-throughput data mining, multi-batch database auditing, and statistical analysis of osteological stress markers in non-adult populations from historical literature. 

## Overview

This repository contains the analytical pipeline developed for auditing and evaluating stress indicators in child and subadult skeletal collections as published in scientific literature. The framework consists of four sequential R scripts that ingest literature databases, execute statistical tests, run clustering algorithms, and generate publication-ready figures.

## Pipeline Architecture

The workflow is divided into four modular scripts:

1. **`01_analisi_descrittive.R` (Descriptive Analysis)**:
   - Evaluates the geographical distribution of publications (includes a bar chart and cropped European map).
   - Groups literature entries by major historical macro-periods (Pre-Roman → Post-Medieval).
   - Evaluates publication dates over time with a LOESS smoothing trend.
   - Computes frequencies and percentages of the 28 bioarchaeological stress indicators.
   - Summarizes settlement contexts (urban, non-urban, unspecified) and analytic methods (imaging, microscopy, chemistry, biomolecular).

2. **`02_analisi_indicatori.R` (Indicator Analysis & Visualizations)**:
   - Generates a **Bubble Chart** mapping indicator prevalence against the median sample size.
   - Computes a **Jaccard Co-occurrence Matrix** with hierarchical clustering to identify which markers are studied together.
   - Plots a study-by-indicator presence/absence matrix.
   - Compares indicator research patterns across countries using dot-matrix representations.
   - Traces temporal research trends by plotting indicator frequencies over publication intervals.

3. **`03_analisi_statistiche.R` (Statistical Tests & Inferential Analysis)**:
   - **Kruskal-Wallis tests**: Evaluates changes in the number of studied indicators over time (by interval) and historical periods.
   - **Wilcoxon Rank-Sum tests**: Compares sample sizes across settlement contexts (urban vs. non-urban).
   - **Spearman correlation**: Checks the association between publication year and the volume of studied stress indicators.
   - **Chi-Square ($\chi^2$) tests**: Investigates whether the top 5 most common stress markers significantly vary across historical macro-periods.
   - **Hierarchical Clustering (Ward's method)**: Profiles publications based on their indicator usage profiles.

4. **`04_analisi_cronologico.R` (Chronological Database Scorporation)**:
   - Parses complex, mixed-era temporal intervals (e.g., "300 BCE - 100 CE", "5 CE") using a robust time-interval parser.
   - Groups site entries by chronological categories.
   - Plots boxplots of non-adult percentages and overall sample sizes across historical periods.
   - Visualizes geo-chronological distribution maps of audited archaeological sites.

## Repository Structure

```
├── 01_analisi_descrittive.R
├── 02_analisi_indicatori.R
├── 03_analisi_statistiche.R
├── 04_analisi_cronologico.R
├── data/
│   ├── Review_stress_table_updated_esclusioni_fatte - DATABASE_INDICATORI.xlsx
│   └── Review_stress_table_updated_esclusioni_fatte - DATABASE_CRONOLOGICO_SCORPORATO.xlsx
└── README.md
```

## Getting Started

### Prerequisites

This pipeline utilizes the R package manager `pacman` to dynamically install and load dependencies. Ensure R is installed, then install `pacman` via R console:
```R
install.packages("pacman")
```
When run, the scripts will automatically load and configure:
- `readxl`, `dplyr`, `tidyr`, `stringr`, `forcats` (data import and wrangling)
- `ggplot2`, `ggrepel`, `scales`, `viridis` (visualization tools)
- `sf`, `rnaturalearth`, `rnaturalearthdata` (geospatial mapping)
- `vegan` (Jaccard distance and ecological statistics)

### Running the Pipeline

1. Clone this repository.
2. Open RStudio and load any of the four scripts. 
3. Opening the file in RStudio automatically configures the script's directory as the active working directory. If you are running the script from command-line R, make sure your working directory is set to this repository's root.
4. Execute the scripts in sequence (`01` through `04`) to generate figures and run inferential tests.

*Note: Clean, anonymized mock Excel files are provided in the `data/` directory so you can run and inspect the entire pipeline immediately.*

## Data Specifications

The pipeline ingests two Excel sheets inside the `data/` folder:

### 1. `DATABASE_INDICATORI.xlsx`
Represents publication-level records with 53 columns:
- `Dove osservato (paper)`: Citation name.
- `Sottopopolazioni escluse`: Flag (0/1) for filtered entries.
- Metadata: Publication year, Country, City, Chronology, Sample size, children count, adult count.
- Stress Indicators (columns 13–40, binary 0/1): Height/growth, Fractures, Harris lines, Cribra orbitalia, Porotic hyperostosis, Periostitis, LEH, Scurvy, Rickets, etc.
- Context and Methods: settlement context, sex-determination tools (morfology, aDNA, amelogenin), and analytical procedures (imaging, microscopy, chemical, biomolecular).

### 2. `DATABASE_CRONOLOGICO_SCORPORATO.xlsx`
Represents site/period-level records with 10 columns:
- `Dove_osservato`: Citation name.
- `Esclusi`: Flag (0/1) indicating site exclusion.
- `Periodo_cronologico`: Text string indicating temporal intervals (parsed automatically).
- `Sito` & `Paese`: Location details.
- Sample sizes: `Popolazione_Totale`, `Non_adulti`, `Adulti`.

## License

This project is licensed under the MIT License - see the LICENSE file for details.
