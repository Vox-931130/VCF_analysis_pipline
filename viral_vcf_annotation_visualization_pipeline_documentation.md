# 🧬 Viral VCF Annotation & Visualization Pipeline

This repository provides an automated bioinformatics pipeline specifically designed for viral genome variant analysis. By integrating custom GFF3 viral protein coordinate tagging, automated SnpEff database construction and variant effect prediction, cross-sample variant statistics aggregation, and Plotly-based interactive genomic variant density heatmaps, this workflow enables researchers to generate functionally annotated VCFs and multi-dimensional visual reports directly from raw VCF files with a single command.

## 📋 Table of Contents

* [Pipeline Architecture](#-pipeline-architecture)
* [Project Directory Structure](#-project-directory-structure)
* [Prerequisites & Dependencies](#-prerequisites--dependencies)
* [Configuration (`contig.sh`)](#-configuration-contigsh)
* [Quick Start & Usage](#-quick-start--usage)
* [Output Description](#-output-description)
* [Module Scripts Overview](#-module-scripts-overview)

## 🔄 Pipeline Architecture

When the master controller script is executed, the pipeline sequentially runs the following five core steps:

```mermaid
graph TD
    A[01_Sample_VCF Raw Variants & 02_Reference FASTA/GFF3] --> B(Step 1: env_check.sh Environment & File Validation)
    B --> C(Step 2: gff_annotate.sh Tag VIRAL_PROTEIN via GFF3 CDS)
    C --> D(Step 3: snpeff.sh Build SnpEff DB & Effect Prediction)
    D --> E(Step 4: variant_stats.sh Aggregate Variant Rates & Impact Summary)
    E --> F(Step 5: plot_heatmap.py Plot Gene Track & Variant Density Heatmap)
    F --> G[Annotated VCFs, TSV Summary, HTML Reports & Execution Logs]
```

1. **Environment & Dependency Validation (`env_check.sh`)**: Verifies the availability of `java`, `python3`, `gzip`, SnpEff executable/config files, required Python libraries (`numpy`, `pandas`, `plotly`), and input files, while logging tool versions.
2. **GFF3 Viral Protein Coordinate Annotation (`gff_annotate.sh`)**: Parses `CDS` features from the reference GFF3 file, maps variant coordinates, and appends `VIRAL_PROTEIN=<protein_name>` to the VCF `INFO` field.
3. **SnpEff Database Build & Effect Prediction (`snpeff.sh`)**: Automatically imports the reference genome and GFF3 into the SnpEff directory, updates `snpEff.config`, builds a custom viral database, and predicts variant impacts (`HIGH`, `MODERATE`, `LOW`, `MODIFIER`) alongside per-sample HTML summary reports.
4. **Variant Statistics Aggregation (`variant_stats.sh`)**: Calculates reference genome length, total variant sites per sample, variant occurrence rate (Variant Rate), and impact severity distributions, exporting them into a standardized TSV table.
5. **Cross-Sample Variant Density Heatmap (`plot_heatmap.py`)**: Combines GFF3 gene structure tracks with sliding-window variant counts to generate an interactive HTML genomic variant density heatmap supporting hover inspection.

## 📁 Project Directory Structure

Upon running the master script, the pipeline automatically creates and maintains the following standardized directory layout (all core scripts reside in `05_Code/` by default):

```text
Project_Root/
├── 01_Sample_VCF/                    # [Input] Sample VCF files to analyze (.vcf / .vcf.gz)
├── 02_Reference/                     # [Input] Viral reference genome (.fa/.fasta/.fna) & annotation (.gff/.gff3)
├── 03_Output_Annotated_VCF/          # [Output] Final VCFs annotated with VIRAL_PROTEIN & SnpEff (*_annotated.vcf)
├── 04_Output_Reports/                # [Output] Statistical summaries & interactive visual reports
│   ├── snpeff_html/                  #          Per-sample SnpEff HTML summary reports (*_snpeff_summary.html)
│   ├── vcf_summary_report.tsv        #          Cross-sample summary table of variant counts, rates & impacts
│   └── universal_genome_heatmap.html #          Interactive multi-sample variant density & gene track heatmap
├── 05_Code/                          # [Scripts] Core automated pipeline scripts
│   ├── main.sh (or main_2.sh)        #          Master controller script
│   ├── contig.sh                     #          Global directory paths & analysis parameters configuration
│   ├── env_check.sh                  #          Environment, tool, Python package & input validation script
│   ├── gff_annotate.sh               #          GFF3 CDS viral protein coordinate tagging module
│   ├── snpeff.sh                     #          SnpEff database builder & variant effect prediction module
│   ├── variant_stats.sh              #          VCF variant statistics summary module
│   ├── plot_heatmap.py               #          Plotly gene track & variant density heatmap generator
│   └── record.sh                     #          Shared logging utility for standardized console & file logs
├── 06_Record/                        # [Logs] Execution logs & version tracking
│   ├── pipeline_execution.log        #          Complete pipeline execution and debugging log
│   └── tools_version.txt             #          Version snapshot of Java, SnpEff, and Python libraries
├── snpEff/                           # [Tool] SnpEff directory (must contain snpEff.jar & snpEff.config)
└── .tmp_vcf_pipeline/                # [Temp] Temporary working directory (auto-removed upon successful run)
```

## 🛠 Prerequisites & Dependencies

### 1. System & Command-Line Tools
* **Java (JRE/JDK 8 or higher)**: Required to run SnpEff.
* **Python 3**: Required to run the genomic variant density heatmap script.
* **gzip / zcat**: Required to process compressed `.vcf.gz` input files.

### 2. Required Python Packages
Ensure the following data processing and visualization libraries are installed in your Python environment:

```bash
pip install numpy pandas plotly
```

### 3. SnpEff Setup
* Place the extracted `snpEff/` folder in the project root directory (`Project_Root/snpEff/`), ensuring it contains both `snpEff.jar` and `snpEff.config` (if stored elsewhere, update `SNPEFF_DIR` in `05_Code/contig.sh`).

## ⚙️ Configuration (`contig.sh`)

All directory paths and analysis parameters are centrally managed in `05_Code/contig.sh`. Customize the following key variables as needed:

| Parameter | Default Value | Description |
| :--- | :--- | :--- |
| `SNPEFF_DB_NAME` | `"my_virus"` | Name of the custom viral database automatically built by SnpEff. |
| `SNPEFF_GENOME_DESC` | `"Custom Virus"` | Genome description string written into `snpEff.config`. |
| `HEATMAP_WINDOW_SIZE` | `1000` | Sliding window size (in bp) for the genomic variant density heatmap. |
| `SNPEFF_DIR` | `$BASE_DIR/snpEff` | Directory path where SnpEff (`snpEff.jar`) is located. |

## 🚀 Quick Start & Usage

### Step 1: Prepare Input & Reference Files
1. Place your sample VCF files (`.vcf` or `.vcf.gz`) into `01_Sample_VCF/`.
2. Place your viral reference genome (`.fa` / `.fasta`) and corresponding annotation file (`.gff3`) into `02_Reference/`.

### Step 2: Execute the Automated Pipeline
Run the master script from the project root directory (use `main.sh` or `main_2.sh` depending on your filename):

```bash
bash 05_Code/main_2.sh
```

> **💡 Troubleshooting Tip**: If the pipeline encounters an error and exits prematurely, `.tmp_vcf_pipeline/` is preserved for inspection, and detailed error messages are recorded in `06_Record/pipeline_execution.log`.

## 📊 Output Description

Once execution completes, all key outputs are organized in the following locations:

1. **Final Annotated VCFs (`03_Output_Annotated_VCF/<sample_name>_annotated.vcf`)**:
   * Retains original variant records while adding the GFF3-mapped `VIRAL_PROTEIN` tag and SnpEff's `ANN` functional effect/amino acid change annotations to the `INFO` column.
2. **Cross-Sample Variant Summary Table (`04_Output_Reports/vcf_summary_report.tsv`)**:
   * Contains columns: `Sample`, `VCF_File`, `Genome_Length`, `Variant_Sites`, `Variant_Rate` (1 variant every *X* bases), `HIGH_Impact`, `MODERATE_Impact`, `LOW_Impact`, and `MODIFIER_Impact`.
3. **Interactive Genomic Variant Density Heatmap (`04_Output_Reports/universal_genome_heatmap.html`)**:
   * Features an upper track displaying viral gene/CDS structures parsed from GFF3 and a lower heatmap illustrating variant counts per genomic window across samples. Open in any web browser for interactive zooming and hover tooltips.
4. **Per-Sample SnpEff HTML Reports (`04_Output_Reports/snpeff_html/<sample_name>_snpeff_summary.html`)**:
   * Detailed visual breakdowns of base substitutions (Ts/Tv), variant distribution by genomic region (exons, intergenic, etc.), and codon changes.

## 🧩 Module Scripts Overview

| Script | Role | Standalone Execution Syntax |
| :--- | :--- | :--- |
| `main_2.sh` | Master controller orchestrating validation, annotation, stats, and plotting | `bash 05_Code/main_2.sh` |
| `contig.sh` | Centralized configuration for directory paths, logs, and parameters | Sourced internally by other scripts |
| `record.sh` | Provides standardized logging functions (`log_message`, `log_section`) | Sourced internally by other scripts |
| `env_check.sh` | Validates CLI tools, Python packages, SnpEff files, and input data | `bash 05_Code/env_check.sh` |
| `gff_annotate.sh` | Parses GFF3 CDS features and tags `VIRAL_PROTEIN` in VCFs | `bash 05_Code/gff_annotate.sh` |
| `snpeff.sh` | Builds custom SnpEff viral database and runs variant effect prediction | `bash 05_Code/snpeff.sh` |
| `variant_stats.sh` | Computes genome length, variant rates, and outputs the TSV summary | `bash 05_Code/variant_stats.sh` |
| `plot_heatmap.py` | Generates the interactive HTML gene track and variant density heatmap | `python3 05_Code/plot_heatmap.py --window-size 1000` |