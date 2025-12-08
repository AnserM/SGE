# Soybean Genome Explorer

**Soybean Genome Explorer** consists of a **Snakemake pipeline** and an **R Shiny web application** to compare and visualize genomic data from whole-genome re-sequenced soybean accessions.  

---

## 🌾 Hosted Versions

- 🔗 **Soybean Deployment (SoyKB):**  
  Use this for querying the soybean 2912 WGRS dataset  
  👉 [https://soykb.org/SoybeanGenomeExplorer/)


## Features

### 🔄 Snakemake Pipeline
- Fully automated, reproducible genomic data processing.
- Configurable via `config/config.yaml`.
- Easily extends or adapts to new datasets.

### 📊 Shiny App
- Interactive exploration of processed soybean genomic data.
---

## Repository Structure

```text
SGE/
├── SGE_Pipeline.Snakefile             # Main Snakemake workflow
├── config/
│   └── config.yaml                    # Main configuration file
├── info_files/
│   ├── Soy2939_metadata_dr.txt        # Metadata of genotypes in Soy2939 dataset
│   ├── genotypes.csv                  # IDs of accessions in Soy2939 dataset
│   └── soybase_genome_annotation_v2.0_12-14-2022.txt  # Soybean gene annotations (Wm82.a2.v1)
├── scripts/                           # Custom scripts for the Snakemake pipeline
└── shiny_app/                         # R Shiny application
```

## Installation and Useage
1. Clone the repository
```bash
git clone git@github.com:AnserM/SGE.git
cd SGE
```
2. Set up a Conda environment

```bash
conda create -n sge_env snakemake pandas numpy
conda activate sge_env
```

3. Run the Snakemake pipeline locally
```bash
snakemake --cores 8 --snakefile SGE_Pipeline.Snakefile
```
or run the Snakemake pipeline on a SLURM cluster

```bash
snakemake \
  --executor cluster-generic \
  --cluster-generic-submit-cmd "sbatch --job-name={rule} --cpus-per-task={threads} --mem={resources.mem_mb}M --time=5:00:00 " \
  --jobs 20 \
  --latency-wait 180 \
  --snakefile SGE_Pipeline.Snakefile
```

4. Launch the Shiny App
Once the pipeline finishes, you can adjust the paths in shinyapp/app.R file and explore results interactively:

```text
shiny::runApp("shiny_app")
```

## Configuration
All parameters for the pipeline are defined in config/config.yaml.

Update paths to input data, reference genomes, and output directories before running.

## Requirements
1. Python 3.8+
2. Snakemake (≥ 7.0)
3. Pandas
4. Numpy
5. Paths to SnpEff and Beagle software
6. R 4.0+ with shiny and other dependencies.
7. Access to soybean genomic datasets and metadata.
