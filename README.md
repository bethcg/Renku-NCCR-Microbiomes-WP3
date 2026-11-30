# Reproducible wheat rhizosphere microbiome (NCCR Microbiomes)

A small, real, end-to-end R project for a 15-minute Renku demo aimed at reproducing the core result of a
wheat-rhizosphere propagation experiment and showing how Renku makes that result
reproducible and shareable: **code + data + environment + compute in one place.**

> **The story in one line:** the biology here is *reproducible* (4 replicates
> per group cluster tightly, communities assemble the same way each cycle) — and
> Renku makes the *analysis of it* just as reproducible. One click, same figure,
> anywhere.

## What it does

1. `analysis/00_get_data.R`: stages the raw ASV count table, taxonomy and
   sample metadata from the mounted Zenodo data connector into `data/`.
2. `analysis/01_build_phyloseq.R`: builds a filtered `phyloseq` object from the
   ASV count table, taxonomy and sample metadata.
3. `analysis/02_diversity_ordination.R`: computes alpha diversity and a
   Bray-Curtis PCoA and writes the figure below to `outputs/`.

![expected output](outputs/expected_figure.png)

*Left:* Shannon diversity collapses from diverse soil, through a seed-borne
bottleneck, to a stable propagated community. *Right:* Bray-Curtis PCoA — tight
replicate clusters (reproducibility) tracing the assembly trajectory
(PCo1 41.4%, PCo2 14.4%). This is exactly the figure the three scripts produce.

## Data

Garrido-Sanz & Keel, *Sequential propagation of a reproducible wheat rhizosphere
microbiome* (Keel lab, UNIL).
Zenodo **10.5281/zenodo.14514438** · CC-BY-4.0. See `data/README.md`.

## Run it on RenkuLab

The project has three launchers:

| Launcher | Use it for |
|---|---|
| **RStudio – analysis** | the tutorial: run the scripts step by step in RStudio |
| **Run pipeline (job)** | one click: runs the whole Snakemake pipeline without opening a session |
| **Dashboard (app)** | interactive web dashboard of the same analysis (see below) |

**In RStudio**, in the R console:

```r
setwd("Renku-NCCR-Microbiomes-WP3")   # RStudio starts one folder above the project

source("analysis/00_get_data.R")
source("analysis/01_build_phyloseq.R")
source("analysis/02_diversity_ordination.R")
```

The figure appears in `outputs/`. Or run the whole pipeline in the RStudio terminal:

```bash
cd Renku-NCCR-Microbiomes-WP3
snakemake --cores 1
```

Snakemake runs the whole DAG, including the data-staging step, and only re-runs a step when its inputs change.

`data/` and `outputs/` are not committed to git on purpose. To keep results, attach a
data connector with write access and copy `outputs/` there.

## Environment

`environment.yml` is the single source of truth for dependencies: R plus every
CRAN/Bioconductor package the analysis imports (`phyloseq`, `data.table`,
`tibble`, `dplyr`, `ggplot2`, `patchwork`) and Snakemake, **pinned to exact
versions**. The RStudio launcher is built from it, so the environment is
identical on a laptop, in CI and on RenkuLab.

> After changing `environment.yml`, **rebuild the RStudio launcher's environment**
> in Renku: Renku does not rebuild automatically, and the session keeps using the old image.

## Run it locally

```bash
conda env create -f environment.yml && conda activate renku-wp3-demo
```

Place the Zenodo record next to the project, in a folder named like the data connector
(`../assessing-rhizosphere-communit-doi-10.5281-zenodo.14514438/dgarrs/RhizCom-v2.0.0.zip`),
then run the three `source()` calls or `snakemake --cores 1`.

## Dashboard

`dashboard/` is a Streamlit app showing the same diversity and ordination interactively.
Renku builds it as an app from that folder (`dashboard/requirements.txt`, started by
`dashboard/Procfile`). It downloads the three input files itself (GitHub mirror of the
Zenodo record), so it needs no data connector. Run it yourself with:

```bash
pip install -r dashboard/requirements.txt
streamlit run dashboard/microbiome_app.py
```

The dashboard computes the PCoA in Python (classical MDS); it shows PCo1 41.0% / PCo2 14.3%,
slightly different from the R pipeline's 41.4% / 14.4% because the two handle negative
eigenvalues differently. The biology (groups, trajectory, clustering) is the same.

## Checks

`.github/workflows/ci.yml` reproduces the pipeline on every push (Zenodo data staged like the
data connector, environment from `environment.yml`) and checks that the dashboard starts.

## Layout

```
├── analysis/
│   ├── 00_get_data.R              # unzips the data connector into data/
│   ├── 01_build_phyloseq.R        # data -> filtered phyloseq object
│   └── 02_diversity_ordination.R  # alpha + beta diversity -> figure
├── dashboard/                     # Streamlit app (Renku app launcher builds this folder)
├── data/                          # staged input files (git-ignored)
├── outputs/                       # figures & tables land here (git-ignored)
├── environment.yml                # pinned conda dependency spec (source of truth)
├── Snakefile                      # reproducible pipeline
└── README.md
```

## Attribution

Data © the original authors, reused under CC-BY-4.0 (Zenodo 10.5281/zenodo.14514438).
This demo scaffold is provided for teaching Renku within NCCR Microbiomes.
