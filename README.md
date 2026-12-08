# Quantifying replication dynamics and physiological changes in bacteria with ectopic origins

Analysis code, processed data, figures and tables for the manuscript

> [Pflug et al., *Quantifying replication dynamics and physiological changes in bacteria with ectopic origins*](https://www.biorxiv.org/content/10.64898/2026.12.02.770965)

The study measures DNA replication in *E. coli* MG1655 and the ectopic-origin
mutants JD1181 (*+oriX*), JD1203 (*+oriX -tus*), RCe504 (*+oriZ*) and RCe567
(*+oriZ -tus*) by marker frequency analysis (MFA-seq) and RNA-seq. Fork
velocities and replication stalls are inferred with
[VeloGP](https://github.com/oist/VeloGP). Raw reads were processed with
[MFASeqPipeline](https://github.com/oist/MFASeqPipeline), which also runs VeloGP.
The R notebooks in `notebooks/` read the pipeline output in `data/` and produce
every figure and table in the manuscript.

The raw MFA-seq and RNA-seq data has been deposited into DDBJ BioProject PRJDB46240,
runs DRR1293222–DRR1293297. *This project will be made public upon publication of the
manuscript.* Processed versions of this data are located in `data/results/`, see below.

## Repository layout

| Directory | Contents |
|---|---|
| `notebooks/` | R Markdown notebooks (and two Jupyter notebooks) that produce the figures in `plots/` and tables in `tables/`. Run them from inside `notebooks/` (they use paths like `../data`). |
| `data/meta/` | Reference genomes and annotations (*E. coli* `GCA_000005845.2`, plus ERCC spike-ins; *V. cholerae* `GCF_900205735.1` and derived genomes), `origins.bed` (oriC/oriX/oriZ and *ter* sites), `ter_approach.bed`, `highly_expressed.gff`, RegulonDB operons, and one `growthrates.tab` per dataset (sample → growth rate in 1/h, which VeloGP takes as input). |
| `data/results/<dataset>/` | MFASeqPipeline output per sample: mapping stats (`*.stats`), mappability masks, 1 kb abundance profiles (`*.abd.w1000bp.gz`), VeloGP fits (`*.velogp.m1-0.2.{abd,vt,vx}.gz`, logs, and `.pkl` model objects for LB_2023 and M9_2025), VeloMix fits (`*.velomix.*`), and RNA-seq gene counts (`*.genecounts.*`). |
| `data/chi.bio/` | Raw Chi.Bio turbidostat logs for the four continuous-culture runs (M9+MOPS and P-limited M9+MOPS, two replicates each), with a `Growthrates.Rmd` per run that estimates growth rates from the OD zig-zags. The growth rates at the sampling time go into `data/meta/M9_2025/growthrates.tab`. |
| `data/summary/` | `VT.cycle.rd`: v(t) summarised over the cell cycle. Written by `velogp-results.Rmd`, read by `rnr-model.Rmd`. |
| `plots/` | Figure panels (PDF). Subdirectories `huang23/`, `skovgaard25/` and `simulation/` hold supplementary figures for those datasets. `*.af` files are Affinity Designer sources for the hand-drawn panels (`genomes`, `rnr-model-diagram`, `velogp-workflow`). |
| `tables/` | LaTeX tables included in the manuscript, plus `rnaseq-classify-genes.tsv` (per-gene dosage classification). |
| `recipes/` | MFASeqPipeline (`arubaito`) project files that produced `data/results`. See [Re-running the pipeline](#re-running-the-pipeline). |
| `scripts/` | `simulate-abundance.py` (synthetic MFA profiles for testing VeloGP, used by `recipes/simulation.yaml`), and `build-mch1-genome.py` (builds the fused-chromosome *V. cholerae* MCH1 reference in `data/meta/`). |
| `ddbj/` | DDBJ submission metadata (BioSample/DRA XML, `samples.tsv` mapping libraries → BioSamples → FASTQ files, FASTQ md5 sums) and the R script that generated them. |
| `rsync-data.sh` | Copies pipeline output from the cluster into `data/` (`./rsync-data.sh <host>`). Shows how cluster paths map to this repository. |

## Datasets

| Dataset (`data/results/…`) | Description | Source | Recipe |
|---|---|---|---|
| `LB_2023` | Batch culture in LB at 17 °C and 37 °C. WT and the four ectopic-origin mutants, 3 exponential replicates + 1 stationary reference each. Also RNA-seq (37 °C, WT/+oriX/+oriZ, 3 replicates, ERCC spike-ins). | This study (PRJDB46240) | `ectopic.yaml` |
| `M9_2025` | WT, +oriZ and +oriZ -tus in three conditions: batch M9+Tris (`M9T_B*`), continuous culture in M9+MOPS (`M9M_C*`) and in P-restricted M9+MOPS (`M9P_C*`). `*E` = exponential, `*S` = stationary reference. | This study (PRJDB46240) | `ectopic.yaml` |
| `DB_2022` | WT MG1655 in LB at 17, 22, 27, 32 and 37 °C. | Bhat et al. 2022, PRJNA772106 | `bhat22.yaml` |
| `Huang2023` | *V. cholerae* WT and MCH1 (single fused chromosome), LB and M9. | Huang et al. 2023, PRJNA919081 | `huang23.yaml` |
| `Skovgaard2025` | *E. coli* oriC/oriX/oriZ strains (plus nrdR, dnaA mutants) in several carbon sources. No stationary references. | Skovgaard et al. 2025, PRJEB86591 | `skovgaard25.yaml` |
| `Simulation` | Synthetic abundance profiles (1 or 2 origins, 5 v(t) shapes, 10 delay sites, 3 replicates) used to validate VeloGP. | `scripts/simulate-abundance.py` | `simulation.yaml` |

`data/meta/LB_Dimude2018/growthrates.tab` holds growth rates for the Dimude et al.
2018 data. That dataset has no results here and no notebook uses it.

## Notebooks

| Notebook | Purpose | Main outputs |
|---|---|---|
| `velogp-results.Rmd` | Core VeloGP analysis of LB_2023, M9_2025 and DB_2022: C period, v₀, v(t), forks per volume, stalls at rRNA/*ter*. Writes `data/summary/VT.cycle.rd`. Excludes one outlier sample (P-restricted, +oriZ, replicate 2). | Fig. 1B, Fig. 2B–C, Fig. 4A, Tables 1–2, most SI figures and tables |
| `velogp-ter-approach.Rmd` | Observed vs. fitted abundance on the approach to the first head-on *ter* site. Generates `data/meta/ter_approach.bed`, used by the second VeloGP run. | Fig. 4B–C |
| `rnr-model.Rmd` | Kinetic RNR/DNA-polymerase model of dNTP competition, fitted to v(t) vs. forks per volume. | Fig. 3B–C, SI table of RNR parameters |
| `rnaseq-results.Rmd` | Differential expression vs. WT, expression vs. DNA dosage, GO/pathway enrichment. | Fig. 5A–B, SI tables (chemotaxis, pathways, GO), SI DNA abundance-ratio figure |
| `rnaseq-classify.Rmd` | Per-gene dosage-response model (dosage-proportional/buffered/opposite/regulated). | Fig. 5C, `rnaseq-classify-*.tex/.tsv` |
| `rnaseq-ercc.Rmd` | Absolute mRNA quantification with ERCC spike-ins. | `plots/rnaseq-ercc-*.pdf`. Exploratory, not in the manuscript. |
| `velomix-results.Rmd` | VeloMix (stochastic firing/stall mixture model) results. | SI VeloMix table and figure |
| `velogp-results-simulation.Rmd` | VeloGP on simulated data vs. ground truth. | SI simulation figure |
| `velogp-results-huang23.Rmd` | VeloGP on *V. cholerae* (Huang 2023). | SI figure + table |
| `velogp-results-skovgard25.Rmd` | VeloGP on Skovgaard 2025 data. | SI figure + table |
| `seq-stats.Rmd` | Sequencing/mapping statistics. | Summary table in notebook output |
| `velogp_illustration.ipynb` | Toy VeloGP model for the schematic in Fig. 1A. Imports `velogp`, so run it from a VeloGP checkout. | Abundance and v(t)/g(x) sketches used in `velogp-workflow.pdf` |
| `vibrio_rrninversion.ipynb` | Shows the rRNA-mediated inversion around oriCI in the Huang 2023 WT strain, which motivated the `GCF_900205735.1_rrninversion` reference. | Notebook output |

## Main figures

| Figure | Panel → file | Produced by |
|---|---|---|
| **1** The VeloGP algorithm | A `velogp-workflow.pdf` | Drawn by hand (`velogp-workflow.af`), sketches from `velogp_illustration.ipynb` |
| | B `velogp-vt-bhat2022.pdf` | `velogp-results.Rmd` (DB_2022) |
| **Table 1** Replication timing | `tables/velogp.tex` | `velogp-results.Rmd` |
| **2** Replication timing and v(t) in ectopic-origin mutants | A `genomes.pdf` | Drawn by hand (`genomes.af`) |
| | B `velogp-C_v0_vs_T.pdf` | `velogp-results.Rmd` (LB_2023, with DB_2022 WT for comparison) |
| | C `velogp-vt.pdf` | `velogp-results.Rmd` (LB_2023) |
| **3** dNTP pool, RNR activity and fork velocity | A `rnr-model-diagram.pdf` | Drawn by hand (`rnr-model-diagram.af`) |
| | B `rnr-model-example.pdf`, C `rnr-model-v_vs_r.pdf` | `rnr-model.Rmd` (needs `data/summary/VT.cycle.rd`) |
| **4** Stalls at rRNA genes and *ter* sites | A `velogp-rrna-circ.pdf` | `velogp-results.Rmd` |
| | B `velogp-ter-approach.pdf`, C `velogp-ter-approach-g.pdf` | `velogp-ter-approach.Rmd` |
| **Table 2** *ter* blocking probabilities | `tables/velogp-ter-pblock.tex` | `velogp-results.Rmd` |
| **5** Dosage-dependent gene expression | A `rnaseq-de.pdf`, B `rnaseq-corr.pdf` | `rnaseq-results.Rmd` |
| | C `rnaseq-classify-classes.pdf` | `rnaseq-classify.Rmd` |

The supplementary figures and tables use files of the same names in `plots/`
and `tables/`, in the subdirectories `plots/{huang23,skovgaard25,simulation}`
and `tables/{huang23,skovgaard25}`.

## Reproducing the analysis

1. **Notebooks only (the usual case).** Everything the notebooks need is in
   `data/`. Open a notebook in RStudio with `notebooks/` as the working
   directory and knit it. Required R packages include tidyverse, patchwork,
   ggpubr, ggh4x, gtools, kableExtra, ggborderline, ggnewscale and edgeR. Run
   `velogp-results.Rmd` before `rnr-model.Rmd`.
2. **Growth rates of the continuous cultures.** Knit
   `data/chi.bio/<run>/Growthrates.Rmd` inside its run directory. The last
   table ("Growth rate estimate at sampling time") gives the values in
   `data/meta/M9_2025/growthrates.tab`.
3. **From raw reads.** See [Re-running the pipeline](#re-running-the-pipeline).

## Re-running the pipeline

The contents of `data/results/` were produced by the recipes in `recipes/` with
[MFASeqPipeline](https://github.com/oist/MFASeqPipeline). To re-run them,
install MFASeqPipeline as described in its README. That provides the
`arubaito` command and a conda environment with all the tools it uses.

The recipes record the paths used on the original cluster. Run the commands
below from the repository root. `project_dir=$PWD/data` redirects all input and
output to `data/`, and `tmp_base_dir` sets the scratch directory.

LB_2023 and M9_2025 (`ectopic.yaml`):

```bash
arubaito recipes/ectopic.yaml genome stationary exponential ter_approach rna project_dir=$PWD/data tmp_base_dir=/tmp
```

DB_2022 (`bhat22.yaml`):

```bash
arubaito recipes/bhat22.yaml genome stationary exponential project_dir=$PWD/data tmp_base_dir=/tmp
```

Huang2023 (`huang23.yaml`):

```bash
arubaito recipes/huang23.yaml genome stationary exponential project_dir=$PWD/data tmp_base_dir=/tmp
```

Skovgaard2025 (`skovgaard25.yaml`):

```bash
arubaito recipes/skovgaard25.yaml genome exponential project_dir=$PWD/data tmp_base_dir=/tmp
```

Simulation (`simulation.yaml`):

```bash
arubaito recipes/simulation.yaml simulation project_dir=$PWD/data tmp_base_dir=/tmp
```

Notes:

- **Existing results.** A step is skipped if all of its outputs already exist.
  To redo a step, delete its outputs from `data/results/` first. Add `--dry`
  to see what would run.
- **Where steps run.** By default, each step is submitted to Slurm with `srun`. To run
  everything on the local machine instead, append
  `"execute_cmd='{script_file}'" execute_copy_outputs=False` (the inner quotes
  are needed). Add `--jobs N` to run N samples in parallel.
- **Downloading reads.** The `fastq` step downloads reads from SRA with
  `fasterq-dump`. The accessions are in the recipes: DDBJ PRJDB46240 for
  `ectopic.yaml` (available once the data is released), PRJNA772106 for
  `bhat22.yaml`, PRJNA919081 for `huang23.yaml` and PRJEB86591 for
  `skovgaard25.yaml`. To use the abundance profiles in `data/results/`
  without downloading anything, restrict the run with `--steps`. For example,
  `--steps velogp` runs only VeloGP. VeloGP also needs the reference genome, so
  run the `genome` target first.
- **Compressed genomes.** The ERCC-augmented *E. coli* genome (RNA-seq) and the
  *V. cholerae* MCH1 genome are stored bzip2-compressed in `data/meta/`. The
  `genome` targets of `ectopic.yaml` and `huang23.yaml` decompress them with the
  step defined in `recipes/genome_decompress.yaml`.
