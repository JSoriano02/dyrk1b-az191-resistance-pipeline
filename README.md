# Predicting the Effect of DYRK1B Mutations on AZ191 Inhibitor Binding

[![tests](https://github.com/JSoriano02/dyrk1b-az191-resistance-pipeline/actions/workflows/tests.yml/badge.svg)](https://github.com/JSoriano02/dyrk1b-az191-resistance-pipeline/actions/workflows/tests.yml)

> A reproducible **Nextflow** pipeline that combines *in silico* mutagenesis (**FoldX**) and molecular docking (**GNINA**) to predict how point mutations in the kinase **DYRK1B** affect the binding affinity of the inhibitor **AZ191**.

This repository contains the code developed for a **Master's Thesis (Trabajo de Fin de Máster, TFM)**.

---

## Table of contents

- [Quick start](#quick-start)
- [Overview](#overview)
- [Biological background](#biological-background)
- [Scientific approach](#scientific-approach)
- [Pipeline architecture](#pipeline-architecture)
- [Workflow diagram](#workflow-diagram)
- [Repository structure](#repository-structure)
- [Requirements](#requirements)
- [Installation](#installation)
- [Input data](#input-data)
- [Getting the input data](#getting-the-input-data)
- [Running the pipeline](#running-the-pipeline)
- [Configuration parameters](#configuration-parameters)
- [Outputs and how to read them](#outputs-and-how-to-read-them)
- [Key results](#key-results)
- [Methodological notes](#methodological-notes)
- [Tests](#tests)
- [Reproducibility](#reproducibility)
- [Authorship](#authorship)

---

## Quick start

Everything below runs from a clean clone. The two pieces that cannot be scripted
are **FoldX**, which needs an academic licence, and **GNINA**, which needs a
CUDA GPU — see [Requirements](#requirements) for both.

```bash
# 1. Clone the repository
git clone https://github.com/JSoriano02/dyrk1b-az191-resistance-pipeline.git
cd dyrk1b-az191-resistance-pipeline

# 2. Create the Conda environment (optional, see note below)
conda env create -f environment.yml
conda activate tfm_dyrk1b

# 3. Download the three input files into raw_data/
bash bin/fetch_data.sh

# 4. Run the pipeline, pointing it at your FoldX rotabase.txt
nextflow run main.nf --rotabase /path/to/rotabase.txt
```

Read the results in this order: `results/00_validation/redocking_validation.txt`
first, for the RMSD of the redocking control, then
`results/06_analysis/thermodynamic_report.md` for the mutation results. A run that
produced the second one necessarily passed the first, since the validation gates
everything downstream of it. The [Outputs](#outputs-and-how-to-read-them) section
covers the rest.

A few things worth knowing before you start:

- **Step 2 is optional for the run itself.** Every process resolves its own
  environment from `environment.yml` (`conda.enabled = true`), so Nextflow builds
  it whether or not you do. Create it by hand when you want the same packages in
  your own shell — to run the tests, or to call a script in `bin/` directly.
- **`bin/fetch_data.sh` never overwrites.** Files already in `raw_data/` are kept,
  because the published results come from one specific GDC export and re-fetching
  it can change which variants rank highest. Pass `--force` to replace them.
- **The GDC step can fail on its own.** If the API is unreachable or its schema has
  moved, the script downloads the other two inputs, prints the exact steps to
  export the table by hand, and exits non-zero.
- **`-resume` picks up where an interrupted run stopped**, so a failed late stage
  does not cost you the docking again.

---

## Overview

The goal of this project is to **predict the effect of point mutations in DYRK1B on the binding of its inhibitor AZ191**, using two complementary computational approaches that are reported separately:

1. **Structure-based *in silico* mutagenesis** with **FoldX**, which generates the structural models of each mutant and estimates the change in folding stability (ΔΔG).
2. **Molecular docking** of AZ191 onto the wild-type (WT) protein and each mutant with **GNINA**, which estimates binding affinity.

The whole workflow is orchestrated with **Nextflow (DSL2)**, providing reproducibility, modularity, caching, and the ability to resume interrupted runs (`-resume`).

A distinctive feature of this pipeline is its emphasis on **scientific rigour**: it includes a docking validation control (redocking), statistical replicates for stability estimates, fixed random seeds for reproducibility, a consistent docking-box definition shared by validation and production runs, and a protein–ligand interaction analysis to explain the results mechanistically.

---

## Biological background

**DYRK1B** (*Dual-specificity tyrosine-phosphorylation-regulated kinase 1B*) is a kinase involved in cell-cycle regulation, quiescence, and cell survival. It is a therapeutic target of interest in oncology and metabolic disease. **AZ191** is a selective small-molecule inhibitor of DYRK1B.

Mutations in the kinase domain can alter the geometry of the binding site and therefore modify inhibitor affinity — a common mechanism of drug resistance. This pipeline **quantifies that impact computationally and a priori**, distinguishing mutations that destabilise the protein fold from those that primarily disrupt inhibitor binding.

---

## Scientific approach

For each mutation the pipeline answers two independent questions:

- **Does the mutation destabilise the protein?** → measured by FoldX as ΔΔG of folding stability (kcal/mol), with 5 replicates per mutation to quantify uncertainty.
- **Does the mutation impair inhibitor binding?** → measured by GNINA as the change in docking affinity relative to the WT (kcal/mol), with the binding-pose confidence reported via the CNN score.

Crucially, these two magnitudes are **kept separate** throughout the analysis (they measure different physical properties), and each mutation is finally **classified** by which of the two it affects: stability, binding, both, or neither.

---

## Pipeline architecture

The workflow is split into independent **Nextflow processes**, defined in `main.nf` and `modules/`:

| Process | Module | Role |
|---------|--------|------|
| `FILTER_MUTATIONS` | `modules/01_filter_data.nf` | Selects the mutations of interest from the input mutation table. |
| `CLEAN_STRUCTURE` | `modules/02_clean_structure.nf` | Cleans and prepares the WT protein structure. |
| `REDOCK_VALIDATION` | `modules/00_validate_docking.nf` | **Validation control:** redocks the crystallographic AZ191 onto the WT and computes RMSD vs the native pose. |
| `FOLDX_MUTAGENESIS` | `modules/03_mutagenesis.nf` | Generates mutant structures with FoldX (5 replicates per mutation) and computes ΔΔG ± SD. |
| `PREPARE_MEEKO` | `modules/04_prepare_meeko.nf` | Prepares receptors and ligand in PDBQT format (Meeko). |
| `DOCKING_GNINA` | `modules/05_docking_gnina.nf` | Docks AZ191 onto WT and each mutant replica with GNINA, using the same box strategy as the validation. |
| `EXTRACT_AND_REPORT` | `modules/06_analysis.nf` | Aggregates affinities and CNN scores, runs the interaction analysis (ProLIF), classifies mutations, computes statistics and generates the final report. |

---

## Workflow diagram

```mermaid
flowchart TD
    A[mutations table] --> B[FILTER_MUTATIONS<br/>Select target mutations]
    C[DYRK1B-AZ191 complex PDB<br/>wild type] --> D[CLEAN_STRUCTURE<br/>Clean WT structure]

    C --> V[REDOCK_VALIDATION<br/>Redock crystal ligand + RMSD]
    D --> V
    V --> OK([Protocol validated<br/>RMSD 0.27 A])

    D --> E[FOLDX_MUTAGENESIS<br/>5 replicates per mutation<br/>delta-delta-G +/- SD]
    B --> E

    D --> F{WT + mutants}
    E --> F

    G[AZ191 ligand SDF] --> H[PREPARE_MEEKO<br/>PDBQT preparation]
    F --> H

    H --> I[DOCKING_GNINA<br/>autobox - affinity + CNN]
    I --> J[EXTRACT_AND_REPORT<br/>Aggregation - ProLIF -<br/>classification - statistics]
    D --> J

    J --> K[(Final report<br/>+ tables + plot)]
```

---

## Repository structure

```
dyrk1b-az191-resistance-pipeline/
├── bin/                       # Python helper scripts called by the processes
│   ├── fetch_data.sh          #   Download the three inputs into raw_data/
│   ├── fetch_gdc_mutations.py #     ... its GDC step (rebuilds the mutation table)
│   ├── filter_mutations.py    #   Filter GDC missense mutations within the kinase domain
│   ├── clean_pdb_foldx.py     #   Strict PDB cleaner for FoldX 4 compatibility
│   ├── run_foldx.py           #   FoldX replicate execution + delta-delta-G aggregation
│   ├── calc_rmsd.py           #   RMSD calculation for redocking validation
│   └── generate_report.py     #   Final report, interactions, statistics
├── modules/                   # Nextflow processes (one per stage)
│   ├── 00_validate_docking.nf
│   ├── 01_filter_data.nf
│   ├── 02_clean_structure.nf
│   ├── 03_mutagenesis.nf
│   ├── 04_prepare_meeko.nf
│   ├── 05_docking_gnina.nf
│   └── 06_analysis.nf
├── raw_data/                  # Input data (NOT version-controlled — see "Getting the input data")
│   ├── DYRK1B_AZ191_complex.pdb
│   ├── AZ191.sdf
│   └── DYRK1B_mutations.tsv
├── results/                   # Pipeline outputs (NOT version-controlled)
├── tests/                     # Unit tests for the helper scripts (pytest)
├── docs/img/                  # Figures referenced by this README
├── .github/workflows/         # CI: runs the test suite on every push
├── main.nf                    # Main workflow definition
├── nextflow.config            # Resources, parameters, profiles
├── environment.yml            # Conda environment (pinned dependency versions)
├── .gitignore
├── README.md
└── LICENSE
```

### Helper scripts (`bin/`)

Each Nextflow process delegates its actual work to a script in `bin/` (Nextflow exposes this directory on the `PATH` automatically). The first two entries are the exception: they prepare the inputs and are run by hand, once, before the first `nextflow run`.

| Script | Called by | What it does |
|--------|-----------|--------------|
| `fetch_data.sh` | — (run by hand) | Downloads the three inputs into `raw_data/`, validating each file before saving it and keeping any that is already there. |
| `fetch_gdc_mutations.py` | `fetch_data.sh` | Rebuilds the GDC mutation table: one row per somatic mutation in the gene with its canonical-transcript consequence, and the number of distinct affected cases aggregated from `/ssm_occurrences`. Standard library only. |
| `filter_mutations.py` | `FILTER_MUTATIONS` | Reads the GDC mutation TSV, keeps only **missense** variants, restricts them to the DYRK1B kinase domain (residues 78–442), sorts by the number of affected cases and writes the top *N* (`-n`, default 3) to `filtered_mutations.csv`. |
| `clean_pdb_foldx.py` | `CLEAN_STRUCTURE` | Strict PDB cleaner for FoldX 4: keeps only the first chain and the primary alternate conformation, discards every `HETATM` record — ligand, waters, metal ions and modified residues such as `PTR` alike, since the PDB format stores all of them as heteroatoms — and pads every line to a strict 80-column width. |
| `run_foldx.py` | `FOLDX_MUTAGENESIS` | Runs FoldX `RepairPDB` on the WT and then `BuildModel` for each mutation with `--runs` replicas (default 5). Parses the `Dif_` output into per-mutation replicate CSVs (`*_ddg_replicas.csv`), aggregates mean ± SD into `foldx_ddg_summary.csv`, and renames the replicate models to the `*_mutant.pdb` pattern expected downstream. |
| `calc_rmsd.py` | `REDOCK_VALIDATION` | Computes the RMSD between the best redocked pose and the crystallographic reference ligand using RDKit `GetBestRMS` (heavy atoms only, symmetry-aware). Assigns bond orders from the ligand template, writes `redocking_validation.txt` and **exits with an error if RMSD exceeds the threshold**, halting the pipeline. |
| `generate_report.py` | `EXTRACT_AND_REPORT` | Parses GNINA Vina/CNN scores, aggregates docking replicas, runs the ProLIF interaction analysis, classifies each mutation (stability / binding / both / neither), runs the FoldX replica statistics (Shapiro-Wilk + t-test/Wilcoxon) and emits the Markdown report, the ΔΔG plot, the interactions table and the ChimeraX visualisation script. |

---

## Requirements

| Tool | Purpose | Notes |
|------|---------|-------|
| [Nextflow](https://www.nextflow.io/) (>= 22.x, DSL2) | Workflow orchestration | Tested with 25.10.x |
| [Conda](https://docs.conda.io/) / Mamba | Environment management | `conda.enabled = true` |
| [FoldX](https://foldxsuite.crg.eu/) 4 | *In silico* mutagenesis | Academic licence; requires `rotabase.txt` |
| [GNINA](https://github.com/gnina/gnina) | Molecular docking | Requires CUDA-capable **GPU** |
| [Meeko](https://github.com/forlilab/Meeko) | Receptor/ligand preparation | Produces PDBQT |
| [ProLIF](https://prolif.readthedocs.io/) | Protein-ligand interaction fingerprints | Used in the analysis step |
| [RDKit](https://www.rdkit.org/) | Cheminformatics (RMSD, bond orders) | |
| SciPy / pandas / matplotlib | Statistics and plotting | |
| Python >= 3.10 | Helper scripts | |

> **FoldX** requires a free academic licence and must be installed manually and available on the `PATH`. Point the pipeline at its `rotabase.txt` with `--rotabase /path/to/rotabase.txt`, or set the `ROTABASE` environment variable; by default it is looked up in the project root.
>
> **Graphviz** is optional; install it if you want Nextflow to render the execution DAG and HTML reports (`sudo apt install graphviz`).

---

## Installation

```bash
# 1. Clone the repository
git clone https://github.com/JSoriano02/dyrk1b-az191-resistance-pipeline.git
cd dyrk1b-az191-resistance-pipeline

# 2. Install Nextflow if needed
curl -s https://get.nextflow.io | bash

# 3. Dependencies are resolved automatically via Conda
#    (conda.enabled = true in nextflow.config); the pinned
#    versions are documented in environment.yml
```

FoldX and its `rotabase.txt` must be installed separately. Tell the pipeline where `rotabase.txt` lives with `--rotabase`, or export `ROTABASE`.

---

## Input data

The pipeline expects the following files in `raw_data/`:

| File | Description |
|------|-------------|
| `DYRK1B_AZ191_complex.pdb` | Crystallographic structure of the DYRK1B-AZ191 complex (wild type). |
| `AZ191.sdf` | Structure of the AZ191 inhibitor (ligand). |
| `DYRK1B_mutations.tsv` | GDC-format mutation table (columns `consequence`, `protein_change`, `num_ssm_affected_cases`, …) from which the top missense mutations are selected. |

These files are **not included** in the repository. The crystallographic ligand is identified internally by its residue name (`QS0`); the complex also contains manganese ions (`MN`) and a phosphotyrosine residue (`PTR`), which are filtered out when the ligand is extracted.

---

## Getting the input data

All three inputs come from public databases and can be re-downloaded exactly as used here. Place them in `raw_data/` under the filenames above (or override the corresponding parameter).

```bash
bash bin/fetch_data.sh          # all three, under the expected filenames
bash bin/fetch_data.sh --help   # options (--force, --raw-dir)
```

The script fetches the structure and the ligand straight from RCSB and PubChem, and
rebuilds the mutation table through the GDC API (`bin/fetch_gdc_mutations.py`, standard
library only, so it runs before any environment exists). Each file is validated before
it is saved, so a truncated transfer or an error page cannot pass for an input. The table
below is the manual route — useful when the GDC API is down, and as the record of where
each file came from.

| File | Source | How to obtain it |
|------|--------|------------------|
| `DYRK1B_AZ191_complex.pdb` | **RCSB PDB, entry [`8C2Z`](https://www.rcsb.org/structure/8C2Z)** — crystal structure of the DYRK1B–AZ191 complex, 1.91 Å resolution. | Download the entry in **PDB format** and save it under this name. |
| `AZ191.sdf` | **PubChem, [CID 72716071](https://pubchem.ncbi.nlm.nih.gov/compound/72716071)** (AZ191, C₂₄H₂₇N₇O) — computed **3D conformer**. | Download the 3D conformer as **SDF** (the file used here carries `PUBCHEM_COMPOUND_CID 72716071`). |
| `DYRK1B_mutations.tsv` | **[GDC Data Portal](https://portal.gdc.cancer.gov/)** (Genomic Data Commons, NCI) — somatic mutations in *DYRK1B* across cancer patients, 161 records at the time of the analysis. | Search the gene **DYRK1B**, open its mutations table and export it as **TSV**. |

### What each input is used for

- **The complex PDB** plays two distinct roles. `CLEAN_STRUCTURE` strips it down to the bare wild-type protein (first chain only, canonical residues only) for FoldX, while the *untouched* original file is passed separately to `REDOCK_VALIDATION` and `DOCKING_GNINA`, which extract the crystallographic ligand from it (`HETATM` records matching `params.ligand_resname`, default `QS0`) to serve as the RMSD reference pose and as the `--autobox_ligand` box centre. The crystal pose is therefore **derived inside the pipeline** — `crystal_ligand.pdb` is not an input you need to supply.
- **The ligand SDF** is the molecule that actually gets docked, and the bond-order template for the RMSD calculation. Note that the PubChem conformer is a *free* molecule centred near the origin, with no relation to the binding-site coordinates — which is precisely why the search box is defined from the crystallographic ligand rather than from this file.
- **The mutations TSV** must keep the GDC column names (`consequence`, `protein_change`, `num_ssm_affected_cases`), since `filter_mutations.py` reads them directly. The selection applied to it is a three-step chain:

  | Step | Filter | In | Out |
  |------|--------|----|-----|
  | 1 | Missense variants only | 161 | 95 |
  | 2 | Within the resolved kinase domain (residues 78–442) | 95 | 62 |
  | 3 | The variants named in `params.mutations` | 62 | 3 |

  The three analysed here are **E112K** (5 affected cases), **E243K** (2) and **S115L** (2), and they are named explicitly rather than rediscovered on each run. Recurrence does not identify them: E112K aside, those 62 variants carry a long tie at two affected cases — E243K, S115L, R252H, R277H, R324H and T360M among them — so a “top 3 by affected cases” is settled by the row order of whichever export sits on disk, not by the data. A December 2026 export, 182 records against the original 161, ranks R252H and R277H above S115L for that reason alone.

  Selecting by recurrence is still one flag away — `--mutations ''`, with `--top_mutations` setting how many — which is the right switch to throw when the question is *what does the GDC rank highest today*, rather than *what did this analysis study*.

---

## Running the pipeline

```bash
# Standard run (local executor with GPU)
nextflow run main.nf --rotabase /path/to/rotabase.txt

# Resume an interrupted run without recomputing completed steps
nextflow run main.nf --rotabase /path/to/rotabase.txt -resume
```

`--rotabase` can be dropped once `ROTABASE` is exported or `rotabase.txt` sits in
the project root; those are the two defaults the pipeline falls back to.

---

## Configuration parameters

Defined in `nextflow.config` and overridable from the command line (`--parameter`):

| Parameter | Default | Description |
|-----------|---------|-------------|
| `raw_dir` | `${projectDir}/raw_data` | Input data directory. |
| `outdir` | `${projectDir}/results` | Output directory. |
| `wt_pdb` | `${raw_dir}/DYRK1B_AZ191_complex.pdb` | Crystallographic WT complex PDB. |
| `ligand` | `${raw_dir}/AZ191.sdf` | AZ191 ligand structure (SDF). |
| `mutations_tsv` | `${raw_dir}/DYRK1B_mutations.tsv` | GDC mutation table (defined in `main.nf`). |
| `ligand_resname` | `QS0` | Residue name of the crystallographic ligand. |
| `rotabase` | `$ROTABASE` or `${projectDir}/rotabase.txt` | Location of the FoldX `rotabase.txt` data file. |
| `mutations` | `'E112K,E243K,S115L'` | Substitutions to analyse, named explicitly. A name absent from the table, or outside the kinase domain, stops the run rather than silently analysing fewer. Set to `''` to select by recurrence instead. |
| `top_mutations` | `3` | How many of the most frequent missense mutations to analyse, used only when `mutations` is empty. |
| `foldx_runs` | `5` | FoldX replicates per mutation. |
| `seed` | `42` | Random seed for GNINA (reproducibility). |
| `exhaustiveness` | `16` | GNINA search exhaustiveness. |
| `num_modes` | `9` | Number of docking poses generated. |
| `rmsd_threshold` | `2.0` | Redocking validation threshold (Angstrom). |
| `ddg_stability_threshold` | `0.5` | abs(delta-delta-G) relevance threshold (kcal/mol). |
| `delta_affinity_threshold` | `0.5` | abs(delta-affinity) relevance threshold (kcal/mol). |

**Docking box.** The search box is defined automatically via GNINA's `--autobox_ligand` (with `--autobox_add 4`) around the crystallographic ligand position. The **same box strategy is applied consistently** in both the redocking validation (`REDOCK_VALIDATION`) and the mutant docking (`DOCKING_GNINA`), so the validated protocol is exactly the one used to produce the mutant results.

> Resources (executor, CPUs, memory) and the `gpu_intensive` label (`maxForks = 1`, tuned for a 6 GB GPU) are also set in `nextflow.config`.

---

## Outputs and how to read them

After a successful run, `results/` contains numbered subdirectories that mirror the pipeline stages
(`00_validation/`, `02_cleaned/`, `03_mutants/`, `04_prepared/`, `05_docking/`, `06_analysis/`), plus a
`reports/` directory with the Nextflow execution report, trace, timeline and DAG. The key outputs are:

| Output | Location | What it tells you |
|--------|----------|-------------------|
| `redocking_validation.txt` | `00_validation/` | RMSD of the redocked AZ191 vs the native pose. **Read this first:** the protocol passes with RMSD ≈ 0.27 Å, well below the 2 Å threshold, confirming the docking method reproduces the crystallographic pose. |
| `foldx_ddg_summary.csv` | `03_mutants/` | delta-delta-G of folding stability per mutation (mean +/- SD over replicates). |
| `*_ddg_replicas.csv` | `03_mutants/` | Raw per-replicate delta-delta-G values for each mutation. |
| `ddg_stability_plot.png` | `06_analysis/` | Bar chart of delta-delta-G with error bars. |
| `interactions_table.csv` | `06_analysis/` | ProLIF protein-ligand interactions (H-bonds, hydrophobic contacts, etc.) for WT and mutants. |
| `thermodynamic_report.md` | `06_analysis/` | Final report. Aggregated tables: binding affinity (GNINA Vina score **and CNN pose-confidence score**), folding stability (FoldX), mutation classification, replicate statistics and a traceability section (tool versions, seed, thresholds). |
| `visualize_interactions.cxc` | `06_analysis/` | ChimeraX command script to visualise the docked poses and receptor-ligand H-bonds. |

**Reading suggestion:** the WT structure is the reference row in every table. The *change* in affinity for each mutant relative to the WT is the key comparison — a positive delta-affinity means weaker binding. The **CNN score** indicates how confident the model is that a pose resembles a native binding mode (values near 1 = high confidence); it should be checked to confirm that mutant poses are reliable. Combine binding affinity with the FoldX delta-delta-G to determine whether a mutation acts on stability, on binding, or on both.

---

## Key results

The figures below are those obtained with the inputs described above (PDB `8C2Z`, PubChem CID 72716071, GDC export of 161 *DYRK1B* mutations) on the pipeline as committed here.

### Protocol validation

Redocking the crystallographic AZ191 onto the wild-type receptor reproduced the experimental pose to **RMSD = 0.266 Å**, far inside the 2 Å acceptance criterion. Since the validation and the mutant runs share the same box-definition strategy, this control vouches for every docking that follows it — and because `REDOCK_VALIDATION` gates the rest of the workflow, a protocol that failed this check would have stopped the run instead of producing results.

### Mutation classification

Crossing the two axes of the analysis — folding stability (FoldX ΔΔG) and binding affinity (GNINA Δaffinity) — assigns each variant the mechanism by which it affects the target. Positive ΔΔG means destabilisation; positive Δaffinity means weaker binding; the relevance threshold is 0.5 kcal/mol on both axes.

| Mutation | ΔΔG (kcal/mol) | Δaffinity (kcal/mol) | Category |
|----------|----------------|----------------------|----------|
| E112K | −0.44 | +1.33 | Binding only |
| E243K | −0.28 | +1.17 | Binding only |
| S115L | **+1.86** | +1.49 | **Stability and binding** |

All three variants weaken AZ191 binding past the threshold, so binding is affected across the board; **S115L is the only one that also destabilises the fold**, and does so decisively. The two negative ΔΔG values fall within FoldX's own characteristic error, which is what supports reading them as "no relevant effect on stability" rather than as mild stabilisation — E243K is the instructive case here, statistically significant (*p* = 0.0007) yet an order of magnitude below biological relevance. Replicate scatter was small throughout (SD 0.02–0.10 kcal/mol for ΔΔG, 0.11–0.25 for affinity), and the CNN pose-confidence scores stayed high in every mutant (0.87–0.90, against 0.98 for the wild type): the mutations do not shut the inhibitor out of the pocket, they weaken the interaction once it is there.

### Stability plot

![Change in folding stability (ΔΔG) per mutation, mean of five FoldX replicates with standard deviation as error bars](docs/img/ddg_stability_plot.png)

Produced by the pipeline as `results/06_analysis/ddg_stability_plot.png`; the copy rendered above lives in `docs/img/` so that it displays here, since `results/` is not version-controlled. Bars are coloured by statistical significance against H₀: ΔΔG = 0, error bars are the SD over the five replicates, and the dashed lines mark the ±0.5 kcal/mol relevance band. *(Axis labels are in Spanish, as generated for the thesis.)*

---

## Methodological notes

- **Stability vs binding are different magnitudes.** FoldX delta-delta-G quantifies folding stability; GNINA affinity quantifies ligand binding. They are reported separately and never combined into a single score.
- **Replicates and uncertainty.** FoldX is run with 5 replicates per mutation so that every delta-delta-G carries a standard deviation; one-sample statistical tests are reported against H0: delta-delta-G = 0.
- **Statistical vs biological significance.** These are treated as independent concepts: a result can be statistically significant without exceeding the biological relevance threshold (abs(delta-delta-G) > 0.5 kcal/mol), and vice versa.
- **Docking validation.** Before trusting any mutant result, the protocol is validated by redocking the native ligand and checking RMSD < 2 Å against the crystallographic pose (achieved: ≈ 0.27 Å).
- **Consistent, robust box definition.** Both the validation and the mutant docking use `--autobox_ligand` centred on the crystallographic ligand, rather than hardcoded coordinates. This guarantees that the validated protocol matches the production protocol and avoids artefacts from a free ligand centred at the origin.
- **Pose confidence.** The GNINA CNN score is reported alongside the Vina affinity so that the reliability of each docked pose can be assessed, not just its predicted energy.

---

## Tests

The helper scripts in `bin/` carry a unit-test suite that runs without FoldX, GNINA, a GPU or any input data, so it executes anywhere in under a second:

```bash
pip install pytest pandas
pytest tests/ -v
```

It covers the pure logic where silent errors hide: residue-number parsing from GDC `protein_change` strings, the PDB cleaning rules, parsing of FoldX `Dif_` output, the mean ± SD aggregation and chain detection. Several tests are deliberately written as **behaviour locks** rather than correctness checks — `test_discards_every_hetatm_record` fails if someone makes the cleaner back-convert modified residues, because that would change the structure FoldX sees and therefore the published results, even though the change looks harmless in a diff.

What is *not* tested is the scientific output of FoldX and GNINA themselves: those need a licence, a GPU and minutes per run, and their correctness is addressed instead by the redocking validation gate described above. [`.github/workflows/tests.yml`](.github/workflows/tests.yml) runs the suite on Python 3.10 and 3.12 on every push.

---

## Reproducibility

- All stochastic steps use a fixed seed (`params.seed`); GNINA exhaustiveness and number of modes are explicit parameters.
- The full provenance (tool versions, replicates, thresholds, seed) is recorded in the final report.
- Nextflow caching allows exact resumption with `-resume`; enabling Graphviz additionally produces the execution report, timeline and DAG.

---

## Authorship

**Author:** J. Soriano ([@JSoriano02](https://github.com/JSoriano02))
**Type:** Master's Thesis (Trabajo de Fin de Máster, TFM)
**Year:** 2026

See [`LICENSE`](LICENSE) for licensing terms.