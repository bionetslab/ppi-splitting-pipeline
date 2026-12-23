<picture>
  <source media="(prefers-color-scheme: dark)" srcset="logo_dark.png?v=5">
  <source media="(prefers-color-scheme: light)" srcset="logo.png?v=5">
  <img alt="Logo" src="logo_dark.png?v=5">
</picture>


Automated leakage-aware splitting of a protein–protein interaction (PPI) or domain-domain interaction (DDI) dataset into train, validation, and test sets, with redundancy removal, negative sampling, embedding-based classification, and bias analysis.

Have a look at the [Wiki](https://github.com/bionetslab/ppi-splitting-pipeline/wiki) for more information.


<picture>
  <source media="(prefers-color-scheme: dark)" srcset="metro_maps/metro_map_ppi_dark.svg?v=5">
  <source media="(prefers-color-scheme: light)" srcset="metro_maps/metro_map_ppi_light.svg?v=5">
  <img alt="PPI Pipeline Overview" src="metro_maps/metro_map_ppi_dark.svg?v=5">
</picture>

---

## Requirements

- [Nextflow](https://www.nextflow.io/) ≥ 26
- One of: Docker, Singularity or Apptainer (`-profile docker`, `-profile singularity`, `-profile apptainer`), or Conda (`-profile conda`)
- Internet access for the initial fetch from UniProt (PPI mode) or from Pfam, UniProt Swiss-Prot, pfam2go and GO (DDI mode); subsequent runs use cached Nextflow work directories
- A GPU is recommended but not required for `esm2` and `prot_t5` embedding models

**Reproducibility:** `-profile conda` installs from version ranges, so a later run can pick up newer package versions.
For exact versions, use a container pinned to a release tag (e.g. `-with-docker ghcr.io/bionetslab/ppi-splitting-pipeline:1.1.3`
rather than the profiles' `:latest`) or a pixi environment (see [For developers](#for-developers)), both built from `pixi.lock`.
Versions are locked per platform, and results can still differ between platforms (e.g. linux-64 vs. arm64).

---

## Contents

- [Requirements](#requirements)
- [Quick Start: PPI](#quick-start-ppi)
  - [Input PPI File](#input-ppi-file)
  - [Samplesheet preparation](#samplesheet-preparation)
  - [Run the pipeline](#run-the-pipeline)
- [Quick Start: DDI](#quick-start-ddi)
  - [Input DDI File](#input-ddi-file)
  - [Samplesheet preparation](#samplesheet-preparation-1)
  - [Run the pipeline](#run-the-pipeline-1)
- [GPU usage](#gpu-usage)
- [MultiQC report](#multiqc-report)
- [For developers](#for-developers)
  - [Set up](#set-up)
  - [Changing dependencies](#changing-dependencies)
  - [Use as a subworkflow](#use-as-a-subworkflow)

---

## Quick Start: PPI

### Input PPI File

To custom-split your PPI dataset, you need to provide it to the pipeline as a CSV file with at least two columns (`protein1`, `protein2`) containing UniProt accession IDs. Additional columns (e.g., STRING evidence scores) are preserved throughout the pipeline.

```
protein1,protein2
P45985,Q14315
Q86TC9,P35609
O14836-2,P12345
...
```

### Samplesheet preparation

You provide all parameters for the pipeline via a samplesheet CSV where one row corresponds to one run. E.g., :

| id        | ppis             | split_method | negative_sampling_method |
|-----------|------------------|--------------|--------------------------|
| fast-run  | data/my_ppis.csv | kahip        | default                  |
| split-ilp | data/my_ppis.csv | ilp          | default                  |
| all-ilp   | data/my_ppis.csv | ilp          | ilp                      |
| multi-neg | data/my_ppis.csv | kahip        | "default,ilp"            |

`negative_sampling_method` is `default` (degree-preserving), `uniform`, `ilp`, or `ilp_candidates` (the ILP
sampler restricted to the scored pairs in the row's `candidate_network` column, a CSV with `protein1,protein2,w`).
A quoted comma list samples several negative sets on the same positive split; `test_realistic` is sampled once and
shared by all of them. Such a row gets a `_<method>` suffix on its output files and MultiQC rows.

Solvers and the Gurobi license are run-wide parameters, not samplesheet columns: `--ilp_solver`, `--neg_ilp_solver`, `--gurobi_license path/to/gurobi.lic`.

### Run the pipeline

```
nextflow run main.nf --samplesheet samplesheet.csv --outdir results -profile docker
```

---

## Quick Start: DDI

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="metro_maps/metro_map_ddi_dark.svg?v=5">
  <source media="(prefers-color-scheme: light)" srcset="metro_maps/metro_map_ddi_light.svg?v=5">
  <img alt="DDI Pipeline Overview" src="metro_maps/metro_map_ddi_dark.svg?v=5">
</picture>

### Input DDI File

To custom-split your DDI dataset, provide a CSV file with at least two columns (`protein1`, `protein2`) containing Pfam family accessions.

```
protein1,protein2
PF00015,PF00035
PF00015,PF02895
PF00015,PF04598
...
```

### Samplesheet preparation

The samplesheet works as in PPI mode, with the same split and negative sampling methods. E.g., :

| id      | ppis             | split_method | negative_sampling_method | neg_ilp_lambda_degree |
|---------|------------------|--------------|--------------------------|-----------------------|
| all-ilp | data/my_ddis.csv | ilp          | ilp                      | 3                     |
| random  | data/my_ddis.csv | random       | uniform                  |                       |

For DDI datasets with `ilp`, set `neg_ilp_lambda_degree` to 3. With the default 1, hub Pfam families get about twice
their positive degree in negatives and families with one or two DDIs too few, so family degree predicts the label.

### Run the pipeline

```
nextflow run main.nf --samplesheet samplesheet.csv --outdir results --ddi_mode -profile docker
```

---

## GPU usage

If you have a GPU, `-profile gpu` will submit the embedding step to a GPU, as specified by your nextflow config.

```
nextflow run main.nf --samplesheet samplesheet.csv --outdir results -profile gpu -c my_config.config
```

In `my_config.config`, you have to specify where the GPU is located. SLURM example:

```
profiles {
    ...
    gpu {
        process {
            withLabel:process_gpu {
                queue = 'shared-gpu'
                clusterOptions = '--qos=limitgpus --gpus=a40:1 --exclude small-gpu'
            }
        }
    }
}
```

---

## MultiQC report

The MultiQC report can be found at `results/multiqc/multiqc_report.html`, which you can view in a browser.

Datasets appear in samplesheet order. `--mqc_order` sets your own order by display label: the `id`, or
`<id>_<method>` for a row with several negative sets. Listed labels come first; the rest follow alphabetically.

```
nextflow run main.nf --samplesheet samplesheet.csv --outdir results --mqc_order "multi-neg_ilp,fast-run"
```

---

## For developers

Dependencies are managed with [pixi](https://pixi.sh): `pixi.toml` declares version ranges, and `pixi.lock` pins
every package exactly (the release images are built from it). Developers run the pipeline in a pixi environment
instead of with `-profile conda`/`-profile docker`.

### Set up

1. [Install pixi](https://pixi.sh/latest/#installation).
2. In the repository, install an environment:
   ```
   pixi install            # default: everything, incl. torch for ESM2/ProtT5 (several GB)
   pixi install -e test    # everything except torch; enough for embedding_model=none (used by CI)
   ```
3. Enter it (like `conda activate`) and run Nextflow without a software profile:
   ```
   pixi shell
   nextflow run main.nf -profile test
   ```
   For a single command without entering the shell: `pixi run nextflow run main.nf -profile test`.

For an IDE, point the Python interpreter at `.pixi/envs/<env>/bin/python` (e.g. `.pixi/envs/default/bin/python`).

### Changing dependencies

1. Edit `pixi.toml` (or `pixi add <package>`), or refresh everything within the ranges with `pixi update`.
2. Re-export the file the conda profile reads (CI fails if it is out of date):
   ```
   pixi workspace export conda-environment -p linux-64 -n ppi-splitting-pipeline environment.yml
   ```
3. Commit `pixi.toml`, `pixi.lock`, and `environment.yml` together.

The environments are `default` (pipeline + embeddings), `test` (pipeline without torch) and `split-only`
(only what `--split_only` needs; used for the split-only image).

### Use as a subworkflow

Another pipeline can include the whole pipeline as the named workflow `PPI_SPLITTING`:

```groovy
// nextflow.config of the calling pipeline
includeConfig 'ppi-splitting-pipeline/conf/params.config'
```

```groovy
include { PPI_SPLITTING } from './ppi-splitting-pipeline/main'

workflow {
    // One dataset = one samplesheet row: HIPPIE, KaHIP split, two negative sets.
    def meta = [
        id                       : 'hippie',
        split_method             : 'kahip',
        negative_sampling_method : 'default,ilp',
        mqc_labels               : [default: 'HIPPIE (degree)', ilp: 'HIPPIE (ILP)'],  // optional report names
        // Every other setting must be present too; here the defaults.
        embedding_model          : params.embedding_model,
        cdhit_identity           : params.cdhit_identity,
        cdhit_wordsize           : params.cdhit_wordsize,
        edge_weight              : params.edge_weight,
        kahip_k                  : params.kahip_k,
        ilp_kahip_k              : params.ilp_kahip_k,
        train_split              : params.train_split,
        val_split                : params.val_split,
        test_split               : params.test_split,
        ilp_epsilon              : params.ilp_epsilon,
        ilp_max_sec              : params.ilp_max_sec,
        neg_ilp_time_limit       : params.neg_ilp_time_limit,
        neg_ilp_lambda_degree    : params.neg_ilp_lambda_degree,
        neg_ilp_lambda_taxon_pair: params.neg_ilp_lambda_taxon_pair,
        neg_ilp_lambda_self_loop : params.neg_ilp_lambda_self_loop,
        neg_ilp_lambda_jaccard   : params.neg_ilp_lambda_jaccard,
        neg_ilp_pool_factor      : params.neg_ilp_pool_factor,
    ]
    // Input files; [] where a dataset has none.
    def files = [
        samplesheet_index  : 0,  // report position; leave out for alphabetical order
        ppis               : file('data/HIPPIE-current.csv'),
        sequences          : [], go_annotations: [], species: [], blast_results: [], cooccurrence: [],
        candidate_network  : [], partition: [], node_mapping: [],
        train_ppis         : [], val_ppis: [], test_balanced_ppis: [], test_realistic_ppis: [],
    ]

    out = PPI_SPLITTING(channel.of(tuple(meta, files)))
    out.labelled.view()  // tuple(meta, negset, split, csv), e.g. (…, 'ilp', 'train', train_ilp.csv)
}
```

- The datasets are checked just like samplesheet rows.
- Also emitted: `out.sequences`, `out.multiqc_report` and, in DDI mode, `out.labelled_inst` (the same CSVs at
  domain-instance level).
- Declare `split_only`, `bias_only`, `precomputed_split`, `robustness_test`, `no_self_pairs` and `ddi_mode` as `Boolean`
  in your entry script's `params {}` block (see the top of `main.nf`). Otherwise `--split_only false` arrives as the String
  `"false"`, which counts as true.
