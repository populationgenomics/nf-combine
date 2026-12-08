# nf-combine

Nextflow/Seqera workflow for combining gVCFs into VDSs, and downstream processing steps:

1. Takes a list of Metamist Cohort IDs, queries for SGs to generate a samplesheet
   * Optionally queries for a previous VDS to build on top of
2. Creates a new VDS from the previous VDS and new SGs, optionally removing SGs not in current cohorts
3. Densifies the VDS to a MatrixTable, and exports each MT fragment as a VCF
4. Trains VQSR on each fragment, then applies annotations back to the same fragments
5. Runs per-fragment splitting, to extract each Dataset's contents from the joint-call
6. Joins each single-Dataset VCF into a whole using `gcloud .. compose`
   * for each Dataset required in Seqr, reheader the Dataset VCF, swapping SG IDs for Seqr individual IDs
   * where an individual has several SGs in a Dataset, `seqr_preferred_sgs` picks the one in its Seqr VCF

For overall design and iterations, see [docs/DESIGN.md](docs/DESIGN.md).


## To run from Analysis-Runner

Using a local params.json file to supply cohorts, containers, etc.:

```bash
analysis-runner seqera \
  --dataset DATASET \
  --access-level [test|standard|full] \
  --repository https://github.com/populationgenomics/nf-combine \
  [--revision dev] \
  --params-file runtime_params.json
```

Development:

```bash
uv sync
uv run pytest -rs        # stub-run tests need nextflow on PATH
uv run ruff check . && uv run ruff format --check .
nextflow lint main.nf modules
```

Versioning:

This repository adheres to [Semantic Versioning](https://semver.org/), and can be updated using [uv](https://docs.astral.sh/uv/):

```shell
uv version --bump [patch|minor|major]
```
