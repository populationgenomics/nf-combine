# nf-combine: design brief

Combines the per-SG gVCFs of a set of Metamist cohorts into one Hail VDS. A run normally builds on
the newest earlier VDS for the dataset: it removes withdrawn SGs, refreshes changed ones, and adds new ones.
The VDS is then densified into VCF exports, filtered with VQSR, and split into one VCF per dataset.
It's a Nextflow (≥ 26.04, strict syntax) pipeline. Small tasks run on Google Batch, and the combine and densify
each run on their own ephemeral Dataproc cluster. It can be tested offline with stub runs.

The pipeline is an adaptation of `cpg-seqera-trial-workflows/workflows/cohort_demo`, which provides the
Hail script and the Dataproc submitter. Densify, VQSR and the compose steps are ported from
`cpg-flow-seqr-loader`. Everything around them follows the conventions of `nf-align`.

Terms are defined in [GLOSSARY.md](../GLOSSARY.md), [RISKS.md](RISKS.md) lists what may bite later.
[PROCESS.md](PROCESS.md) walks through every step in plain language, with the reasons behind the complex ones.

## Scope of a run

A run writes and registers one VDS in one dataset, for one sequencing type. Its cohorts may contain SGs from
multiple datasets, so long as the service account running the pipeline has permission to query metamist for
all the included cohorts, and read access to the relevant buckets. Each of those datasets also gets its own VCF,
composed in its own temp bucket and copied to its own bucket, so the service account needs write access to both of
those buckets, for every dataset, as well.

| param                                                   | meaning                                                                                                                                                                                                                                                                     |
|---------------------------------------------------------|-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| `dataset`                                               | Metamist project name, without the `-test` suffix. The VDS is written to and registered in this dataset                                                                                                                                                                     |
| `sequencing_type`                                       | `genome` or `exome`. Also selects which interval files are used                                                                                                                                                                                                             |
| `accessLevel`                                           | `full` / `standard` (equivalent), or `test`. Selects `<dataset>` or `<dataset>-test`, and the `-main` or `-test` bucket                                                                                                                                                     |
| `arGuid`                                                | analysis-runner GUID, used in resource labels, the run-record directory and the registered analysis. Mandatory                                                                                                                                                              |
| `cohorts`                                               | the cohorts whose SGs are combined. Mandatory, and the only input: there is no `samplesheet` or `sgids` input                                                                                                                                                               |
| `base_vds`                                              | optional. An explicit base VDS, overriding discovery                                                                                                                                                                                                                        |
| `force`                                                 | default `false`. Makes a fresh build: no base VDS is used and any saved combiner plan is discarded. Can't be combined with `base_vds`                                                                                                                                       |
| `refresh`                                               | optional list of SG IDs to refresh. Refreshing is the removal of gVCF content, followed by re-adding from the same source path. Typically done when the SG should be included, but a gVCF was truncated/malformed                                                           |
| `genome_combiner_intervals`, `exome_combiner_intervals` | the regions BED the combiner partitions on, chosen by `sequencing_type`. Both default to variant-balanced BEDs under `gs://cpg-common-main/rd_references/` (1000 intervals for genome, 500 for exome). The run refuses to start if the one for its sequencing type is unset |
| `genome_densify_intervals`, `exome_densify_intervals`   | the coarser BEDs (500 for genome, 100 for exome) the VDS is read on when densifying. They set the dense MT's partitions, so the number of sites-only shards and whole fragments. Must be `gs://` paths                                                                      |
| `seqr_vcf`                                              | optional list of datasets whose VCF is also written with each SG ID in the header replaced by its participant ID, as `<name>_seqr.vcf.bgz`, indexed. Each of their SGs needs a participant ID, and a participant with several SGs needs one in `seqr_preferred_sgs`         |
| `seqr_preferred_sgs`                                    | optional list of SGs: for each participant with several SGs in a `seqr_vcf` dataset, the one in its seqr VCF. The others are left out of it, but not the dataset VCF. Changing it doesn't remake an existing seqr VCF                                                       |
| `vqsr`                                                  | default `true`. If `false`, there's no VQSR, and no dataset VCF is split, even from an existing VQSR checkpoint. A seqr VCF missing beside an existing dataset VCF is still made, by `REHEADER_VCF`                                                                         |
| `vqsr_shards_per_job`, `annotate_fragments_per_job`     | how many sites-only shards each VQSR task handles, and how many whole fragments each task copying VQSR's results onto them handles. Both default to 30                                                                                                                      |
| `split_fragments_per_job`                               | how many annotated fragments each task splitting them into dataset fragments handles. Defaults to 30                                                                                                                                                                        |
| `snp_filter_level`, `indel_filter_level`, `vqsr_*`      | VQSR's truth-sensitivity filter levels (99.8 and 99.0), and its resource VCFs, as in `cpg-flow-seqr-loader`                                                                                                                                                                 |
| `target_records`, `branch_factor`, `gvcf_batch_size`    | combiner tuning, with the same defaults for both sequencing types                                                                                                                                                                                                           |
| `register`                                              | default `true`. If `false`, the VDS and dataset VCFs are written but not registered                                                                                                                                                                                         |
| `dataproc_*`                                            | cluster shape and lifecycle, as in `cohort_demo`. `dataproc_project` was removed as each cluster can only be started in the service account's own project                                                                                                                   |
| `dataproc_autoscaling_policy`                           | defaults to `cpg-dataproc-medium`, also available are `-light` and `-heavy`. Same names in every project                                                                                                                                                                    |
| `cpg_container`                                         | the docker container with required libraries/packages to run the python components & interact with dataproc API                                                                                                                                                             |
| `dataproc_service_account`                              | in this implementation always has the pattern `seqera-{accessLevel}@{dataset}.iam.gserviceaccount.com`                                                                                                                                                                      |
| `dataproc_staging_bucket`                               | staging and Temp bucket are the same: `gs://cpg-<dataset>-<main\|test>-tmp`                                                                                                                                                                                                 |

## Flow

```
--cohorts ─ BUILD_SAMPLESHEET ─┐
                               ▼
              sheet, base VDS, registered VDSs ─ planCombine ─┬─ VDS exists & registered ─▶ no combine ─┐
                                                              ├─ any check fails ─▶ fail, no cluster    │
                                                              └─ COMBINE (Dataproc, then register) ─────┤
                                                                                                        ▼
                                  run records ◀─ DENSIFY (Dataproc) ◀─ planDensify ◀─ VDS, new or existing,
                                                                                      unless its VQSR checkpoint, or
                                                     │                                all dataset VCFs, exist
                                                     ▼
                         dense MT, sites-only shards (two layouts), whole fragments
                                                     │ --vqsr
                                                     ▼
                         VQSR ─▶ VQSR checkpoint: annotated fragments + manifest ◀─ or an existing one
                                       │
                                       ▼
                         SPLIT_DATASET_FRAGMENTS ─▶ dataset fragments, in each dataset's temp bucket
                                       │
                                       ▼
                         COMPOSE_DATASET_VCF ─▶ one VCF per dataset, unless it exists
                                       │ --seqr_vcf datasets
                                       ▼
        or an existing dataset VCF, its seqr VCF missing ─▶ REHEADER_VCF ─▶ participant-named VCF
```

Everything that can fail cheaply fails before any cluster starts.

### 1. Sample sheet (`BUILD_SAMPLESHEET`, `bin/build_samplesheet.py`)

- One GraphQL query, scoped to `project(name: <dataset>[-test])`. It fetches the cohorts' status, their SGs
  with each SG's active `gvcf` analyses, and the project's active `vds` analyses. Analysis status is ignored.
- Cohorts that are missing from the project, inactive or empty fail the run.
- An SG in several cohorts is kept once, and the overlap is logged. SGs of another sequencing type are
  skipped with a warning.
- Each SG must have exactly one distinct active gVCF path. Several analyses of the same path count as one.
  An SG with none, or with several different paths, fails the run, and every offender is listed in one
  error.
- Each row records the SG's participant's primary external ID (`participant`). It replaces the SG's ID in the
  header of the seqr VCFs (`seqr_vcf`), where seqr reads it as the individual ID.
- Each row records the SG's own dataset (its project, without `-test`). It splits the annotated fragments into
  each dataset's fragments (`SPLIT_DATASET_FRAGMENTS`).
- The sheet is named for the VDS it makes:
  `<hash>_<count>.tsv`. The hash is the first 38 hex characters of the SHA-256 of the sorted SG IDs, joined,
  then `refresh:` and the sorted refresh IDs if there are any. The hash reaches `main.nf` through the sheet's filename.
- Alongside the sheet it writes the discovered base VDS (the newest active `vds` analysis with the same
  `sequencing_type`, whatever its cohorts) and the paths of all registered VDSs.
- This stage executes a directory-cached existence check on all gVCF files and indexes. Could be implemented in Groovy
  but the functools caching is a massive speed improvement.

### 2. Pre-flight (`planCombine` in `main.nf`)

- Params: types and required values are checked by the `params` block in `main.nf`; `validateParams` checks
  allowed values, not both `force` and `base_vds`, and combiner intervals for the sequencing type.
- Each `refresh` ID must be in the sheet.
- The base VDS: none with `force`, else `base_vds`, else the discovered one. It must exist.
- The output: `<dataset bucket, or output_root>/<sequencing_type>/vds/<sheet name>.vds`.
- The output must not exist, unless it's registered:

  | exists | registered | outcome                                                     |
  |--------|------------|-------------------------------------------------------------|
  | no     | -          | combine                                                     |
  | yes    | yes        | no combine, logged, no cluster; the VDS is still densified  |
  | yes    | no         | fail, no cluster: register or delete it by hand (RISKS.md)  |

  Registration isn't checked with `--register false`: such a run never registers what it writes.

- Whether every dataset VCF of the VDS (`<dataset bucket>/<sequencing_type>/joint_vcf/<name>.vcf.bgz`) exists. If
  they all do, the VDS isn't densified (logged), and so there's no VQSR either.
- Whether the VDS's VQSR checkpoint (its manifest,
  `<temp bucket>/<sequencing_type>/nf-combine/vqsr/<name>/annotated/manifest.txt`) exists. If it does, the VDS isn't
  densified (logged), and the missing dataset and seqr VCFs are split from it.
  The manifest is trusted: the annotated fragments it lists aren't checked.
- Each dataset's route: done (its VCF, and its seqr VCF if it gets one, exist), split from the VQSR checkpoint (one
  exists, or VQSR makes one), reheadered (its VCF exists, its seqr VCF doesn't, and there's no checkpoint, or `vqsr`
  is off), or nothing (without `vqsr`) (`routeDatasetVcf`).

### 3. Combine (`COMBINE`, `bin/submit_hail.py`, `bin/combiner.py`)

A submitter task creates the Dataproc cluster (named `combine-<ar-guid>-<random>`) and runs the Hail script
on it. When the job finishes, or the task receives SIGTERM, it tears the cluster down. The pipeline doesn't
use spot VMs at all, because Nextflow can't exempt a single process from spot. The task gets one retry, which
resumes from the combiner plan saved at `<temp bucket>/<sequencing_type>/nf-combine/combiner_plan/<key>.json`.
`<key>` is `<name>_<base hash>`: `<name>` is the VDS filename without `.vds`, and `<base hash>` is the first 8 hex
characters of the SHA-256 of the base VDS path. With no base, `<key>` is just `<name>`. The combiner's temp files
(`combiner_temp/<key>`) and the removal VDS (below) use the same key.

*Why the base is in the key:* the base is the newest registered VDS at the time of the run, so a rerun of the same
SGs can find a different one if another VDS was registered in between. Keyed by the name alone, that rerun would
resume the earlier base's plan, or reuse its removal VDS, and build on the old base without saying so.

If the VDS is already complete (both `reference_data/_SUCCESS` and `variant_data/_SUCCESS` exist), the
submitter skips the cluster. That's the retry after a combine that succeeded and a registration that
failed. The Hail script itself refuses to start over a partial VDS.

The Hail script:

- removes SGs that are in the base VDS but not in the sheet
- removes refreshed SGs that are in the base VDS
- adds the sheet's SGs that the base lacks, which includes the refreshed ones, from their gVCFs
- writes a report of the base VDS used and the SGs added, removed and refreshed, to
  `<temp bucket>/<sequencing_type>/nf-combine/combine_reports/<name>.json`

Refresh IDs that aren't in the base VDS, and all refresh IDs in a fresh build, produce a warning and are
treated as ordinary additions.

Removal comes first, and drops any alleles only the removed SGs carried. If there's nothing to add, the
result is written straight to the VDS path. Otherwise it's written to
`<temp bucket>/<sequencing_type>/nf-combine/combiner_removal/<key>.vds` and becomes the combiner's base. Because the
base has changed, any saved plan is discarded. A retry that finds that VDS complete skips the removal and resumes the
plan.

### 4. Registration

Registration happens in the `COMBINE` task, once the submitter succeeds. The VDS is written directly to its final
path, so there's no asynchronous publish to wait for. It creates a `vds` analysis in
`<dataset>[-test]`, linked to the cohorts. Its `meta` holds `ar-guid`, `sequencing_type`, `base_vds`, and
`refresh` when that list isn't empty.

### 5. Densify (`DENSIFY`, `bin/submit_hail.py`, `bin/densify.py`)

Every VDS is densified, whether this run combined it or it already existed, unless its VQSR checkpoint, or every
dataset VCF of it, already exists (`planCombine`). This is a port of
`cpg-flow-seqr-loader`'s `CreateDenseMtFromVdsWithHail` stage. The task has the same shape as `COMBINE`. A submitter
task creates a cluster (named `densify-<ar-guid>-<random>`), with the same `dataproc_*` settings as the combine,
runs the Hail script on it, and tears it down. The task gets one retry. The helpers the script imports
(`hail_lib/nf_combine_hail`) are shipped to the cluster as pyfiles.

The Hail script:

- reads the VDS on the densify intervals, densifies it, keeps only sites where at least one SG is non-ref, and
  checkpoints the result
- computes GATK-style INFO fields and splits multiallelics. Each split row's allele-specific INFO is cut down to
  its own alt. Hail's split copies the whole site's arrays onto every row, and GATK reads the first value, so
  without this every row would get the first alt's values. No INFO field is pipe-delimited, as VQSR can't parse
  them.
- writes the dense MT, then exports it three times, each as a directory of VCFs in partition order:
  - sites-only shards, a header each: each shard is a valid VCF on its own, for VQSR's per-shard steps
  - sites-only shards, separate header: the header and the shards join into one VCF, to train VQSR's models
  - whole fragments, a header each, with genotypes: VQSR's results are copied onto these, and the annotated
    fragments are split into the dataset VCFs

Everything is written under `<temp bucket>/<sequencing_type>/nf-combine/densify/<name>/`. Because it's named for the
VDS, a retry, or a later run on the same VDS, reuses whatever is complete. Each step is skipped if its output is
complete. The MT counts as complete once it has `_SUCCESS`, and an export once it has `shard-manifest.txt`, which is
written last. An export directory without a manifest is a partial write, and is removed before exporting again. If the
MT and all three manifests already exist, the submitter skips the cluster.

The dense MT isn't registered or published. Nothing downstream reads it: it's kept only to resume from, and the
temp bucket's lifecycle rules remove it. The VCF exports are the product. The task copies each export's manifest
into its work directory, so the VQSR steps can split their work across the shards and fragments.

Sites-only shards and whole fragments come from the same partitions. The nth whole fragment holds the same records
as the nth sites-only shard. Hail gives each export's files different names, so later steps pair them by position.

### 6. VQSR and dataset VCFs

With `vqsr` on, the `VQSR` subworkflow filters every densified VDS's sites-only exports, and copies the results onto
the whole fragments. Each annotated fragment, a VCF with its header, is uploaded to
`<temp bucket>/<sequencing_type>/nf-combine/vqsr/<name>/annotated/` by the task that makes it
(`ANNOTATE_FRAGMENTS`), and once every chunk is, `WRITE_VQSR_CHECKPOINT` writes the manifest listing them in genomic
order. They're the VQSR checkpoint: the resume point, so a run that finds it skips densifying and VQSR. No VCF of
every SG is made ([ADR 0001](adr/0001-dataset-vcfs-composed-from-fragments.md)).

The dataset VCFs are made from the checkpoint, for only the datasets missing one:

- `SPLIT_DATASET_FRAGMENTS` runs one task per chunk of `split_fragments_per_job` annotated fragments. Each annotated
  fragment is copied to the task's disk in turn, and split by one
  `bcftools +split -G <groups> -i 'GT~"[1-9]"' -Oz -W=tbi` pass into a dataset fragment per dataset, indexed. Each
  dataset fragment with records has its header and EOF block cut off, and is staged on the task's disk with its
  index. Once the chunk is split, each dataset's staged fragments go up in one `gcloud storage cp` to
  `<dataset temp bucket>/<sequencing_type>/nf-combine/dataset_vcf/<name>/fragments/`: one call per dataset per task,
  not two per dataset per annotated fragment, as gcloud's start-up alone costs ~0.5–3 s a call. The task's disk is
  the chunk's largest annotated fragment × 4, plus the chunk's annotated fragments × 2 for the staged dataset
  fragments, plus 20 GB. `scratch` isn't set: Google Batch defaults it to true.
- `COMPOSE_DATASET_VCF`, per dataset, merges the dataset fragments' indexes (`bin/merge_tbi.py`), composes their
  bodies into one, in `<dataset temp bucket>/<sequencing_type>/nf-combine/dataset_vcf/<name>/`, then composes the
  header, the body and an EOF block into the dataset VCF, copied to
  `<dataset bucket>/<sequencing_type>/joint_vcf/<name>.vcf.bgz`, index first. Nothing in the temp buckets is cleaned
  up: the lifecycle rules handle it.
- `bin/merge_tbi.py` follows htsjdk's `BinningIndex.merge`, shifting each fragment's virtual offsets by where its
  records land, but maps contigs by name, as an htslib index lists only the contigs its fragment holds. It relies on
  htslib flushing its BGZF stream after the header, so each fragment's first record starts a new block, and stops if a
  fragment's doesn't. Its index finds the same records as `tabix`'s, but isn't byte-identical to it.

Each dataset VCF this run makes is registered in the dataset's own Metamist project as a `dataset_vcf` analysis, linked
to the dataset's SGs (`REGISTER_DATASET_VCF`), unless `register` is off. For the datasets in `seqr_vcf`, `REHEADER_VCF`
then makes `<name>_seqr.vcf.bgz` from the dataset VCF, whether this run composed it or it already existed (with or
without `vqsr` or a checkpoint): it copies the VCF to the task's disk, replaces each SG ID in the header with its
participant ID (`bcftools reheader`), indexes the result, and uploads it, index last. The new header changes every
record's offset, so the dataset VCF's index can't be reused. A participant with several SGs keeps only its preferred one
(`seqr_preferred_sgs`): the others are cut out after reheadering, with `bcftools view --no-update --min-ac 1`, so only
the rows where a kept SG has an alt allele are left. See [PROCESS.md](PROCESS.md) for the steps and the reasons behind
them.

### 7. Run records

`<sequencing_type>/combiner_samplesheets/<ar-guid>/` holds:

- `samplesheet.tsv`: as in `nf-align`
- `output.json`: the VDS, the base VDS, and the cluster and job (or `null` if no cluster was needed)
- `combine_report.json`: the Hail script's report
- `densify_output.json`: the VDS, the MT and the three export directories, with the cluster and job (or `null`
  if no cluster was needed)

## Testing

- `test/test_build_samplesheet.py`: pytest for `bin/build_samplesheet.py`, with the query validated against
  the schema bundled with the metamist client.
- `test/test_nextflow_stub.py`: `nextflow run -stub -profile test` checks of the wiring and the pre-flight
  checks. `BUILD_SAMPLESHEET`'s stub copies its outputs from `task.ext.fixtures`, set from config. Real runs swap
  fakes in on `PATH` to check the submitter, registration and reheader commands as rendered. One real run splits and
  composes dataset and seqr VCFs from a small VQSR checkpoint with real bcftools, `merge_tbi.py` and
  `write_compose_script.py`, with gcloud faked on local paths, and checks each VCF's records and merged index.
- `test/test_merge_tbi.py`: a merged index finds the same records in a composed VCF as `tabix`'s own index does.
  The tests check that the VDS path follows the sheet's name; `vds_name` itself is unit tested, including
  against `cohort_demo`'s hash.

## Deliberately out of scope (for now)

- Fanning outputs other than the dataset VCFs out to each SG's dataset.
- Guarding against two concurrent runs on the same SG set.
- Cleaning up temp files and saved plans. The bucket's lifecycle rules handle them.
- Building a VDS from individual `sgids`, or from a prepared sample sheet.
