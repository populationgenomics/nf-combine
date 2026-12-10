# How the nf-combine workflow runs

A run takes a set of Metamist cohorts and produces two things: one combined Hail VDS, and one VQSR-filtered VCF for
each dataset that has SGs in those cohorts. Each step checks whether its output
already exists and skips the work if it does. A failed or repeated run therefore picks up where the last one stopped.
Output locations are generated based on the combined hash of all sequencing groups, so workflow resumption is reliable.

Parameters and design decisions are in [DESIGN.md](DESIGN.md), and terms are defined in [GLOSSARY.md](../GLOSSARY.md).

---

## 1. Check the parameters

The run checks its settings before doing any work:

- The sequencing type is genome or exome.
- The access level is full, standard or test.
- `--force` and `--base_vds` aren't both set.
- The interval files for the sequencing type are set, and they are `gs://` paths.

**Why:** Dataproc clusters are the expensive part. Anything that can fail cheaply fails before a cluster starts.

## 2. Build the sample sheet (`BUILD_SAMPLESHEET`)

One Metamist query fetches the cohorts, their sequencing groups (SGs) and each SG's gVCF. The result is a table with
one row per SG: its ID, its gVCF path, the dataset it belongs to and its participant's primary external ID.

- Missing, inactive or empty cohorts stop the run.
- An SG that appears in several cohorts is kept once.
- SGs of the wrong sequencing type are skipped with a warning.
- Every SG must have exactly one gVCF. All SGs that don't are listed together in one error.
- Every gVCF and its index are checked to exist.

It also finds the base VDS: the newest registered VDS of the same sequencing type in the dataset.

**Why the sheet is named with a hash:** the filename is a hash of the sorted SG IDs (plus any refresh IDs), followed
by the SG count. The VDS takes the same name. The same set of SGs therefore always maps to the same VDS path, which is
how a later run knows the work is already done.

## 3. Plan the combine (`planCombine`)

This step works out the output path (`<dataset bucket>/<seq type>/vds/<name>.vds`) and which base VDS to build on.
With `--force` there is no base, a supplied `--base_vds` is used next, and the discovered one otherwise.

- If the VDS is already complete, the combine is skipped and the run goes straight to densifying.
- If the VDS is complete but isn't registered in Metamist, the run fails: someone has to register or delete it by hand.
  This isn't checked with `--register false`.
- Otherwise, the run goes on to combine.

It also checks whether the VDS's VQSR checkpoint (step 6) and every dataset's VCF of the VDS (step 7) already exist.
If the checkpoint does, the VDS isn't densified, and the missing dataset and seqr VCFs are split from it. If the
dataset VCFs all do, the VDS isn't densified either, and nothing after the combine runs for it except any missing seqr
VCFs (step 8).

**Why it checks the `_SUCCESS` marker rather than the folder:** a half-written VDS still has its folder. Hail writes
the marker last, so the marker means the VDS is complete.

## 4. Combine (`COMBINE`, on a temporary Dataproc cluster)

A small task starts a Dataproc cluster, runs the Hail combiner (`bin/combiner.py`) on it, and shuts the cluster down.
The cluster is also shut down if the task is cancelled. Starting from the base VDS, the combiner:

1. removes SGs that are no longer in the cohorts
2. removes SGs listed in `--refresh`, so they can be re-added from their current gVCF
3. adds every SG the base doesn't have, including the refreshed ones

It writes a report of what was added, removed and refreshed. If registration is on, it then records the VDS in
Metamist.

**Why it's built this way:**

- **Removals first.** Removing SGs also drops alleles that only those SGs carried. The cleaned-up VDS then becomes the
  base for the additions.
- **Plans saved by name and base.** Hail's combiner saves a plan as it works, stored under the VDS name and a hash of
  the base VDS path. The single retry resumes from that plan instead of starting again. If a newer VDS was registered
  in between, a rerun builds on it with a fresh plan, rather than resuming the one made for the old base.
- **No cluster if the VDS exists.** If the VDS is already complete, the cluster isn't started at all. This covers the
  case where the combine succeeded but registration failed.
- **No spot VMs anywhere.** Nextflow can't exclude a single process from spot instances, so the whole pipeline avoids
  them.
- **Uploads before the cluster starts.** Everything the job needs is uploaded first, so a wrong path fails before any
  cluster cost.

## 5. Densify (`DENSIFY`, on a second temporary cluster)

Every VDS is densified, whether this run made it or it already existed, unless its VQSR checkpoint, or every
dataset's VCF of it, already exists.

*Why the check is here, not at VQSR:* densifying and VQSR exist only to make the VQSR checkpoint, and it exists only to
make the dataset VCFs. Once either exists there's nothing left for densifying or VQSR to do. Checking here also avoids
starting a cluster to re-densify a VDS whose densified outputs have been removed from the temp bucket.

**What is a VDS?** A compact format that stores reference blocks and variant calls separately. Most tools can't read
it directly.

This step (`bin/densify.py`):

1. Converts the VDS into a regular SG-by-site matrix (a "dense" MatrixTable).
2. Keeps only sites where at least one SG has a non-reference allele.
3. Computes GATK-style quality annotations, which VQSR needs.
4. Splits sites with several alternate alleles into one row per allele. Each row keeps only its own allele's
   allele-specific values.
5. Exports three sets of VCF files:
   - sites-only shards, each a complete VCF with its own header, which can be processed independently
   - sites-only shards with a single separate header, designed to be joined into one file
   - whole fragments, which include every SG's genotypes, each with its own header. The nth whole fragment holds
     the same sites as the nth sites-only shard.

Each export writes a list of its shards or fragments (a manifest) last. Later steps use the manifests to decide how to split up
their work.

**Why it's built this way:**

- **Trimming per-allele values.** Hail's multi-allelic split copies all of a site's per-allele values onto every split
  row. GATK reads the first value in each row, so without trimming, every split row would get the first allele's
  numbers.
- **No pipe-delimited fields.** VQSR can't parse them, so they're written in another form.
- **Resumable exports.** An export folder without a manifest is treated as half-written, deleted, and redone.
  Re-running continues from the last finished output.
- **Intermediate files in the temp bucket.** They're kept only so a run can resume, and the bucket's lifecycle rules
  clean them up.

## 6. VQSR filtering (`VQSR` subworkflow)

This step runs on every densified VDS when `--vqsr` is set. VQSR is GATK's
machine-learning filter. It learns what real variants look like from trusted reference sets, then scores and filters
every site. Its result is the **VQSR checkpoint**: the annotated fragments, which hold every SG's genotypes with
VQSR's filters and annotations, each a complete VCF with its own header, in
`<temp bucket>/<seq type>/nf-combine/vqsr/<name>/annotated/` (`<output_root>/<dataset>-tmp/<seq type>/nf-combine/...`
for local runs), and a manifest listing them in genomic order, `manifest.txt`, beside them.

*Why it's kept, and why in the temp bucket:* it's the point a run resumes from. A later run that finds it skips
densifying and VQSR, and only splits the missing dataset and seqr VCFs from it. It's large, so it's left to the temp
bucket's lifecycle rules. Once they remove it, a missing dataset VCF means densifying again.

*Why there's no whole-cohort VCF:* every dataset VCF used to be cut from one VCF of every SG. For our largest
load (about 7,000 genomes across 25 datasets) that meant 25 passes over a multi-TB file, one after another, each on a
VM with twice that file's size in disk. See [ADR 0001](adr/0001-dataset-vcfs-composed-from-fragments.md).

1. **Join the sites-only shards (`COMPOSE_SITES_ONLY`).** The separate-header shards are joined into one genome-wide
   file using Google Cloud Storage's compose operation, so nothing is downloaded.
   *Why:* the models have to be trained on the whole callset. Compose joins at most 32 files at a time, so it runs in
   rounds. This works because each shard is already a complete compressed block.
2. **Train the models.** One model is trained for indels and one for SNPs, each on the joined file.
3. **Score SNPs in chunks (`TRAIN_VQSR_SNP_TRANCHES`).** The header-per-shard sites-only shards are grouped into
   chunks of `vqsr_shards_per_job`, and each chunk is scored against the SNP model.
   *Why chunks:* with one task per shard, starting the container and copying the reference files cost almost all of
   the time. Chunking spreads that cost over many shards.
4. **Gather the SNP results (`GATHER_VQSR_SNP_TRANCHES`).** Every chunk's scoring thresholds are merged into one
   genome-wide set.
5. **Apply the filters (`APPLY_VQSR`).** For each chunk, the SNP and then the indel filters are applied shard by
   shard.
   *Why per shard works:* the indel model covers the whole genome, and GATK looks up results by genomic position.
   Applying it to one shard at a time gives the same result as applying it to the whole file.
6. **Copy the results onto the genotypes (`ANNOTATE_FRAGMENTS`).** Each whole fragment receives the FILTER values
   and VQSR annotations from the matching sites-only shard, becoming an annotated fragment, which is uploaded to the
   checkpoint's folder.
   *Why it's more involved than it sounds:*
   - The whole fragments are grouped into chunks of their own size (`annotate_fragments_per_job`). Each sites-only
     shard's filtered file is regrouped to match.
   - Whole fragments and sites-only shards are paired by their position in the export, not by name, because the
     names don't match (Hail incorporates a hash value into each file name). Their counts must be equal, and each
     pair's record counts are compared before annotating.
   - Each whole fragment is annotated from its own sites-only shard's small filtered file rather than one joined
     across shards. Without a region, bcftools would read a joined file from the start of the chromosome every time.
   - Each annotated fragment keeps its header, so each can be read on its own. An empty partition's annotated
     fragment is its header alone.
   - Each is uploaded, then deleted, before the next is made, so the task's disk holds one at a time.
7. **Write the manifest (`WRITE_VQSR_CHECKPOINT`).** Once every chunk's annotated fragments are uploaded, the manifest
   listing them is written. There is a potential issue here, where towards the end of the lifecycle policy data files
   will start expiring before the manifest, but this should be a brief period of partial-deletion, and the intention is
   that any resumption of the partial workflow would occur soon after the data is written, so this risk is accepted.

## 7. One VCF per dataset (`SPLIT_DATASET_FRAGMENTS`, `COMPOSE_DATASET_VCF`)

A plan is made for each dataset in the sample sheet. It covers that dataset's SGs and the output path
`<dataset bucket>/<seq type>/joint_vcf/<name>.vcf.bgz`. Datasets whose VCF already exists are skipped. The rest are
split from the VQSR checkpoint, whether this run made it or an earlier one did.
Without `--vqsr`, no dataset VCFs are split, even from an existing VQSR checkpoint. The only VCF made is a missing
seqr VCF beside an existing dataset VCF, by `REHEADER_VCF` (step 8).

1. **Split the annotated fragments (`SPLIT_DATASET_FRAGMENTS`).** The checkpoint's annotated fragments are grouped
   into chunks of `split_fragments_per_job`. For each chunk, one task copies each annotated fragment in turn to a
   scratch folder on its own disk, and splits it with one `bcftools +split` pass into a dataset fragment for each
   dataset being made. Each dataset fragment keeps only the dataset's SGs, and the sites where at least one of them has
   a non-reference allele, and is indexed as it's written. Its header and end-of-file marker are cut off, and the rest
   is kept on the task's disk with its index. Once every annotated fragment in the chunk is split, each dataset's
   fragments are uploaded together into its temp bucket
   (`gs://cpg-<dataset>-<main|test>-tmp/<seq type>/nf-combine/dataset_vcf/<name>/`). Dataset fragments with no
   records aren't uploaded.
   *Why upload once per dataset, at the end:* each gcloud call takes most of a second just to start. Uploading each
   dataset fragment and its index as it was made took two calls per dataset per annotated fragment, 1,800 for a
   chunk of 30 split into 30 datasets, one after another; now it's one per dataset, and gcloud copies its files in
   parallel.
   *Why one task per chunk, not per dataset:* each annotated fragment is read once, for every dataset at once, rather
   than once per dataset.
   *Why `GT~"[1-9]"`:* it keeps a site if any of the dataset's genotypes has an alternate allele, as
   `bcftools view --min-ac 1` does. The obvious-looking `GT="alt"` doesn't: it drops sites whose only alt-carrying
   genotypes are half-missing, such as `./1`.
   *Why the counts aren't recalculated:* AC, AN and the rest are left as computed across the whole callset. Because
   each row holds a single alternate allele, a row is simply kept or dropped, and no allele trimming is needed.
   *Why one split per CPU:* `+split` has no threads option, so the task runs one `+split` per CPU, each on its own
   annotated fragment, and one's download overlaps the others' splitting.
   *Disk:* the task splits one annotated fragment per CPU at a time, so it needs the largest annotated fragment in its
   chunk, 4 times over per CPU, for those; and it keeps the whole chunk's dataset fragments until they're uploaded, allowed for as
   twice the chunk's annotated fragments, as each dataset repeats the INFO of every site it keeps. Plus 20 GB.
2. **Join each dataset's VCF (`COMPOSE_DATASET_VCF`).** For each dataset, in its temp bucket, the dataset fragments
   are joined in genomic order by cloud storage's compose operation, then the dataset VCF is composed from its header,
   that body and an end-of-file marker, and copied to the dataset's bucket. No VCF is downloaded. A seqr VCF, if the
   dataset gets one, is made from the finished dataset VCF afterwards (step 8).
   *Why the index is merged, not built:* building an index means reading the whole VCF, which can be hundreds of GB.
   Instead, `bin/merge_tbi.py` merges the dataset fragments' own indexes, shifting each one's positions by where its
   records land in the joined VCF. The result finds the same records as one built by `tabix`, though it isn't
   byte-for-byte the same file. It relies on bcftools starting each fragment's first record in a new compressed block,
   right after its header. The tool checks this, and stops if it doesn't hold.
   *Why the VCF goes last:* the index is copied first, and each copy appears in one step, so if the VCF exists, its
   index does too. A dataset VCF from before they were indexed still counts as done.
   *Why no cleanup:* the dataset fragments and the composed files in the temp bucket are left to its lifecycle rules.
3. **Register the dataset's VCF (`REGISTER_DATASET_VCF`).** If registration is on, the VCF is recorded in the
   dataset's own Metamist project as a `dataset_vcf` analysis, linked to every SG in it, with the sequencing type and
   ar-guid as metadata. A failed registration is retried once.
   *Why only VCFs this run made:* a VCF that already exists was registered by the run that made it, so registering it
   again would duplicate the record.

## 8. seqr VCFs

Only for the datasets listed in `seqr_vcf`. Each one's VCF is written a second time, beside the first, as
`<dataset bucket>/<seq type>/joint_vcf/<name>_seqr.vcf.bgz`. It has the same rows, but in its header each SG ID is
replaced by the SG's participant's primary external ID (the sample sheet's `participant` column). seqr reads that as
the individual ID. Datasets whose seqr VCF index already exists are skipped.

A participant can have several SGs of the run's sequencing type in one dataset, from two biological samples (blood
and skin, say). Only one SG ID can be replaced by the participant's ID, so the SG to keep is listed in
`seqr_preferred_sgs`, and the others are left out of the seqr VCF. They are still combined, and still in the dataset
VCF.

It's always made from the finished dataset VCF, by `REHEADER_VCF`: straight after the dataset VCF is composed (step 7),
or on its own, when the dataset VCF already exists, with or without `--vqsr` or a VQSR checkpoint. The task copies the
dataset's VCF to a scratch folder on its own disk, replaces the SG IDs in its header with participant IDs (`bcftools
reheader`), cuts out any SGs left out (`bcftools view --no-update --min-ac 1`, keeping only the expected participant
IDs), checks that the header holds exactly the expected participant IDs, in order, indexes the result, and uploads the
VCF and then its index. bcftools calls the header IDs sample IDs, hence the `--samples` options. The scratch folder is
deleted when the task ends, whether it succeeds or not.

*Why it isn't composed like the dataset VCF:* it used to be, from the same dataset fragments under a renamed header,
with its own merged index. That was a second route to keep right, and a seqr VCF missing beside an existing dataset VCF
meant splitting the whole checkpoint again just to replace the header IDs. Reheadering is one simple route for every
case. *Why it's indexed again:* the renamed header compresses to a different size, which moves every record, so the
dataset VCF's index doesn't fit. Indexing reads the seqr VCF once in full, which is accepted for the few datasets that
get one. *Disk:* the VCF twice, before and after reheadering, plus 20 GB.

*Why the rows are cut down with the SGs:* like the dataset VCF, which only keeps the rows where one of its SGs has an
alt allele, the seqr VCF only keeps those where one of its own does: a row whose only alt was in an SG left out is
dropped. INFO, AC and AN included, is left as computed across the whole callset, as in the dataset VCF. Cutting out
SGs rewrites every record, unlike reheadering, so it's only done for a dataset with an SG left out.
*Why it isn't in the name:* which SGs are left out isn't part of `<name>_seqr.vcf.bgz`, so changing
`seqr_preferred_sgs` doesn't remake an existing seqr VCF. Delete it first.

*Why scratch, not the work directory:* anything in the work directory is kept, so a copy of every dataset VCF would
pile up there. *Why the index goes last:* if it exists, the VCF before it is complete.

*Why it's checked before combining:* a seqr VCF needs every SG in the dataset to have a participant ID, and every
participant with several SGs to have exactly one of them in `seqr_preferred_sgs`, or the seqr VCF's header would hold
the same participant ID twice. The run checks this as soon as the sample sheet is built, before any cluster starts. A
dataset listed in `seqr_vcf` with no SGs in the sheet only gets a warning, as does an SG in `seqr_preferred_sgs` that
picks nothing: not in the sheet, its participant's only SG, or not in a `seqr_vcf` dataset.

---

## Run records

Each run writes `<seq type>/combiner_samplesheets/<ar-guid>/` in the dataset bucket. It holds:

- the sample sheet
- the cluster and job details
- the combine report (what was added, removed and refreshed)
- the densify record
