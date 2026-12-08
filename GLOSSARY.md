# nf-combine

Combining the gVCFs of a set of Metamist cohorts into one Hail VDS, then densifying it, filtering it with VQSR, and
splitting it into one VCF per dataset.

## Language

### Metamist and CPG

**Metamist**:
CPG's sample-metadata service, and the system of record for projects, cohorts, sequencing groups and analyses.

**Dataset**:
A Metamist project, named without any `-test` suffix. It owns the buckets that outputs are written to. An SG's
dataset is the one its biological sample belongs to, whichever cohort brought it into a run.
_Avoid_: project (except when you specifically mean the Metamist project name, which may carry `-test`)

**Analysis dataset**:
The dataset a run is launched under. It pays for the run, holds its run records and its VDS, and can see every
dataset its SGs belong to. It need not own any of the SGs.
_Avoid_: launch dataset, home dataset

**Access level**:
Whether a run works in its datasets' production (`full`, `standard`) or test (`test`) namespaces. Every SG in a run
must be at the run's access level.
_Avoid_: namespace, environment

**Dataset bucket**:
`gs://cpg-<dataset>-main`, or `gs://cpg-<dataset>-test` at the test access level.

**Temp bucket**:
A dataset bucket's `-tmp` twin, for intermediates. Its lifecycle rules delete what's in it after a while, so
nothing kept there is permanent.
_Avoid_: scratch bucket

**Cohort**:
A named, curated set of sequencing groups in Metamist, and the unit a run is asked to combine. It belongs to one
dataset, but its SGs can belong to others.

**Sequencing group (SG)**:
All of the sequencing data for one biological sample, of one sequencing type and technology. Its ID (e.g.
`CPGxxxxxx`) is its header ID in the VDS and the dataset VCFs.
_Avoid_: sample (a biological sample can have several SGs, and a participant several samples)

**Participant**:
The individual an SG's biological sample came from, identified by an external ID (e.g. `IND001`). seqr calls it the
individual ID. In a seqr VCF it replaces the SG ID as the header ID.
_Avoid_: sample

**Header ID**:
The ID heading one genotype column in a VCF's `#CHROM` line: an SG ID in the dataset VCFs, a participant ID in a
seqr VCF. The VCF spec and bcftools call it a sample ID (hence `bcftools reheader --samples`), which is why it's
avoided here.
_Avoid_: sample ID, sample name

**Sequencing type**:
`genome` (WGS) or `exome` (WES). Every run handles exactly one.
_Avoid_: WGS/WES in parameters and paths

**Analysis**:
A Metamist record of an output (e.g. a `vds` or `dataset_vcf`), linked to the SGs or cohorts it covers. It's trusted
when it is active.

**Registration**:
Creating an analysis for a finished output.
_Avoid_: recording, submission

**ar-guid**:
The analysis-runner GUID that identifies one run. It's stamped on compute, on registered analyses, and on the run's
record directory.
_Avoid_: run ID

### Combining

**Sample sheet**:
The run's work list: one row per SG, with its gVCF and the dataset it belongs to. Its contents name the VDS it makes.
_Avoid_: manifest, input sheet

**gVCF**:
One SG's variant calls, with the stretches between them summarised as blocks of reference confidence.
_Avoid_: VCF (a gVCF is not a plain VCF), g.vcf

**VDS**:
The combined gVCFs of every SG in one sample sheet, for one analysis dataset and sequencing type.

**Base VDS**:
The earlier VDS a run builds on: SGs no longer in the sample sheet are removed from it, refreshed SGs are re-added, and
new SGs are added.

**Refresh**:
Removing an SG from the base VDS and adding it again from its gVCF, typically because the gVCF it was first added
from was faulty.

### Densifying and VQSR

**Densify**:
Turning a VDS into a callset with a genotype for every SG at every site, exported region by region as sites-only
shards and whole fragments.

**Sites-only shard**:
One region of a densified VDS's sites, without genotypes. VQSR is trained and applied on these.
_Avoid_: fragment

**Whole fragment**:
One region of a densified VDS, with every SG's genotypes. The nth whole fragment holds the same sites as the nth
sites-only shard.
_Avoid_: whole shard, shard

**Chunk**:
A run of consecutive sites-only shards, or of whole fragments, handled together by one task.
_Avoid_: batch, group

**Annotated fragment**:
A whole fragment carrying VQSR's filters and annotations for its sites.

**VQSR checkpoint**:
The record that every annotated fragment of a VDS exists, listing them in genomic order. A VDS with one needn't be
densified or filtered again: any of its missing dataset VCFs are cut from its
annotated fragments.

### Dataset outputs

**Dataset fragment**:
An annotated fragment cut down to one dataset's SGs, and to the sites where at least one of them has a
non-reference allele.
_Avoid_: dataset shard

**Dataset VCF**:
One dataset's share of a VDS's annotated callset: its dataset fragments, joined in genomic order. Its site
annotations (AC, AN, AF and VQSR's) are those computed across the whole callset, not just the dataset's SGs.
Registered in the dataset's own Metamist project.

**Seqr VCF**:
A dataset VCF with each SG ID in its header replaced by the SG's participant ID, for datasets loaded into seqr. Made
from the finished dataset VCF, by reheadering it. A participant with several SGs keeps only its preferred one
(`seqr_preferred_sgs`), and the others are cut out.
