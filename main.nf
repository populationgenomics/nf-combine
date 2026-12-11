/*
 * Combining for one dataset and sequencing type: Metamist cohorts -> gVCFs -> one Hail VDS,
 * built on an ephemeral Dataproc cluster on top of the newest earlier VDS, and registered in Metamist.
 * Unless its VQSR checkpoint, or every dataset's VCF of it, already exists, the VDS is then densified, on a second
 * cluster, into sites-only VCF shards, and those are filtered with VQSR.
 * VQSR's results are copied onto the whole fragments (with genotypes): the annotated fragments, kept in the temp bucket
 * as the VQSR checkpoint. Each is split into one dataset fragment per dataset, and each dataset's fragments are joined
 * in its temp bucket into its dataset VCF, which is registered in the dataset's Metamist project. Datasets in seqr_vcf
 * also get a seqr VCF: a copy of theirs with each SG ID in the header replaced by its participant's external ID, which
 * seqr reads as the individual ID. For a participant with several SGs, only its preferred one (seqr_preferred_sgs) is
 * kept.
 */

include { BUILD_SAMPLESHEET } from './modules/local/build_samplesheet'
include { COMBINE } from './modules/local/combine'
include { DENSIFY } from './modules/local/densify'
include { VQSR } from './subworkflows/local/vqsr'
include { SPLIT_DATASET_FRAGMENTS ; COMPOSE_DATASET_VCF ; REHEADER_VCF ; REGISTER_DATASET_VCF } from './modules/local/dataset_vcf'

/*
 * Types only: the defaults are in nextflow.config, which conf/base.config reads before this script is parsed.
 * Nextflow converts command-line values to these types (`--force false` is a Boolean), and fails the run if a
 * param without `?` has no value. The ID lists are Objects, read by idList(): a comma-separated String on the command
 * line, or a list from a params file (YAML or JSON) or config file. Typed String, a list would become the String
 * '[a, b]'; typed List<String>, a command-line value would be refused.
 */
params {
    dataset: String
    sequencing_type: String
    accessLevel: String
    arGuid: String
    cohorts: Object // a String, or a list (idList())

    force: Boolean
    base_vds: String?
    refresh: Object? // a String, or a list (idList())
    register: Boolean
    output_root: String?
    seqr_vcf: Object? // a String, or a list (idList())
    seqr_preferred_sgs: Object? // a String, or a list (idList())

    // only the run's sequencing type's are needed: validateParams() checks them
    exome_combiner_intervals: String?
    exome_densify_intervals: String?
    genome_combiner_intervals: String?
    genome_densify_intervals: String?

    target_records: Integer
    branch_factor: Integer
    gvcf_batch_size: Integer

    dataproc_project: String
    dataproc_region: String
    dataproc_autoscaling_policy: String
    dataproc_master_type: String
    dataproc_worker_type: String
    dataproc_num_workers: Integer
    dataproc_num_secondary_workers: Integer
    preemptible_secondary_workers: Boolean
    dataproc_boot_disk_size_gb: Integer
    dataproc_boot_disk_type: String
    dataproc_num_local_ssds: Integer
    dataproc_max_age: Integer
    dataproc_max_idle: Integer
    dataproc_hail_version: String

    vqsr: Boolean
    vqsr_shards_per_job: Integer
    annotate_fragments_per_job: Integer
    split_fragments_per_job: Integer
    snp_filter_level: Float
    indel_filter_level: Float
    vqsr_hapmap: String
    vqsr_omni: String
    vqsr_one_thousand_genomes: String
    vqsr_dbsnp: String
    vqsr_mills: String
    vqsr_axiom_poly: String

    cpg_container: String
    gatk_container: String
}

/*
 * Output destinations, worked out here and handed to the processes that publish them: publishDir
 * (conf/base.config) only applies them, so the VDS path and the run records can't drift apart.
 */

// a dataset's bucket, at the run's access level
def bucketOf(dataset) {
    "gs://cpg-${dataset}-${params.accessLevel == 'test' ? 'test' : 'main'}"
}

// the workflow-running dataset's bucket
def bucket() {
    bucketOf(params.dataset)
}

// the bucket, or output_root for local runs (absolute, whatever the launch dir)
def datasetRoot() {
    params.output_root ? uriOf(file(params.output_root)) : bucket()
}

// Dataproc's staging and temp bucket, and the root of the pipeline's own temp files: combiner plans and reports,
// and densified outputs. The bucket's lifecycle rules clean it up
def tempBucket() {
    "${bucket()}-tmp"
}

def tempRoot() {
    "${tempBucket()}/${params.sequencing_type}/nf-combine"
}

// a dataset's bucket, or <output_root>/<dataset> for local runs: where its VCFs go, and the base of its temp bucket
def datasetBucketOf(dataset) {
    params.output_root ? "${uriOf(file(params.output_root))}/${dataset}" : bucketOf(dataset)
}

// a dataset's temp bucket's root for the pipeline's files, or <output_root>/<dataset>-tmp/<sequencing_type>/nf-combine
// for local runs
def datasetTempRootOf(dataset) {
    "${datasetBucketOf(dataset)}-tmp/${params.sequencing_type}/nf-combine"
}

/*
 * The VQSR checkpoint of a VDS: its annotated fragments, every SG with VQSR's filters and annotations, each a VCF
 * with its header, in this directory, and the manifest listing them in genomic order, written last, beside them. The
 * dataset VCFs are split from them. In the temp bucket (<output_root>/<dataset>-tmp for local runs: Nextflow checks
 * the manifest exists, and can't read the bucket offline), named for the VDS, so a later run finds it. Once the
 * bucket's lifecycle rules remove it, a missing dataset VCF means densifying again.
 */
def vqsrCheckpointDir(name) {
    "${datasetTempRootOf(params.dataset)}/vqsr/${name}/annotated"
}

def vqsrCheckpoint(name) {
    "${vqsrCheckpointDir(name)}/manifest.txt"
}

// per-run records: the sample sheet, the cluster and job, and what the combine added and removed
def runDir() {
    "${datasetRoot()}/${params.sequencing_type}/combiner_samplesheets/${params.arGuid}"
}

// a dataset's Metamist project, at the run's access level
def metamistProjectOf(dataset) {
    params.accessLevel == 'test' ? "${dataset}-test" : dataset
}

def metamistProject() {
    metamistProjectOf(params.dataset)
}

// gs://bucket/path for cloud paths (Path.toString() drops the scheme), a plain path locally. No trailing slash: a
// cloud directory's toUriString() ends in one
def uriOf(path) {
    (path.scheme == 'file' ? path.toString() : path.toUriString()).replaceAll('/+$', '')
}

// a list from a params or config file, or a comma/space separated string from the command line. Each ID is trimmed,
// so a stray space in a list item can't make it miss
def idList(param) {
    def ids = (param instanceof List) ? param : param.toString().tokenize(', ')
    ids.collect { id -> id.toString().trim() }.findAll { id -> id }
}

def combinerIntervals() {
    params.sequencing_type == 'exome' ? params.exome_combiner_intervals : params.genome_combiner_intervals
}

def densifyIntervals() {
    params.sequencing_type == 'exome' ? params.exome_densify_intervals : params.genome_densify_intervals
}

// the datasets that also get a seqr VCF: their dataset VCF with the SG IDs in its header replaced by participant IDs
def seqrDatasets() {
    params.seqr_vcf ? idList(params.seqr_vcf).unique() : []
}

// for each participant with several SGs in a seqr_vcf dataset, the one SG in its seqr VCF (seqrParticipants())
def seqrPreferredSgs() {
    params.seqr_preferred_sgs ? idList(params.seqr_preferred_sgs).unique() : []
}

// what the params block can't check: allowed values, and params that are needed together or not at all
def validateParams() {
    if (!(params.sequencing_type in ['genome', 'exome'])) {
        error("--sequencing_type must be genome or exome, got '${params.sequencing_type}'")
    }
    if (!(params.accessLevel in ['full', 'standard', 'test'])) {
        error("--accessLevel must be full, standard or test, got '${params.accessLevel}'")
    }
    if (params.force && params.base_vds) {
        error('--force makes a fresh build, so it cannot be combined with --base_vds')
    }
    [combiner: combinerIntervals(), densify: densifyIntervals()].each { use, intervals ->
        def param = "--${params.sequencing_type}_${use}_intervals"
        if (!intervals) {
            error("No ${use} intervals set for ${params.sequencing_type}: set ${param}")
        }
        // read by Hail on the cluster, which can't see local files
        if (!intervals.startsWith('gs://')) {
            error("${param} must be a gs:// path, got '${intervals}'")
        }
    }
}

/*
 * A seqr_vcf dataset's sheet rows -> the SGs in its seqr VCF, and the participant external ID (seqr's individual ID)
 * that replaces each one's SG ID in the header. Each participant gets one SG: its only one, or, if it has several (from
 * two biological samples, say), the one of them in seqr_preferred_sgs. The others are left out of the seqr VCF, though
 * they're still in the dataset VCF. Returns [participants: [SG ID: participant ID] for the SGs in the seqr VCF,
 * dropped: [SG ID: the participant's preferred SG ID] for those left out, contested: every SG of a participant with
 * several, errors: why the SG IDs can't be replaced]. Every SG needs a participant ID, and every participant with
 * several SGs exactly one preferred SG.
 */
def seqrParticipants(dataset, rows) {
    def preferred = seqrPreferredSgs().toSet()
    def errors = []
    def missing = rows.findAll { row -> !row.participant }.collect { row -> row.sg_id }
    if (missing) {
        errors << "${dataset}: no participant ID for ${missing}"
    }
    def participants = [:]
    def dropped = [:]
    def contested = []
    rows.findAll { row -> row.participant }.groupBy { row -> row.participant }.each { participant, shared ->
        def sgs = shared.collect { row -> row.sg_id }.toSorted()
        if (sgs.size() == 1) {
            participants[sgs[0]] = participant
            return
        }
        contested.addAll(sgs)
        def chosen = sgs.findAll { sg -> sg in preferred }
        if (chosen.size() == 1) {
            participants[chosen[0]] = participant
            (sgs - chosen).each { sg -> dropped[sg] = chosen[0] }
        }
        else if (chosen) {
            errors << "${dataset}: participant ${participant} has several SGs in --seqr_preferred_sgs: ${chosen}"
        }
        else {
            errors << "${dataset}: participant ${participant} has several SGs: ${sgs}: put one in --seqr_preferred_sgs"
        }
    }
    [participants: participants, dropped: dropped, contested: contested, errors: errors]
}

/*
 * The sheet's participant IDs replace the SG IDs in the seqr VCFs' headers, so in each seqr_vcf dataset every SG needs
 * one, and a participant with several SGs needs one of them in seqr_preferred_sgs (seqrParticipants()). Checked before
 * anything is combined. A seqr_vcf dataset with no SGs in the sheet gets no VCF, so it's warned about, as is each SG
 * in seqr_preferred_sgs that picks nothing: not the SG of a participant with several in a seqr_vcf dataset.
 */
def checkSeqrParticipants(sheet) {
    def by_dataset = sheet.splitCsv(header: true, sep: '\t').groupBy { row -> row.dataset }
    seqrDatasets().findAll { dataset -> !by_dataset.containsKey(dataset) }.each { dataset ->
        log.warn("--seqr_vcf names ${dataset}, which has no SGs in the sample sheet: it gets no VCF")
    }
    def errors = []
    def contested = []
    by_dataset.subMap(seqrDatasets()).each { dataset, rows ->
        def seqr = seqrParticipants(dataset, rows)
        errors.addAll(seqr.errors)
        contested.addAll(seqr.contested)
        seqr.dropped.each { sg, kept ->
            log.info("${dataset}: ${sg} is left out of the seqr VCF, as its participant's preferred SG is ${kept}")
        }
    }
    def unused = seqrPreferredSgs() - contested
    if (unused) {
        log.warn(
            "--seqr_preferred_sgs: ${unused} aren't the SGs of a participant with several in a --seqr_vcf dataset, " +
            "so pick nothing"
        )
    }
    if (errors) {
        error("Can't replace the seqr VCF's SG IDs with participant IDs:\n${errors.join('\n')}")
    }
}

/*
 * A cheap check on the VDS existence, all other checks are done at SampleSheet construction.
 * An existing VDS must be registered (one of the project's active 'vds' analyses), or the run fails: it was written
 * by a run whose registration failed, and a person has to register or delete it (docs/RISKS.md). Not checked
 * without --register, as such a run never registers what it writes.
 * Also checks whether the VDS's VQSR checkpoint, and every dataset's VCF of it, exist: densifying and VQSR only make
 * the checkpoint, and it's only for the dataset VCFs, so if either is done, the VDS isn't densified. from_checkpoint is
 * whether a checkpoint will be there to split the dataset VCFs from: one exists, or the VDS is densified, and VQSR
 * makes one.
 */
def planCombine(sheet, discovered_base, registered, refresh, force) {
    // the sheet is named for the VDS it makes: <hash of SG and refresh IDs>_<SG count>.tsv
    def output = "${datasetRoot()}/${params.sequencing_type}/vds/${sheet.baseName}.vds"

    // a supplied --base_vds is the user's to check; force always makes a fresh build
    def base_vds = force ? null : (params.base_vds ?: discovered_base)

    // check the SUCCESS marker inside the VDS for existence, not the directory
    def exists = file("${output}/variant_data/_SUCCESS").exists()

    // the manifest is written last, so if it exists the checkpoint is complete, and its fragments aren't checked
    def checkpoint_done = file(vqsrCheckpoint(sheet.baseName)).exists()
    def dataset_vcfs_done = planDatasetVcfs(sheet).every { _vds, plan -> plan.done }

    if (exists && params.register && !(output in registered)) {
        error(
            "${output} exists, but isn't registered in ${metamistProject()}: register it, carrying the run's metadata, " +
            "or delete it, then run again"
        )
    }

    return [
        name: sheet.baseName,
        output: output,
        base_vds: base_vds,
        refresh: refresh.toSorted(),
        force: force,
        n_sgs: sheet.readLines().count { line -> line.trim() } - 1,
        action: exists ? 'done' : 'combine',
        vqsr_checkpoint: vqsrCheckpoint(sheet.baseName),
        vqsr_checkpoint_done: checkpoint_done,
        dataset_vcfs_done: dataset_vcfs_done,
        from_checkpoint: params.vqsr && (checkpoint_done || !dataset_vcfs_done),
        // keyed by the VDS name, so a retry finds the plan and report of its earlier attempt
        temp_dir: tempRoot(),
        report: "${tempRoot()}/combine_reports/${sheet.baseName}.json",
        // only read by publishDir (conf/base.config)
        run_dir: runDir(),
    ]
}

/*
 * Where densifying a VDS writes, all in the temp bucket and named for the VDS, so densifying the same VDS again
 * reuses what's complete. Nothing downstream reads the MT: it's kept only to resume from.
 */
def planDensify(combine_plan) {
    def name = combine_plan.name
    def dir = "${tempRoot()}/densify/${name}"
    return [
        name: name,
        vds: combine_plan.output,
        checkpoint: "${dir}/${name}_checkpoint.mt",
        mt: "${dir}/${name}.mt",
        // sites-only shards, a header each: each shard is a valid VCF, for processing shard by shard
        sites_only: "${dir}/${name}.vcf.bgz",
        // sites-only shards, separate header: the shards concatenate, after the header, into one VCF
        separate_header: "${dir}/${name}_separate.vcf.bgz",
        // whole fragments, a header each: the same sites as the sites-only shards, with every SG's genotypes
        whole_fragments: "${dir}/${name}_full.vcf.bgz",
        run_dir: combine_plan.run_dir,
    ]
}

/*
 * Where VQSR on a densified VDS composes the sites-only VCF its models are trained on: in the temp bucket, named for
 * the VDS. It must share a bucket with the separate-header shards it's composed from. VQSR's product is the VQSR
 * checkpoint: the annotated fragments in checkpoint_dir, and the manifest listing them, at checkpoint.
 */
def planVqsr(densify_plan) {
    def name = densify_plan.name
    def dir = "${tempRoot()}/vqsr/${name}"
    return densify_plan + [
        composed: "${dir}/${name}_sites_only.vcf.bgz",
        compose_temp: "${dir}/compose_intermediates",
        checkpoint_dir: vqsrCheckpointDir(name),
        checkpoint: vqsrCheckpoint(name),
    ]
}

/*
 * One VCF per dataset with SGs in the sheet: its dataset fragments, the VQSR checkpoint's annotated fragments cut down
 * to the dataset's SGs and the sites where they have a non-reference allele, joined in genomic order. Written to the
 * dataset's bucket (<output_root>/<dataset> for local runs), named for the VDS. Its index is copied there first, and a
 * copy writes its object in one step, so if the VCF exists, an earlier run finished it. Returns [[VDS name, plan]].
 * metamist_project is the dataset's own project, where its VCF is registered. temp_dir is where it's composed, in the
 * dataset's temp bucket, as a compose can't cross buckets, and fragment_dir is where its dataset fragments are
 * written; both are named for the VDS, and left to the bucket's lifecycle rules.
 *
 * A seqr_vcf dataset's plan also has seqr_output, beside the VCF: the same VCF, with each SG ID in the header replaced
 * by its participant ID (participants), made from the dataset VCF (REHEADER_VCF). seqr_sgs are the SGs in it: sgs,
 * less any left out for their participant's preferred SG (seqrParticipants()). Its index is written last, so if that
 * exists, the VCF is done.
 * Which SGs are left out isn't part of its name: change seqr_preferred_sgs, and an existing seqr VCF isn't remade.
 *
 * make_vcf and make_seqr are what's missing, and so what's to be made: the dataset VCF, and the seqr VCF (never, for
 * a dataset without one). Everything downstream reads them, rather than working it out from done and seqr_done.
 */
def planDatasetVcfs(sheet) {
    def vds = sheet.baseName
    def by_dataset = sheet.splitCsv(header: true, sep: '\t').groupBy { row -> row.dataset }
    by_dataset.collect { dataset, rows ->
        def root = datasetBucketOf(dataset)
        def output = "${root}/${params.sequencing_type}/joint_vcf/${vds}.vcf.bgz"
        def temp_dir = "${datasetTempRootOf(dataset)}/dataset_vcf/${vds}"
        def done = file(output).exists()
        def plan = [
            name: "${vds}_${dataset}",
            dataset: dataset,
            metamist_project: metamistProjectOf(dataset),
            // sorted, as the SG IDs are in this order in the VCF header
            sgs: rows.collect { row -> row.sg_id }.toSorted(),
            final_output: output,
            done: done,
            make_vcf: !done,
            make_seqr: false,
            temp_dir: temp_dir,
            fragment_dir: "${temp_dir}/fragments",
        ]
        if (dataset in seqrDatasets()) {
            def seqr_output = "${root}/${params.sequencing_type}/joint_vcf/${vds}_seqr.vcf.bgz"
            def seqr_done = file("${seqr_output}.tbi").exists()
            def participants = seqrParticipants(dataset, rows).participants
            plan += [
                seqr_output: seqr_output,
                // sorted, as the seqr VCF keeps the dataset VCF's header order. sgs, less any SG left out
                // (seqrParticipants())
                seqr_sgs: participants.keySet().toSorted(),
                participants: participants,
                seqr_done: seqr_done,
                make_seqr: !seqr_done,
            ]
        }
        [vds, plan]
    }
}

/*
 * What's to be made of a dataset's plan (planDatasetVcfs()), as its route: 'done' if its VCF, and its seqr VCF if it
 * gets one, exist; else, if its VCF exists, 'reheader', as only its seqr VCF is missing, and that's made from the VCF
 * (REHEADER_VCF); else 'split' if a VQSR checkpoint will be there to split its VCF from (planCombine(): never without
 * --vqsr), its seqr VCF then made from that; else 'none': without --vqsr, there's nothing to make the dataset VCF from.
 */
def routeDatasetVcf(plan, from_checkpoint) {
    def route = 'none'
    if (!plan.make_vcf && !plan.make_seqr) {
        route = 'done'
    }
    else if (!plan.make_vcf) {
        route = 'reheader'
    }
    else if (from_checkpoint) {
        route = 'split'
    }
    plan + [route: route]
}

/*
 * A VQSR checkpoint, in chunks of split_fragments_per_job annotated fragments, each with the datasets to split them
 * into (the plans routed 'split'): [[VDS name, chunk index, [[position in the checkpoint, annotated fragment URI]],
 * [[dataset, fragment_dir, sgs]]]], in genomic order.
 */
def splitChunks(vds, checkpoint, plans) {
    def manifest = checkpoint.toString()
    def dir = manifest.substring(0, manifest.lastIndexOf('/'))
    def names = file(manifest).readLines().collect { line -> line.trim() }.findAll { line -> line }
    def datasets = plans.collect { plan -> [dataset: plan.dataset, fragment_dir: plan.fragment_dir, sgs: plan.sgs] }
    def batches = (0..<names.size()).collate(params.split_fragments_per_job)
    (0..<batches.size()).collect { index ->
        [vds, index, batches[index].collect { position -> [position, "${dir}/${names[position]}".toString()] }, datasets]
    }
}

workflow {
    validateParams()

    // tolerate a list in config, or a ','-delimited String on CLI
    def refresh = params.refresh ? idList(params.refresh).unique() : []
    def cohorts = idList(params.cohorts).unique()

    // [sheet, base_vds.txt, registered_vds.txt]
    def built = BUILD_SAMPLESHEET(metamistProject(), params.sequencing_type, cohorts, refresh, runDir())

    def combine_plans = built
        .map { sheet, base, registered ->
            checkSeqrParticipants(sheet)
            def registered_vds = registered.readLines()*.trim().findAll { path -> path }
            [sheet, planCombine(sheet, base.text.trim() ?: null, registered_vds, refresh, params.force)]
        }

    def planned = combine_plans
        .branch { _sheet, plan ->
            done: plan.action == 'done'
            combine: true
        }

    // subscribe is a non-blocking side-effect operator, so this only prints
    planned.done.subscribe { _sheet, plan ->
        log.info("${plan.output} already exists and is registered: these ${plan.n_sgs} SGs are already combined")
    }

    def cluster = [
        ar_guid: params.arGuid,
        // a dataset's GCP project ID can differ from its name (seqr is seqr-nnnnn)
        dataset: params.dataset,
        project: params.dataproc_project,
        region: params.dataproc_region,
        service_account: "seqera-${params.accessLevel}@${params.dataproc_project}.iam.gserviceaccount.com",
        temp_bucket: tempBucket(),
        autoscaling_policy: params.dataproc_autoscaling_policy,
        master_type: params.dataproc_master_type,
        worker_type: params.dataproc_worker_type,
        num_workers: params.dataproc_num_workers,
        num_secondary_workers: params.dataproc_num_secondary_workers,
        preemptible_secondary_workers: params.preemptible_secondary_workers,
        boot_disk_size_gb: params.dataproc_boot_disk_size_gb,
        boot_disk_type: params.dataproc_boot_disk_type,
        num_local_ssds: params.dataproc_num_local_ssds,
        max_age: params.dataproc_max_age,
        max_idle: params.dataproc_max_idle,
        hail_version: params.dataproc_hail_version,
        combiner_intervals: combinerIntervals(),
        densify_intervals: densifyIntervals(),
        branch_factor: params.branch_factor,
        target_records: params.target_records,
        gvcf_batch_size: params.gvcf_batch_size,
    ]

    def registration = params.register
        ? [project: metamistProject(), cohorts: cohorts, sequencing_type: params.sequencing_type, ar_guid: params.arGuid]
        : [:]

    // the Hail helpers the cluster's scripts import, shipped with each job
    def hail_lib = file("${projectDir}/hail_lib/nf_combine_hail")

    COMBINE(planned.combine, hail_lib, cluster, registration)

    // a VDS is densified, whether made by this run or already there, unless every dataset's VCF of it, or its VQSR
    // checkpoint, exists. The dataset VCFs are looked for first: if they all exist, nothing is split from a checkpoint
    def vds_plans = planned.done.map { _sheet, plan -> plan }
        .mix(COMBINE.out.plan)
        .branch { plan ->
            dataset_vcfs_done: plan.dataset_vcfs_done
            vqsr_checkpoint_done: plan.vqsr_checkpoint_done
            todo: true
        }

    vds_plans.vqsr_checkpoint_done.subscribe { plan ->
        log.info(
            "${plan.vqsr_checkpoint} exists: ${plan.output} isn't densified, and the dataset VCFs are split from its " +
            "annotated fragments"
        )
    }
    vds_plans.dataset_vcfs_done.subscribe { plan ->
        log.info("Every dataset VCF of ${plan.output} already exists: it isn't densified")
    }

    DENSIFY(vds_plans.todo.map { plan -> planDensify(plan) }, hail_lib, cluster)

    def vqsr = [
        shards_per_job: params.vqsr_shards_per_job,
        annotate_fragments_per_job: params.annotate_fragments_per_job,
        snp_filter_level: params.snp_filter_level,
        indel_filter_level: params.indel_filter_level,
        resources: [
            hapmap: params.vqsr_hapmap,
            omni: params.vqsr_omni,
            one_thousand_genomes: params.vqsr_one_thousand_genomes,
            dbsnp: params.vqsr_dbsnp,
            mills: params.vqsr_mills,
            axiom_poly: params.vqsr_axiom_poly,
        ],
    ]
    def densified = DENSIFY.out.shards
        .filter { _plan, _sites_only, _separate_header, _whole_fragments -> params.vqsr }
        .map { plan, sites_only, separate_header, whole_fragments -> [planVqsr(plan), sites_only, separate_header, whole_fragments] }

    VQSR(densified, vqsr)

    // [VDS name, its VQSR checkpoint's manifest]: made by this run, or already there. Without --vqsr, no dataset VCFs
    // are made
    def checkpoints = vds_plans.vqsr_checkpoint_done
        .filter { _plan -> params.vqsr }
        .map { plan -> [plan.name, plan.vqsr_checkpoint] }
        .mix(VQSR.out.checkpoint)

    // [VDS name, dataset plan], each routed (routeDatasetVcf()) by what's to be made of it
    def dataset_plans = combine_plans.flatMap { sheet, combine_plan ->
        planDatasetVcfs(sheet).collect { vds, plan -> [vds, routeDatasetVcf(plan, combine_plan.from_checkpoint)] }
    }

    dataset_plans.subscribe { _vds, plan ->
        if (plan.done) {
            log.info("${plan.final_output} already exists: the ${plan.dataset} VCF is already done")
        }
        if (plan.seqr_done) {
            log.info("${plan.seqr_output} already exists: the ${plan.dataset} seqr VCF is already done")
        }
    }

    def routed = dataset_plans.branch { _vds, plan ->
        split: plan.route == 'split'
        reheader: plan.route == 'reheader'
    }

    // the VQSR checkpoint's annotated fragments, in chunks, each split into every dataset missing a dataset VCF
    def split_chunks = routed.split
        .groupTuple()
        .join(checkpoints)
        .flatMap { vds, plans, checkpoint -> splitChunks(vds, checkpoint, plans) }
    SPLIT_DATASET_FRAGMENTS(split_chunks)

    // each dataset's fragments, in genomic order: [[VDS name, dataset], [[position, name, header_size, data_size]]]
    def dataset_fragments = SPLIT_DATASET_FRAGMENTS.out.fragments
        .flatMap { vds, _chunk, rows ->
            rows.splitCsv(sep: '\t').collect { row ->
                def fragment = [position: row[1].toInteger(), name: row[2], header_size: row[3].toLong(), data_size: row[4].toLong()]
                [[vds, row[0]], fragment]
            }
        }
        .groupTuple()
        .map { key, fragments -> [key, fragments.toSorted { fragment -> fragment.position }] }

    // each dataset's header, from the first chunk: every chunk writes the same ones. A lone header is a lone path,
    // hence the flatten
    def dataset_headers = SPLIT_DATASET_FRAGMENTS.out.headers
        .filter { _vds, chunk, _headers -> chunk == 0 }
        .flatMap { vds, _chunk, headers ->
            [headers].flatten().collect { header -> [[vds, header.name.replaceFirst(/\.header\.vcf$/, '')], header] }
        }

    // each split dataset's VCF
    COMPOSE_DATASET_VCF(
        routed.split
            .map { vds, plan -> [[vds, plan.dataset], plan] }
            .join(dataset_headers)
            .join(dataset_fragments)
            .map { _key, plan, header, fragments -> [plan, header, fragments] }
    )

    // only the dataset VCFs this run made: an existing one was registered by the run that made it
    REGISTER_DATASET_VCF(
        COMPOSE_DATASET_VCF.out
            .filter { _plan -> params.register }
            .map { plan -> [plan, plan.final_output] },
        registration,
    )

    // each missing seqr VCF, from its dataset VCF: one that already exists, or one this run has just composed
    REHEADER_VCF(
        routed.reheader.map { _vds, plan -> plan }
            .mix(COMPOSE_DATASET_VCF.out.filter { plan -> plan.make_seqr })
            .map { plan -> [plan, plan.final_output] }
    )
}
