include { shellHelpers } from '../shell'

/*
 * A seqr_vcf dataset's plan (planDatasetVcfs() in main.nf) -> [an SG ID -> participant ID pair for each SG in its seqr
 * VCF, for `bcftools reheader --samples`, and those participant IDs in the VCF header's order (plan.seqr_sgs), to keep
 * and to check the result by], each as quoted words for printf.
 */
def participantLists(plan) {
    [
        plan.seqr_sgs.collect { sg -> "'${sg}' '${plan.participants[sg]}'" }.join(' '),
        plan.seqr_sgs.collect { sg -> "'${plan.participants[sg]}'" }.join(' '),
    ]
}

/*
 * One chunk of a VDS's annotated fragments (its VQSR checkpoint) -> each dataset's fragments of them, in one
 * `bcftools +split` pass per annotated fragment. fragments holds each annotated fragment's position in the checkpoint
 * and its URI, in genomic order; datasets holds each dataset being split (planDatasetVcfs() in main.nf: only those
 * missing a dataset VCF), as its name, its fragment_dir, in its temp bucket, and its SGs, sorted.
 *
 * The annotated fragments are split task.cpus at a time, each by its own background worker, as +split has no threads
 * option: each is copied into its own directory in a scratch directory on the task's disk (not the work directory,
 * which would keep them), and split there. +split writes each dataset's SGs in the groups file's order, so
 * in plan.sgs' order, and keeps only the rows where one of them has an alt allele: `GT~"1"` on split data matches
 * `view --min-ac 1`, where `GT="alt"` would drop rows whose only alt-carrying genotypes are half-missing (`./1`).
 * Every INFO field, AC and AN included, is left as computed across the whole callset, and each row holds a single
 * alt (densify.py splits them), so a row is kept or dropped whole. Each dataset fragment is indexed as it's written.
 *
 * Each dataset fragment that holds any records is kept as its records alone: its header and EOF block are cut off, so
 * it composes straight after the dataset VCF's header (COMPOSE_DATASET_VCF). It's named for its annotated fragment, and
 * staged with its index in a scratch directory for its dataset. Once the whole chunk is split, each dataset's staged
 * fragments are uploaded to its fragment_dir by one gcloud call, which copies them in parallel: one call per dataset,
 * not two per dataset per annotated fragment, as gcloud's start-up alone takes most of a second. fragments.tsv lists
 * every dataset fragment, empty or not: dataset, position, name, header size and data size, in bytes. Each dataset's
 * header is kept, as <dataset>.header.vcf, to head its dataset VCF. A dataset fragment's header is the one bcftools
 * rewrites from it, as the size the merged index needs is that of its compressed header blocks (bin/merge_tbi.py
 * checks it).
 */
process SPLIT_DATASET_FRAGMENTS {
    tag "${key} chunk ${chunk}"
    container params.cpg_container
    // task.cpus annotated fragments at a time, so the largest one in the chunk, 4 times over per worker, for it, its
    // dataset fragments and their headroom; the whole chunk's staged dataset fragments, twice its annotated fragments,
    // as each dataset repeats the INFO of every row it keeps; and 20 GB to spare. Hyperdisk, as N4 machines (base.config)
    // take no persistent disk
    disk {
        def sizes = fragments.collect { fragment -> file(fragment[1]).size() }
        [
            request: 1.GB * ((4 * task.cpus * sizes.max() + 2 * sizes.sum()).intdiv(1000000000) + 21),
            type: 'hyperdisk-balanced',
        ]
    }

    input:
    tuple val(key), val(chunk), val(fragments), val(datasets)

    output:
    tuple val(key), val(chunk), path('fragments.tsv'), emit: fragments
    tuple val(key), val(chunk), path('*.header.vcf'), emit: headers

    script:
    def groups = datasets.collectMany { dataset -> dataset.sgs.collect { sg -> "${sg} ${dataset.dataset}" } }.join(' ')
    """
    ${shellHelpers()}

    scratch=\$(mktemp -d)
    # stop any workers still running (one failed) before their scratch goes
    trap 'kill \$(jobs -p) 2>/dev/null || true; wait; rm -rf "\$scratch"' EXIT

    # SG ID, kept as it is, dataset: +split writes <dataset>.vcf.gz for each, its SG IDs in this order
    printf '%s\\t-\\t%s\\n' ${groups} > groups.txt

    positions=(${fragments.collect { fragment -> fragment[0] }.join(' ')})
    uris=(${fragments.collect { fragment -> fragment[1] }.join(' ')})
    datasets=(${datasets.collect { dataset -> dataset.dataset }.join(' ')})
    dirs=(${datasets.collect { dataset -> dataset.fragment_dir }.join(' ')})

    for dataset in \${datasets[@]}; do
        mkdir -p \$scratch/stage/\$dataset
    done

    mkdir \$scratch/rows

    # annotated fragment i -> each dataset's fragment of it, staged, and their rows in \$scratch/rows/<i>.tsv. Its own
    # work directory, so the workers never share a file
    split_fragment() {
        local i=\$1
        local work=\$scratch/work/\$i
        local name=\$(basename \${uris[i]} .annotated.vcf.bgz).vcf.bgz
        mkdir -p \$work
        retry gcloud storage cp \${uris[i]} \$work/annotated.vcf.bgz
        bcftools +split -G groups.txt -i 'GT~"1"' -Oz -W=tbi -o \$work/split \$work/annotated.vcf.bgz
        rm \$work/annotated.vcf.bgz

        local j dataset vcf header_size data_size
        for j in \${!datasets[@]}; do
            dataset=\${datasets[j]}
            vcf=\$work/split/\$dataset.vcf.gz
            # every dataset fragment of a dataset has the same header, so the chunk's first fragment writes it
            if (( i == 0 )); then
                bcftools view --no-version -h \$vcf > \$dataset.header.vcf
            fi
            # its compressed header blocks: the same header, compressed alone, without its EOF block
            header_size=\$(compressed_header_size \$vcf)
            strip_eof \$vcf
            data_size=\$(( \$(wc -c < \$vcf) - header_size ))
            if (( data_size > 0 )); then
                tail -c +\$(( header_size + 1 )) \$vcf > \$scratch/stage/\$dataset/\$name
                mv \$vcf.tbi \$scratch/stage/\$dataset/\$name.tbi
            fi
            rm -f \$vcf \$vcf.tbi
            printf '%s\\t%s\\t%s\\t%s\\t%s\\n' \$dataset \${positions[i]} \$name \$header_size \$data_size >> \$scratch/rows/\$i.tsv
        done
        rm -r \$work
    }

    # one gcloud call, alone, before the workers' parallel ones: on a fresh VM, one of ${task.cpus} gcloud calls
    # starting at once has failed with "You do not currently have an active account selected", while the others
    # authenticated. This one sets up gcloud's config and credentials first, and the workers' cps retry regardless
    retry gcloud storage ls \${uris[0]} > /dev/null

    # ${task.cpus} annotated fragments at a time: +split is single-threaded, so each worker keeps a core busy, and one
    # worker's download overlaps the others' splits. Each new worker starts once any running one finishes: wait -n
    # returns as the first does (or at once, for one already finished), with its status, so a failed worker fails the
    # task as it fails, and the EXIT trap kills the rest. wait -n needs bash 4.3: not macOS' bash 3, so the real split
    # test skips there
    running=0
    for i in \${!uris[@]}; do
        if (( running >= ${task.cpus} )); then
            wait -n
            running=\$(( running - 1 ))
        fi
        split_fragment \$i &
        running=\$(( running + 1 ))
    done
    while (( running > 0 )); do
        wait -n
        running=\$(( running - 1 ))
    done

    # in the chunk's order, though the dataset VCFs sort them by position
    : > fragments.tsv
    for i in \${!uris[@]}; do
        cat \$scratch/rows/\$i.tsv >> fragments.tsv
    done

    # each dataset's staged fragments and indexes, in one call per dataset; none, if no fragment held any records
    for j in \${!datasets[@]}; do
        staged=\$scratch/stage/\${datasets[j]}
        if [[ -n \$(ls -A \$staged) ]]; then
            gcloud storage cp \$staged/* \${dirs[j]}/
        fi
    done
    """

    stub:
    """
    for dataset in ${datasets.collect { dataset -> dataset.dataset }.join(' ')}; do
        echo "would split ${fragments.size()} annotated fragments into \$dataset's fragments"
        touch \$dataset.header.vcf
        for position in ${fragments.collect { fragment -> fragment[0] }.join(' ')}; do
            printf '%s\\t%s\\t%s\\t%s\\t%s\\n' \$dataset \$position fragment-\$position.vcf.bgz 1000 5000 >> fragments.tsv
        done
    done
    """
}

/*
 * One dataset's fragments -> its dataset VCF at plan.final_output. plan comes from planDatasetVcfs() in main.nf.
 * header is the dataset fragments' header (SPLIT_DATASET_FRAGMENTS), and fragments lists each dataset fragment, in
 * genomic order, as its name in plan.fragment_dir, its header size and its data size.
 *
 * No VCF is downloaded. The dataset fragments that hold any records are joined into one body by GCS compose
 * (bin/write_compose_script.py), in the dataset's temp bucket, as a compose can't cross buckets. The VCF is then
 * composed there from its header, the body and an EOF block, and copied to the dataset's bucket.
 *
 * The VCF's index is merged from the dataset fragments' indexes (bin/merge_tbi.py), which shifts each fragment's
 * virtual offsets by where its records land in the composed VCF, so it needs the size of the header they follow.
 * The index is copied first, then the VCF, so if the VCF exists it's complete and indexed (planDatasetVcfs()). A
 * seqr_vcf dataset's seqr VCF is made from it afterwards (REHEADER_VCF).
 */
process COMPOSE_DATASET_VCF {
    tag "${plan.name}"
    container params.cpg_container

    input:
    tuple val(plan), path(header), val(fragments)

    output:
    val plan

    script:
    def parts = fragments.findAll { fragment -> fragment.data_size > 0 }
    def dir = plan.temp_dir
    """
    ${shellHelpers()}

    # printf is a builtin, so the line length isn't limited
    printf '%s\\n' ${parts.collect { fragment -> "${plan.fragment_dir}/${fragment.name}" }.join(' ')} > bodies.txt
    if [[ ! -s bodies.txt ]]; then
        echo "${plan.name}: no dataset fragment holds any records" >&2
        exit 1
    fi

    # exactly the dataset's SGs, in order
    printf '%s\\n' ${plan.sgs.join(' ')} > expected_sgs.txt
    check_header_ids ${header} expected_sgs.txt "${plan.name}: the fragments' header IDs aren't the dataset's SG IDs"

    # the header, compressed alone, without its EOF block, to go first in the compose; and the EOF block, to go last
    bcftools view --no-version -Oz -o header.vcf.bgz ${header}
    split_eof header.vcf.bgz eof.bgz
    gcloud storage cp header.vcf.bgz eof.bgz ${dir}/

    # the dataset fragments' indexes, merged into the index of a VCF with records after this header
    printf '%s\\n' ${parts.collect { fragment -> "${plan.fragment_dir}/${fragment.name}.tbi" }.join(' ')} > tbis.txt
    mkdir tbis
    gcloud storage cp -I tbis/ < tbis.txt
    printf '%s\\t%s\\t%s\\n' ${parts.collect { fragment -> "tbis/${fragment.name}.tbi ${fragment.header_size} ${fragment.data_size}" }.join(' ')} > fragments.tsv
    merge_tbi.py --header_size \$(wc -c < header.vcf.bgz) --fragments fragments.tsv --output dataset.vcf.bgz.tbi

    # the body: every dataset fragment's records, in genomic order
    write_compose_script.py \\
        --manifest bodies.txt \\
        --output ${dir}/body.vcf.bgz \\
        --temp_dir ${dir}/intermediates \\
        --script compose.sh
    bash compose.sh

    # the index first: if the VCF exists, it's complete and indexed
    gcloud storage objects compose ${dir}/header.vcf.bgz ${dir}/body.vcf.bgz ${dir}/eof.bgz ${dir}/dataset.vcf.bgz
    gcloud storage cp dataset.vcf.bgz.tbi ${plan.final_output}.tbi
    gcloud storage cp ${dir}/dataset.vcf.bgz ${plan.final_output}
    """

    stub:
    """
    echo "would compose ${fragments.count { fragment -> fragment.data_size > 0 }} fragments of ${plan.dataset} in ${plan.temp_dir}, to ${plan.final_output}"
    """
}

/*
 * A dataset's VCF -> its seqr VCF, at plan.seqr_output: the same VCF, with each SG ID in the header replaced by its
 * participant's primary external ID (from the sample sheet), which seqr reads as the individual ID, and indexed. Only
 * for the datasets in params.seqr_vcf missing a seqr VCF: straight after the dataset VCF is composed
 * (COMPOSE_DATASET_VCF), or on its own, when the dataset VCF already exists. (bcftools calls the header IDs sample IDs,
 * hence its --samples options. Here they're SG IDs going in, and participant IDs coming out.)
 *
 * A participant with several SGs keeps only its preferred one (params.seqr_preferred_sgs, seqrParticipants() in
 * main.nf). reheader leaves an SG ID it isn't given a participant ID for as it is, so those SGs are then cut out, by
 * keeping only the expected participant IDs, and only the rows where one of them has an alt allele, as the dataset VCF
 * does for its SGs (SPLIT_DATASET_FRAGMENTS). INFO is left as computed across the whole callset (--no-update). Unlike
 * reheader, that rewrites every record, so it's only done when an SG is left out.
 *
 * The VCF is copied into a scratch directory on the task's disk (not the work directory, which would keep it), and
 * everything there is deleted when the task ends, whether or not it succeeds. bcftools reheader only rewrites the
 * header and copies the rest of the file block by block, but it writes a new file, so the disk holds two copies.
 * The renamed header compresses to a different size, which moves every record, so the dataset VCF's index can't be
 * reused: the seqr VCF is indexed afresh, which reads it in full. The index is uploaded last: if it exists, the VCF is
 * complete (planDatasetVcfs() in main.nf).
 */
process REHEADER_VCF {
    tag "${plan.name}"
    container params.cpg_container
    // the VCF twice (before and after reheadering), and 20 GB to spare. A stub run's compose writes no VCF to size
    disk { 1.GB * ((2 * (file(vcf).exists() ? file(vcf).size() : 0)).intdiv(1000000000) + 21) }

    input:
    // vcf: the dataset's VCF, as a gs:// URI. Not staged: it's copied into scratch, then deleted
    tuple val(plan), val(vcf)

    output:
    tuple val(plan), val(plan.seqr_output)

    script:
    def (pairs, expected) = participantLists(plan)
    def subset = plan.seqr_sgs != plan.sgs
    """
    ${shellHelpers()}

    scratch=\$(mktemp -d)
    trap 'rm -rf "\$scratch"' EXIT

    # SG ID, then the participant ID that replaces it in the header
    printf '%s\\t%s\\n' ${pairs} > sg_to_participant.txt
    # the participant IDs the seqr VCF's header must hold, in order
    printf '%s\\n' ${expected} > expected_participants.txt

    gcloud storage cp ${vcf} \$scratch/input.vcf.bgz
    bcftools reheader --samples sg_to_participant.txt --output \$scratch/seqr.vcf.bgz \$scratch/input.vcf.bgz
    rm \$scratch/input.vcf.bgz

    if ${subset}; then
        # keep only the expected participant IDs, dropping the SGs left out (still under their SG IDs), and only the
        # rows where a kept participant has an alt allele
        mv \$scratch/seqr.vcf.bgz \$scratch/reheadered.vcf.bgz
        bcftools view --no-version --no-update --samples-file expected_participants.txt --min-ac 1 \\
            --threads ${task.cpus} -Oz -o \$scratch/seqr.vcf.bgz \$scratch/reheadered.vcf.bgz
        rm \$scratch/reheadered.vcf.bgz
    fi

    # the header holds exactly the expected participant IDs, in order: no SG ID is left
    check_header_ids \$scratch/seqr.vcf.bgz expected_participants.txt \\
        "${plan.name}: the seqr VCF's header IDs aren't the expected participant IDs"

    bcftools index --tbi --threads ${task.cpus} \$scratch/seqr.vcf.bgz
    gcloud storage cp \$scratch/seqr.vcf.bgz ${plan.seqr_output}
    gcloud storage cp \$scratch/seqr.vcf.bgz.tbi ${plan.seqr_output}.tbi
    """

    stub:
    def (pairs, _expected) = participantLists(plan)
    """
    printf '%s\\t%s\\n' ${pairs} > sg_to_participant.txt
    echo "would reheader ${vcf} with participant IDs, to ${plan.seqr_output}"
    """
}

/*
 * Registers a dataset's VCF, made by this run, in the dataset's own Metamist project, as a dataset_vcf analysis linked
 * to every SG in it (plan.sgs). registration holds the run's sequencing_type and ar_guid. A retry only repeats the
 * registration: the VCF is already written.
 */
process REGISTER_DATASET_VCF {
    tag "${plan.name}"
    container params.cpg_container

    input:
    tuple val(plan), val(vcf)
    val registration

    output:
    tuple val(plan), val(vcf)

    script:
    registerDatasetVcf(plan, vcf, registration, '')

    stub:
    """
    echo ${registerDatasetVcf(plan, vcf, registration, '--dry')}
    """
}

def registerDatasetVcf(plan, vcf, registration, dry) {
    def meta = ["sequencing_type=${registration.sequencing_type}", "ar-guid=${registration.ar_guid}"]
    "python3 -m cpg_utils.metamist_registration ${dry} --project ${plan.metamist_project} --output ${vcf} " +
        "--type dataset_vcf --sgs ${plan.sgs.join(' ')} --meta ${meta.join(' ')}"
}
