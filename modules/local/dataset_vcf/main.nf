/*
 * bash: strip_eof FILE cuts the BGZF EOF block off the end of FILE, after checking it's there. bcftools ends every
 * bgzipped file with one, and htsjdk (GATK) reads one in the middle of a file as the end of the file, so it's cut
 * from everything that's composed but the final eof.bgz
 */
def stripEof() {
    '''
    strip_eof() {
        if [[ $(tail -c 28 "$1" | od -An -tx1 | tr -d ' \\n') != 1f8b08040000000000ff0600424302001b0003000000000000000000 ]]; then
            echo "$1 doesn't end in a BGZF EOF block" >&2
            exit 1
        fi
        truncate -s $(( $(wc -c < "$1") - 28 )) "$1"
    }
    '''
}

/*
 * One chunk of a VDS's annotated fragments (its VQSR checkpoint) -> each dataset's fragments of them, in one
 * `bcftools +split` pass per annotated fragment. fragments holds each annotated fragment's position in the checkpoint
 * and its URI, in genomic order; datasets holds each dataset being split (planDatasetVcfs() in main.nf: only those
 * missing a dataset or seqr VCF), as its name, its fragment_dir, in its temp bucket, and its SGs, sorted.
 *
 * The annotated fragments are copied, one at a time, into a scratch directory on the task's disk (not the work
 * directory, which would keep them), and split there. +split writes each dataset's SGs in the groups file's order, so
 * in plan.sgs' order, and keeps only the rows where one of them has an alt allele: `GT~"[1-9]"` matches
 * `view --min-ac 1`, where `GT="alt"` would drop rows whose only alt-carrying genotypes are half-missing (`./1`).
 * Every INFO field, AC and AN included, is left as computed across the whole callset, and each row holds a single
 * alt (densify.py splits them), so a row is kept or dropped whole. Each dataset fragment is indexed as it's written.
 *
 * Each dataset fragment that holds any records is uploaded to its dataset's fragment_dir as its records alone: its
 * header and EOF block are cut off, so it composes straight after the dataset VCF's header (COMPOSE_DATASET_VCF). It's
 * named for its annotated fragment, and its index is uploaded beside it. fragments.tsv lists every dataset fragment,
 * empty or not: dataset, position, name, header size and data size, in bytes. Each dataset's header is kept, as
 * <dataset>.header.vcf, to head its dataset and seqr VCFs. A dataset fragment's header is the one bcftools rewrites
 * from it, as the size the merged index needs is that of its compressed header blocks (bin/merge_tbi.py checks it).
 */
process SPLIT_DATASET_FRAGMENTS {
    tag "${key} chunk ${chunk}"
    container params.cpg_container
    // one annotated fragment at a time, so the largest one in the chunk, 4 times over for it, its dataset fragments
    // and their headroom, and 20 GB to spare
    disk { 1.GB * ((4 * fragments.collect { fragment -> file(fragment[1]).size() }.max()).intdiv(1000000000) + 21) }

    input:
    tuple val(key), val(chunk), val(fragments), val(datasets)

    output:
    tuple val(key), val(chunk), path('fragments.tsv'), emit: fragments
    tuple val(key), val(chunk), path('*.header.vcf'), emit: headers

    script:
    def groups = datasets.collectMany { dataset -> dataset.sgs.collect { sg -> "${sg} ${dataset.dataset}" } }.join(' ')
    """
    # something in the Batch runtime sets CLOUDSDK_PYTHON=/usr/bin/python3, absent in this image; let gcloud find its own
    unset CLOUDSDK_PYTHON
    ${stripEof()}

    scratch=\$(mktemp -d)
    trap 'rm -rf "\$scratch"' EXIT

    # SG, kept as named, dataset: +split writes <dataset>.vcf.gz for each, its samples in this order
    printf '%s\\t-\\t%s\\n' ${groups} > groups.txt

    positions=(${fragments.collect { fragment -> fragment[0] }.join(' ')})
    uris=(${fragments.collect { fragment -> fragment[1] }.join(' ')})
    datasets=(${datasets.collect { dataset -> dataset.dataset }.join(' ')})
    dirs=(${datasets.collect { dataset -> dataset.fragment_dir }.join(' ')})

    : > fragments.tsv
    for i in \${!uris[@]}; do
        name=\$(basename \${uris[i]} .annotated.vcf.bgz).vcf.bgz
        gcloud storage cp \${uris[i]} \$scratch/annotated.vcf.bgz
        bcftools +split -G groups.txt -i 'GT~"[1-9]"' -Oz -W=tbi -o \$scratch/split \$scratch/annotated.vcf.bgz
        rm \$scratch/annotated.vcf.bgz

        for j in \${!datasets[@]}; do
            dataset=\${datasets[j]}
            vcf=\$scratch/split/\$dataset.vcf.gz
            # every dataset fragment of a dataset has the same header
            if [[ ! -e \$dataset.header.vcf ]]; then
                bcftools view --no-version -h \$vcf > \$dataset.header.vcf
            fi
            # its compressed header blocks: the same header, compressed alone, without its EOF block
            header_size=\$(( \$(bcftools view --no-version -h -Oz \$vcf | wc -c) - 28 ))
            strip_eof \$vcf
            data_size=\$(( \$(wc -c < \$vcf) - header_size ))
            if (( data_size > 0 )); then
                tail -c +\$(( header_size + 1 )) \$vcf | gcloud storage cp - \${dirs[j]}/\$name
                gcloud storage cp \$vcf.tbi \${dirs[j]}/\$name.tbi
            fi
            printf '%s\\t%s\\t%s\\t%s\\t%s\\n' \$dataset \${positions[i]} \$name \$header_size \$data_size >> fragments.tsv
        done
        rm -r \$scratch/split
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
 * One dataset's fragments -> its dataset VCF at plan.final_output, unless it exists, and, for a seqr_vcf dataset, its
 * seqr VCF at plan.seqr_output, unless that exists. plan comes from planDatasetVcfs() in main.nf. header is the
 * dataset fragments' header (SPLIT_DATASET_FRAGMENTS), and fragments lists each dataset fragment, in genomic order, as
 * its name in plan.fragment_dir, its header size and its data size.
 *
 * No VCF is downloaded. The dataset fragments that hold any records are joined into one body by GCS compose
 * (bin/write_compose_script.py), in the dataset's temp bucket, as a compose can't cross buckets. Each VCF is then
 * composed there from its header, the body and an EOF block, and copied to the dataset's bucket. The seqr VCF's header
 * is the dataset header with each SG renamed to its participant (plan.participants).
 *
 * Each VCF's index is merged from the dataset fragments' indexes (bin/merge_tbi.py), which shifts each fragment's
 * virtual offsets by where its records land in the composed VCF, so it needs the size of the header they follow.
 * The dataset VCF's index is copied first, then the VCF, so if the VCF exists it's complete and indexed; the seqr VCF
 * goes first, then its index, so if the index exists the seqr VCF is complete (planDatasetVcfs()).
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
    def make_vcf = !plan.done
    def make_seqr = plan.seqr_output && !plan.seqr_done
    def dir = plan.temp_dir
    // SG -> participant pairs, and the participants in the VCF's sample order (plan.sgs), to check the result
    def pairs = make_seqr ? plan.sgs.collect { sg -> "'${sg}' '${plan.participants[sg]}'" }.join(' ') : ''
    def participants = make_seqr ? plan.sgs.collect { sg -> "'${plan.participants[sg]}'" }.join(' ') : ''
    def dataset_vcf = """
    # the index first: if the VCF exists, it's complete and indexed
    gcloud storage objects compose ${dir}/header.vcf.bgz ${dir}/body.vcf.bgz ${dir}/eof.bgz ${dir}/dataset.vcf.bgz
    gcloud storage cp dataset.vcf.bgz.tbi ${plan.final_output}.tbi
    gcloud storage cp ${dir}/dataset.vcf.bgz ${plan.final_output}
    """
    def seqr_header = """
    # the dataset header, with each SG renamed to its participant
    printf '%s\\t%s\\n' ${pairs} > participants.txt
    printf '%s\\n' ${participants} > expected_participants.txt
    bcftools reheader --samples participants.txt --output seqr_header.vcf ${header}
    bcftools query -l seqr_header.vcf > seqr_samples.txt
    if ! diff seqr_samples.txt expected_participants.txt; then
        echo "${plan.name}: the seqr header's samples aren't the expected participants" >&2
        exit 1
    fi
    bcftools view --no-version -Oz -o seqr_header.vcf.bgz seqr_header.vcf
    strip_eof seqr_header.vcf.bgz
    merge_tbi.py --header_size \$(wc -c < seqr_header.vcf.bgz) --fragments fragments.tsv --output seqr.vcf.bgz.tbi
    gcloud storage cp seqr_header.vcf.bgz ${dir}/seqr_header.vcf.bgz
    """
    def seqr_vcf = """
    # the index last: if it exists, the seqr VCF is complete
    gcloud storage objects compose ${dir}/seqr_header.vcf.bgz ${dir}/body.vcf.bgz ${dir}/eof.bgz ${dir}/seqr.vcf.bgz
    gcloud storage cp ${dir}/seqr.vcf.bgz ${plan.seqr_output}
    gcloud storage cp seqr.vcf.bgz.tbi ${plan.seqr_output}.tbi
    """
    """
    # something in the Batch runtime sets CLOUDSDK_PYTHON=/usr/bin/python3, absent in this image; let gcloud find its own
    unset CLOUDSDK_PYTHON
    ${stripEof()}

    # printf is a builtin, so the line length isn't limited
    printf '%s\\n' ${parts.collect { fragment -> "${plan.fragment_dir}/${fragment.name}" }.join(' ')} > bodies.txt
    if [[ ! -s bodies.txt ]]; then
        echo "${plan.name}: no dataset fragment holds any records" >&2
        exit 1
    fi

    # exactly the dataset's SGs, in order
    printf '%s\\n' ${plan.sgs.join(' ')} > expected_samples.txt
    bcftools query -l ${header} > samples.txt
    if ! diff samples.txt expected_samples.txt; then
        echo "${plan.name}: the dataset fragments' samples aren't the dataset's SGs" >&2
        exit 1
    fi

    # the header, compressed alone, without its EOF block, to go first in the compose; and the EOF block, to go last
    bcftools view --no-version -Oz -o header.vcf.bgz ${header}
    tail -c 28 header.vcf.bgz > eof.bgz
    strip_eof header.vcf.bgz
    gcloud storage cp header.vcf.bgz eof.bgz ${dir}/

    # the dataset fragments' indexes, merged into the index of a VCF with records after this header
    printf '%s\\n' ${parts.collect { fragment -> "${plan.fragment_dir}/${fragment.name}.tbi" }.join(' ')} > tbis.txt
    mkdir tbis
    gcloud storage cp -I tbis/ < tbis.txt
    printf '%s\\t%s\\t%s\\n' ${parts.collect { fragment -> "tbis/${fragment.name}.tbi ${fragment.header_size} ${fragment.data_size}" }.join(' ')} > fragments.tsv
    merge_tbi.py --header_size \$(wc -c < header.vcf.bgz) --fragments fragments.tsv --output dataset.vcf.bgz.tbi
    ${make_seqr ? seqr_header : ''}
    # the body: every dataset fragment's records, in genomic order
    write_compose_script.py \\
        --manifest bodies.txt \\
        --output ${dir}/body.vcf.bgz \\
        --temp_dir ${dir}/intermediates \\
        --script compose.sh
    bash compose.sh
    ${make_vcf ? dataset_vcf : ''}
    ${make_seqr ? seqr_vcf : ''}
    """

    stub:
    def outputs = [plan.done ? null : plan.final_output, plan.seqr_output && !plan.seqr_done ? plan.seqr_output : null]
    """
    echo "would compose ${fragments.count { fragment -> fragment.data_size > 0 }} fragments of ${plan.dataset} in ${plan.temp_dir}, to ${outputs.findAll { output -> output }.join(' and ')}"
    """
}

/*
 * A dataset's VCF -> the same VCF with each SG's sample renamed to its participant's primary external ID (from the
 * sample sheet), indexed, at plan.seqr_output. Only for the datasets in params.seqr_vcf, and only the fallback: when
 * the dataset VCF exists but its seqr VCF doesn't, and there's no VQSR checkpoint to compose the seqr VCF from
 * (COMPOSE_DATASET_VCF), as the temp bucket's lifecycle rules have removed it.
 *
 * The VCF is copied into a scratch directory on the task's disk (not the work directory, which would keep it), and
 * everything there is deleted when the task ends, whether or not it succeeds. bcftools reheader only rewrites the
 * header and copies the rest of the file block by block, but it writes a new file, so the disk holds two copies.
 * The index is uploaded last: if it exists, the VCF is complete (planDatasetVcfs() in main.nf).
 */
process REHEADER_VCF {
    tag "${plan.name}"
    container params.cpg_container
    // the VCF twice (before and after reheadering), and 20 GB to spare
    disk { 1.GB * ((2 * file(vcf).size()).intdiv(1000000000) + 21) }

    input:
    // vcf: the dataset's VCF, as a gs:// URI. Not staged: it's copied into scratch, then deleted
    tuple val(plan), val(vcf)

    output:
    tuple val(plan), val(plan.seqr_output)

    script:
    // SG -> participant pairs, and the participants in the VCF's sample order (plan.sgs), to check the result
    def pairs = plan.sgs.collect { sg -> "'${sg}' '${plan.participants[sg]}'" }.join(' ')
    def expected = plan.sgs.collect { sg -> "'${plan.participants[sg]}'" }.join(' ')
    """
    # something in the Batch runtime sets CLOUDSDK_PYTHON=/usr/bin/python3, absent in this image; let gcloud find its own
    unset CLOUDSDK_PYTHON

    scratch=\$(mktemp -d)
    trap 'rm -rf "\$scratch"' EXIT

    printf '%s\\t%s\\n' ${pairs} > participants.txt
    printf '%s\\n' ${expected} > expected_samples.txt

    gcloud storage cp ${vcf} \$scratch/input.vcf.bgz
    bcftools reheader --samples participants.txt --output \$scratch/seqr.vcf.bgz \$scratch/input.vcf.bgz
    rm \$scratch/input.vcf.bgz

    # every sample renamed, in the same order
    bcftools query -l \$scratch/seqr.vcf.bgz > samples.txt
    if ! diff samples.txt expected_samples.txt; then
        echo "${plan.name}: the reheadered VCF's samples aren't the expected participants" >&2
        exit 1
    fi

    bcftools index --tbi --threads ${task.cpus} \$scratch/seqr.vcf.bgz
    gcloud storage cp \$scratch/seqr.vcf.bgz ${plan.seqr_output}
    gcloud storage cp \$scratch/seqr.vcf.bgz.tbi ${plan.seqr_output}.tbi
    """

    stub:
    """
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
