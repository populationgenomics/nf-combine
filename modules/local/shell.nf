/*
 * bash shared by every process script that runs gcloud or bcftools in the cpg container: put ${shellHelpers()} at the
 * top of the script. It unsets CLOUDSDK_PYTHON, turns off gcloud's parallel composite uploads at standard access
 * (params.accessLevel), and defines:
 *
 * - strip_eof FILE: cuts the BGZF EOF block off the end of FILE, after checking it's there. bcftools ends every
 *   bgzipped file with one, and htsjdk (GATK) reads one in the middle of a file as the end of the file, so it's cut
 *   from everything that's composed but the final EOF block.
 * - split_eof FILE EOF_OUT: as strip_eof, and writes the EOF block to EOF_OUT, to go last in a compose.
 * - compressed_header_size VCF: the size, in bytes, of VCF's header compressed alone, without its EOF block: where
 *   its records start, if bcftools wrote it.
 * - check_header_ids VCF EXPECTED MESSAGE: fails with MESSAGE unless VCF's header IDs (the IDs heading its genotype
 *   columns, SG or participant IDs) are EXPECTED's lines, in order.
 * - retry COMMAND...: runs COMMAND up to 3 times, 5 then 10 seconds apart, until it succeeds; fails if none does. For
 *   gcloud calls that fail transiently, such as "You do not currently have an active account selected" when several
 *   start at once on a fresh VM. Only for commands that are safe to repeat: a failed gcloud storage cp is.
 */
def shellHelpers() {
    // standard access can't use parallel composite uploads; full and test can. An env var, as gcloud reads every
    // property from one, so it costs no gcloud start-up and leaves gcloud's config alone
    def compositeUploads = params.accessLevel == 'standard'
        ? '\n    export CLOUDSDK_STORAGE_PARALLEL_COMPOSITE_UPLOAD_ENABLED=False\n'
        : ''
    '''
    # something in the Google Batch runtime sets CLOUDSDK_PYTHON=/usr/bin/python3, absent in this image; let gcloud
    # find its own
    unset CLOUDSDK_PYTHON
''' + compositeUploads + '''

    bgzf_eof=1f8b08040000000000ff0600424302001b0003000000000000000000
    bgzf_eof_size=28

    strip_eof() {
        if [[ $(tail -c $bgzf_eof_size "$1" | od -An -tx1 | tr -d ' \\n') != $bgzf_eof ]]; then
            echo "$1 doesn't end in a BGZF EOF block" >&2
            exit 1
        fi
        truncate -s $(( $(wc -c < "$1") - bgzf_eof_size )) "$1"
    }

    split_eof() {
        tail -c $bgzf_eof_size "$1" > "$2"
        strip_eof "$1"
    }

    compressed_header_size() {
        echo $(( $(bcftools view --no-version -h -Oz "$1" | wc -c) - bgzf_eof_size ))
    }

    check_header_ids() {
        if ! diff <(bcftools query -l "$1") "$2"; then
            echo "$3" >&2
            exit 1
        fi
    }

    # the command runs as an if's condition, where -e doesn't apply, so its failure is caught here and not fatal
    retry() {
        local attempt
        for attempt in 1 2 3; do
            if "$@"; then
                return 0
            fi
            echo "attempt $attempt of 3 failed: $*" >&2
            if (( attempt < 3 )); then
                sleep $(( attempt * 5 ))
            fi
        done
        return 1
    }
    '''
}
