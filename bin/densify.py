#!/usr/bin/env python3

"""Hail script, run on the Dataproc cluster by submit_hail.py: one VDS -> a dense MT and three VCF exports.

Ported from cpg-flow-seqr-loader's CreateDenseMtFromVdsWithHail stage (scripts/densify_VDS_to_MT.py):
- the VDS is read on the densify intervals, densified, and filtered to variant sites, then checkpointed
- GATK-style INFO fields are computed and multiallelics are split, each split row keeping only its own alt's
  allele-specific INFO, giving the dense MT
- the MT is exported as a directory of whole fragments, each a valid VCF with every SG's genotypes
- the MT's rows are exported twice, as a directory of sites-only shards:
  - header per shard: each shard is a valid VCF, so the shards can be processed on their own (VEP, VQSR)
  - separate header: the shards concatenate, after the header, into one VCF (e.g. for VQSR training)

The nth whole fragment holds the same sites as the nth sites-only shard. Each export writes a shard-manifest.txt into
its directory, listing its shards or fragments.

Each step is skipped if its output is complete, so a rerun resumes. The checkpoint and the MT are intermediate
outputs in the temp bucket, kept only for that.
"""

import argparse
import logging

import hail as hl
from cpg_utils import to_path
from nf_combine_hail.intervals import read_bed_file_as_intervals
from nf_combine_hail.sparse_mt import default_compute_info
from nf_combine_hail.vcf import adjust_vcf_incompatible_types

logger = logging.getLogger(__name__)

SHARD_MANIFEST = 'shard-manifest.txt'

# INFO arrays from default_compute_info holding one value per alt allele of the unsplit site
PER_ALT_INFO_FIELDS = [
    'AS_QUALapprox',
    'AS_VarDP',
    'AS_ReadPosRankSum',
    'AS_MQRankSum',
    'AS_MQ',
    'AS_QD',
    'AS_FS',
    'AS_SOR',
    'AS_pab_max',
    'AC',
    'AC_raw',
]
# INFO arrays that describe the whole site, kept as they are on each split row
SITE_ARRAY_INFO_FIELDS = ['SB']

# Entry fields exported in the whole fragments. sparse_split_multi rebuilds GT, PGT, AD, PL and GQ for each split
# row from the local fields; DP, PID and PS describe the sample, not an allele, so hold on any row
EXPORTED_ENTRY_FIELDS = ['GT', 'GQ', 'DP', 'AD', 'PL', 'PGT', 'PID', 'PS']
# Entry fields left out of the whole fragments, as sparse_split_multi copies them onto each split row unchanged:
# - PG, GP: Number=G, indexed by the sample's own gVCF alleles (<NON_REF> included), not the site's or the row's
# - SB: the sample's strand bias, summed over all its alts, so not this row's alt's (already in INFO SB, FS, SOR)
# - MIN_DP, RGQ: reference block fields
# As GATK's GenotypeGVCFs, which drops SB and MIN_DP from its genotypes
UNSPLIT_ENTRY_FIELDS = ['SB', 'PG', 'GP', 'MIN_DP', 'RGQ']

# FORMAT header lines for the entry arrays. Hail sets a field's Number from its type, so every array is Number=.,
# and htslib warns that PL should be Number=G. A field missing from the MT is left out of the header
FORMAT_METADATA = {
    'AD': {
        'Number': 'R',
        'Type': 'Integer',
        'Description': 'Allelic depths for the ref and alt alleles in the order listed',
    },
    'PL': {
        'Number': 'G',
        'Type': 'Integer',
        'Description': 'Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification',
    },
}


def get_arguments() -> argparse.Namespace:
    """Parses the command line, as built by the DENSIFY process.

    Returns:
        The parsed arguments.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--vds', required=True, help='The VDS to densify')
    parser.add_argument('--intervals', required=True, help='Regions BED to read the VDS on')
    parser.add_argument('--checkpoint', required=True, help='MT checkpoint written after densifying')
    parser.add_argument('--out', required=True, help='The dense MT to write')
    parser.add_argument('--sites_only', required=True, help='Directory of header-per-shard sites-only shards')
    parser.add_argument('--separate_header', required=True, help='Directory of separate-header sites-only shards')
    parser.add_argument('--whole_fragments', required=True, help='Directory of whole fragments, with genotypes')
    return parser.parse_args()


def mt_is_complete(mt_path: str) -> bool:
    """Checks whether a MatrixTable is fully written: Hail writes _SUCCESS at its root last.

    Args:
        mt_path: The MT path.

    Returns:
        True if the MT is complete.
    """
    return to_path(f'{mt_path}/_SUCCESS').exists()


def densify(vds_path: str, intervals_path: str, checkpoint_path: str) -> hl.MatrixTable:
    """Densifies a VDS, keeps its variant sites, and checkpoints the result.

    Args:
        vds_path: The VDS.
        intervals_path: Regions BED, setting the MT's partitions.
        checkpoint_path: Where to checkpoint the dense MT.

    Returns:
        The checkpointed MT.
    """
    vds = hl.vds.read_vds(vds_path, intervals=read_bed_file_as_intervals(intervals_path))
    mt = hl.vds.to_dense_mt(vds)

    # remove monoallelic sites, and sites that are non-ref in no sample
    mt = mt.filter_rows((hl.len(mt.alleles) > 1) & (hl.agg.any(mt.LGT.is_non_ref())))

    # site-level DP, named to avoid a collision with the entry field
    mt = mt.annotate_rows(
        site_dp=hl.agg.sum(mt.DP),
        ANS=hl.agg.count_where(hl.is_defined(mt.LGT)) * 2,
    )
    return mt.checkpoint(checkpoint_path, overwrite=True)


def annotate_and_split(mt: hl.MatrixTable) -> hl.MatrixTable:
    """Adds GATK-style INFO fields to the dense MT, drops the gVCF INFO, and splits multiallelics by allele.

    Args:
        mt: The dense MT, from densify.

    Returns:
        The annotated, split MT.
    """
    info_ht = default_compute_info(mt, site_annotations=True, n_partitions=mt.n_partitions())
    info_ht = info_ht.annotate(info=info_ht.info.annotate(DP=mt.rows()[info_ht.key].site_dp))

    # VQSR can't parse pipe-delimited AS_VarDP (e.g. VarDP=|132.1|140.2): it reads one string value, and fails
    # on the second allele. So no field is pipe-delimited
    info_ht = adjust_vcf_incompatible_types(info_ht, pipe_delimited_annotations=[])

    mt = mt.annotate_rows(info=info_ht[mt.row_key].info)
    mt = mt.drop('gvcf_info')

    logger.info('Splitting multiallelics, in a sparse way')
    mt = select_split_allele(hl.experimental.sparse_split_multi(mt))

    # raw AC/AF/AN for this row's alt, from the split GT. call_stats puts the ref allele first, so drop it.
    # AC stays as default_compute_info's adj count; AC_raw is replaced by the same count from the split GT
    call_stats = hl.agg.call_stats(mt.GT, mt.alleles)
    return mt.annotate_rows(
        info=mt.info.annotate(
            AC_raw=call_stats.AC[1:],
            AF=call_stats.AF[1:],
            AN=call_stats.AN,
        ),
    )


def select_split_allele(mt: hl.MatrixTable) -> hl.MatrixTable:
    """Cuts each split row's allele-specific INFO down to its own alt allele.

    sparse_split_multi copies the unsplit site's INFO onto every split row unchanged, so each row carries the
    values for all of the site's alts. GATK reads an allele-specific value by the alt's position in the record,
    which is always the first in a biallelic row, so without this every split row gets the first alt's values.

    Args:
        mt: The split MT, with a_index, and INFO from default_compute_info after adjust_vcf_incompatible_types.

    Returns:
        The MT, with one value per allele-specific INFO field on each row.

    Raises:
        ValueError: If the INFO has an array field not known to be per-alt or site-level.
    """
    info = mt.info
    arrays = [field for field, dtype in info.dtype.items() if isinstance(dtype, hl.tarray)]
    unknown = sorted(set(arrays) - set(PER_ALT_INFO_FIELDS) - set(SITE_ARRAY_INFO_FIELDS))
    if unknown:
        raise ValueError(f'INFO arrays neither per-alt nor site-level, so not split by allele: {unknown}')

    # a_index is the row's alt in the unsplit site's alleles, so its value is at a_index - 1 among the alts
    selected = {field: info[field][mt.a_index - 1 : mt.a_index] for field in PER_ALT_INFO_FIELDS if field in info}
    if 'AS_SB_TABLE' in info:
        # a string by now, 'ref|alt1|alt2...' (adjust_vcf_incompatible_types): keep the ref and this alt
        tables = info.AS_SB_TABLE.split(r'\|')
        selected['AS_SB_TABLE'] = tables[0] + '|' + tables[mt.a_index]
    return mt.annotate_rows(info=info.annotate(**selected))


def drop_unsplit_entries(mt: hl.MatrixTable) -> hl.MatrixTable:
    """Drops the entry fields that sparse_split_multi doesn't split, which would be wrong on a split row.

    Done at export rather than in annotate_and_split, so a dense MT written by an earlier attempt is exported the
    same way.

    Args:
        mt: The split MT.

    Returns:
        The MT, with only the entry fields that hold on a split row.

    Raises:
        ValueError: If the MT has an entry field not known to be split or unsplit.
    """
    unknown = sorted(set(mt.entry) - set(EXPORTED_ENTRY_FIELDS) - set(UNSPLIT_ENTRY_FIELDS))
    if unknown:
        raise ValueError(f'Entry fields neither split nor known to be unsplit, so not exported: {unknown}')
    return mt.drop(*[field for field in UNSPLIT_ENTRY_FIELDS if field in mt.entry])


def drop_duplicate_samples(mt: hl.MatrixTable) -> hl.MatrixTable:
    """Drops repeated sample columns, keeping the first column for each sample ID.

    A stopgap until duplicate SGs are caught before the combiner. Only the columns are dropped: row annotations
    computed from the dense MT (INFO AC, AN, AF, DP, AS_* ...) still count the duplicate copies.

    Args:
        mt: The dense MT, keyed by s.

    Returns:
        The MT, with one column per sample ID.
    """
    first_index: dict[str, int] = {}
    drop_indices: list[int] = []
    for index, sample_id in enumerate(mt.s.collect()):
        if sample_id in first_index:
            drop_indices.append(index)
        else:
            first_index[sample_id] = index

    if not drop_indices:
        return mt

    logger.warning(f'Dropping {len(drop_indices)} duplicate sample columns, at column indices {drop_indices}')
    mt = mt.add_col_index('_col_index')
    drop_set = hl.literal(set(drop_indices), dtype=hl.tset(mt._col_index.dtype))
    mt = mt.filter_cols(~drop_set.contains(mt._col_index))
    return mt.drop('_col_index')


def export_vcf_shards(
    sites: hl.Table | hl.MatrixTable,
    out_dir: str,
    parallel: str,
    metadata: dict | None = None,
) -> None:
    """Exports a VCF as a directory of sites-only shards or whole fragments, unless an earlier attempt finished it.

    The manifest is written last, so a directory without one is a partial export, which is removed
    before exporting again.

    Args:
        sites: The HT/MT's rows.
        out_dir: The directory to write.
        parallel: Hail's export_vcf parallel mode, 'header_per_shard' or 'separate_header'.
        metadata: Header lines' Number, Type and Description, as Hail's export_vcf takes them.
    """
    if to_path(f'{out_dir}/{SHARD_MANIFEST}').exists():
        logger.info(f'Reusing {out_dir}, written by an earlier attempt')
        return
    if to_path(out_dir).exists():
        logger.info(f'Removing the partial export at {out_dir}')
        to_path(out_dir).rmtree()
    logger.info(f'Writing a VCF export ({parallel}) to {out_dir}')
    hl.export_vcf(sites, out_dir, tabix=True, parallel=parallel, metadata=metadata)


def main() -> None:
    """Writes the dense MT, then its whole fragments and both sites-only shard exports, reusing what's finished."""
    args = get_arguments()
    hl.init(default_reference='GRCh38')

    if mt_is_complete(args.out):
        logger.info(f'Reusing {args.out}, written by an earlier attempt')
    else:
        if mt_is_complete(args.checkpoint):
            logger.info(f'Resuming from the densified checkpoint {args.checkpoint}')
            mt = hl.read_matrix_table(args.checkpoint)
        else:
            logger.info(f'Densifying {args.vds}, checkpointing to {args.checkpoint}')
            mt = densify(args.vds, args.intervals, args.checkpoint)
        logger.info(f'Writing the dense MT to {args.out}')
        annotate_and_split(mt).write(args.out, overwrite=True)

    # the whole fragments, with genotypes
    whole_vcf = drop_duplicate_samples(hl.read_matrix_table(args.out))
    export_vcf_shards(
        drop_unsplit_entries(whole_vcf),
        args.whole_fragments,
        parallel='header_per_shard',
        metadata={'format': FORMAT_METADATA},
    )

    # then the sites-only shards, for VQSR training and application
    sites = whole_vcf.rows()
    export_vcf_shards(sites, args.sites_only, parallel='header_per_shard')
    export_vcf_shards(sites, args.separate_header, parallel='separate_header')


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO, format='%(levelname)s %(message)s')
    main()
