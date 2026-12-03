"""bin/merge_tbi.py: a merged index finds the same records in a composed dataset VCF as tabix's own index does.

Fragments are real bgzipped VCFs cut by bcftools, composed the way GCS compose joins them: the dataset header object,
then each fragment with its header and EOF block trimmed off, then one EOF block.
"""

import random
import shutil
import subprocess
from pathlib import Path

import pytest
from merge_tbi import main

pytestmark = pytest.mark.skipif(
    any(shutil.which(tool) is None for tool in ('bcftools', 'tabix', 'bgzip')),
    reason='bcftools, tabix or bgzip not installed',
)

BGZF_EOF = bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000')

CONTIGS = {'chr1': 1_000_000, 'chr2': 500_000, 'chr3': 800_000, 'chr4': 300_000}
SAMPLES = [f'S{i}' for i in range(20)]


def write_callset(path: Path) -> None:
    """An uncompressed VCF dense enough to span many BGZF blocks, bins and linear-index windows per contig.

    Every 25th record is a long symbolic deletion, so some records overlap windows and fragments after their start.
    chr4 is in the header but has no records, and chr3 has no records between 300 kb and 320 kb.
    """
    rng = random.Random(42)  # noqa: S311 - a fixed seed, not cryptography
    lines = [
        '##fileformat=VCFv4.2',
        *(f'##contig=<ID={name},length={length}>' for name, length in CONTIGS.items()),
        '##ALT=<ID=DEL,Description="Deletion">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '\t'.join(['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT', *SAMPLES]),
    ]
    for contig in ('chr1', 'chr2', 'chr3'):
        pos = 0
        while (pos := pos + rng.randint(50, 400)) < CONTIGS[contig] - 50_000:
            if contig == 'chr3' and 300_000 < pos <= 320_000:
                continue
            gts = [rng.choice(['0/0', '0/1', '1/1', './.', './1']) for _ in SAMPLES]
            if pos % 25 == 0:
                alt, info = '<DEL>', f'END={pos + rng.randint(1_000, 40_000)}'
            else:
                alt, info = rng.choice('CGT'), '.'
            lines.append('\t'.join([contig, str(pos), '.', 'A', alt, '.', 'PASS', info, 'GT', *gts]))
    path.write_text('\n'.join(lines) + '\n')


def bgzipped_header(vcf: Path, out: Path) -> int:
    """Writes the VCF's header as a header object (no EOF block), and returns its size."""
    subprocess.run(['bcftools', 'view', '--no-version', '-h', '-Oz', '-o', out, vcf], check=True)
    data = out.read_bytes()
    assert data.endswith(BGZF_EOF)
    out.write_bytes(data[: -len(BGZF_EOF)])
    return out.stat().st_size


def cut_fragment(vcf: Path, region: str, out: Path) -> tuple[Path, int, bytes]:
    """Cuts one fragment with bcftools, indexed as it's written.

    Returns:
        Its .tbi, its header size, and its data with header and EOF block trimmed off.
    """
    subprocess.run(
        ['bcftools', 'view', '--no-version', '-t', region, '--targets-overlap', 'pos', '-Oz', '-W=tbi', '-o', out, vcf],
        check=True,
    )
    header_size = bgzipped_header(out, out.with_suffix('.header'))
    data = out.read_bytes()
    assert data.endswith(BGZF_EOF)
    return Path(f'{out}.tbi'), header_size, data[header_size : -len(BGZF_EOF)]


def compose(tmp_path: Path, regions: list[str]) -> tuple[Path, Path]:
    """Cuts a fragment per region, composes them under a dataset header, and merges their indexes.

    The dataset header has an extra line, so it isn't the same size as the fragments' headers, as a dataset or seqr
    header in the pipeline wouldn't be.

    Returns:
        The composed VCF indexed by merge_tbi, and an identical copy of it indexed by tabix.
    """
    callset = tmp_path / 'callset.vcf'
    write_callset(callset)
    dataset_header = tmp_path / 'dataset_header.vcf'
    header_lines = [line for line in callset.read_text().splitlines(keepends=True) if line.startswith('#')]
    dataset_header.write_text(''.join([header_lines[0], '##dataset=ds\n', *header_lines[1:]]))
    header_object = tmp_path / 'header.vcf.bgz'
    header_size = bgzipped_header(dataset_header, header_object)

    rows, body = [], b''
    for i, region in enumerate(regions):
        tbi, fragment_header_size, data = cut_fragment(callset, region, tmp_path / f'part-{i}.vcf.bgz')
        rows.append(f'{tbi}\t{fragment_header_size}\t{len(data)}\n')
        body += data
    fragments = tmp_path / 'fragments.tsv'
    fragments.write_text(''.join(rows))

    merged = tmp_path / 'merged' / 'ds.vcf.bgz'
    tabixed = tmp_path / 'tabixed' / 'ds.vcf.bgz'
    for path in (merged, tabixed):
        path.parent.mkdir()
        path.write_bytes(header_object.read_bytes() + body + BGZF_EOF)
    subprocess.run(['tabix', '-p', 'vcf', tabixed], check=True)

    main(['--header_size', str(header_size), '--fragments', str(fragments), '--output', f'{merged}.tbi'])
    return merged, tabixed


def query(vcf: Path, region: str) -> list[str]:
    result = subprocess.run(['bcftools', 'view', '-H', '-r', region, vcf], check=True, capture_output=True, text=True)
    return result.stdout.splitlines()


def query_regions() -> list[str]:
    """Whole contigs, regions across each fragment boundary, and many random regions of all sizes."""
    rng = random.Random(7)  # noqa: S311
    regions = [
        'chr1', 'chr2', 'chr3',
        'chr1:199000-201000', 'chr1:200001-200001', 'chr1:440000-460000',
        'chr1:900000-1000000', 'chr2:1-5000', 'chr3:290000-330000', 'chr3:305000-315000',
    ]  # fmt: skip
    for _ in range(150):
        contig = rng.choice(['chr1', 'chr2', 'chr3'])
        start = rng.randint(1, CONTIGS[contig])
        regions.append(f'{contig}:{start}-{start + rng.choice([1, 100, 5_000, 50_000, 300_000])}')
    return regions


def assert_same_records(merged: Path, tabixed: Path) -> None:
    found = 0
    for region in query_regions():
        records = query(tabixed, region)
        assert query(merged, region) == records, region
        found += len(records)
    assert found > 10_000


def test_merged_index_finds_the_same_records_as_tabix(tmp_path):
    # chr1 is split across fragments, and one fragment runs from chr1 into chr2
    regions = ['chr1:1-200000', 'chr1:200001-450000', 'chr1:450001-1000000,chr2', 'chr3']
    merged, tabixed = compose(tmp_path, regions)
    assert_same_records(merged, tabixed)


def test_empty_fragments_are_skipped(tmp_path):
    # chr3 has no records between 300 kb and 320 kb, and chr4 has none at all
    regions = [
        'chr1:1-500000',
        'chr1:500001-1000000,chr2',
        'chr3:1-300000',
        'chr3:300001-320000',
        'chr3:320001-800000',
        'chr4',
    ]
    merged, tabixed = compose(tmp_path, regions)
    assert_same_records(merged, tabixed)


def test_a_fragment_whose_first_record_shares_a_block_with_its_header_fails(tmp_path):
    # bgzip --binary doesn't align blocks with lines, so a small VCF's header and records share one BGZF block
    callset = tmp_path / 'callset.vcf'
    write_callset(callset)
    unflushed = tmp_path / 'unflushed.vcf.bgz'
    subprocess.run(
        ['bcftools', 'view', '--no-version', '-t', 'chr2:1-2000', callset, '-o', tmp_path / 'small.vcf'], check=True
    )
    unflushed.write_bytes(
        subprocess.run(['bgzip', '--binary', '-c', tmp_path / 'small.vcf'], check=True, capture_output=True).stdout
    )
    subprocess.run(['tabix', '-p', 'vcf', unflushed], check=True)
    header_size = bgzipped_header(callset, tmp_path / 'header.vcf.bgz')

    fragments = tmp_path / 'fragments.tsv'
    data_size = unflushed.stat().st_size - header_size - len(BGZF_EOF)
    fragments.write_text(f'{unflushed}.tbi\t{header_size}\t{data_size}\n')
    with pytest.raises(ValueError, match="doesn't start a BGZF block"):
        main(['--header_size', str(header_size), '--fragments', str(fragments), '--output', str(tmp_path / 'out.tbi')])
