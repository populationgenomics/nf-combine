#!/usr/bin/env python3

"""Merges the tabix indexes of dataset fragments into one index for the dataset VCF composed from them.

The dataset VCF is the header object, then each fragment with its own header and EOF block trimmed off, in genomic
order, then one EOF block. Every virtual offset in a fragment's index is shifted by the distance its data moved, from
just after its own header to its place in the dataset VCF. This is htsjdk's BinningIndex.merge algorithm, except that
contigs are matched by name: an htslib index lists only the contigs its fragment holds, so the same contig can have a
different position in each fragment's index.

This relies on each fragment's first record starting a new BGZF block, as htslib's writers flush after the header.
If it doesn't, the trimmed header would take part of the first record's block with it, so the merge stops.

--fragments lists one fragment per line, in genomic order: its .tbi, its header size and its trimmed data size, in
bytes, separated by tabs. Fragments with no data are skipped.
"""

import argparse
import gzip
import logging
import struct
import zlib
from dataclasses import dataclass, field

logger = logging.getLogger(__name__)

TBI_MAGIC = b'TBI\x01'

# htslib's pseudo-bin holding a contig's first and last virtual offsets, and its mapped and unmapped record counts
META_BIN = 37450

# the BGZF end-of-file marker block
BGZF_EOF = bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000')

# the most uncompressed bytes written to one BGZF block, as htslib does
BGZF_BLOCK_DATA = 0xFF00

# a virtual offset's low 16 bits are the offset within the uncompressed block
UNCOMPRESSED_BITS = 16


@dataclass
class Contig:
    """One contig's share of an index."""

    bins: dict[int, list[tuple[int, int]]] = field(default_factory=dict)
    linear: list[int] = field(default_factory=list)
    # META_BIN's two pairs: (first, last) virtual offsets, and (mapped, unmapped) record counts
    meta: tuple[tuple[int, int], tuple[int, int]] | None = None


@dataclass
class Index:
    """A tabix index: its column configuration, its contigs in index order, and its count of unplaced records."""

    config: tuple[int, ...]
    contigs: dict[str, Contig]
    n_no_coor: int | None


class Reader:
    """Reads little-endian values from a decompressed index in order."""

    def __init__(self, data: bytes):
        self.data = data
        self.pos = 0

    def read(self, fmt: str) -> tuple:
        values = struct.unpack_from(f'<{fmt}', self.data, self.pos)
        self.pos += struct.calcsize(f'<{fmt}')
        return values

    def at_end(self) -> bool:
        return self.pos >= len(self.data)


def read_index(path: str) -> Index:
    """Parses a .tbi file.

    Args:
        path: The index, BGZF-compressed as htslib writes it.

    Returns:
        The parsed index.

    Raises:
        ValueError: If the file isn't a tabix index.
    """
    with gzip.open(path, 'rb') as f:
        reader = Reader(f.read())
    if reader.data[:4] != TBI_MAGIC:
        raise ValueError(f'{path} is not a tabix index')
    reader.pos = 4
    n_ref, *config, names_length = reader.read('8i')
    names = reader.data[reader.pos : reader.pos + names_length].split(b'\0')[:n_ref]
    reader.pos += names_length

    contigs = {}
    for name in names:
        contig = Contig()
        (n_bin,) = reader.read('i')
        for _ in range(n_bin):
            bin_id, n_chunk = reader.read('Ii')
            chunks = [reader.read('QQ') for _ in range(n_chunk)]
            if bin_id == META_BIN:
                contig.meta = (chunks[0], chunks[1])
            else:
                contig.bins[bin_id] = chunks
        (n_intv,) = reader.read('i')
        contig.linear = list(reader.read(f'{n_intv}Q'))
        contigs[name.decode()] = contig
    n_no_coor = None if reader.at_end() else reader.read('Q')[0]
    return Index(tuple(config), contigs, n_no_coor)


def first_record_offset(index: Index) -> int:
    """The virtual offset of the index's first record: the lowest start of any chunk."""
    return min(start for contig in index.contigs.values() for chunks in contig.bins.values() for start, _ in chunks)


def merge(header_size: int, fragments: list[tuple[str, int, int]]) -> Index:
    """Merges fragment indexes into the index of the dataset VCF composed from them.

    Args:
        header_size: The size of the header object the dataset VCF starts with.
        fragments: Each fragment's .tbi path, header size and trimmed data size, in genomic order.

    Returns:
        The merged index.

    Raises:
        ValueError: If a fragment's first record doesn't start a BGZF block, or no fragment holds any data.
    """
    merged: Index | None = None
    data_start = header_size
    for tbi, fragment_header_size, data_size in fragments:
        if data_size == 0:
            logger.info(f'Skipping {tbi}: its fragment is empty')
            continue
        index = read_index(tbi)
        if first_record_offset(index) != fragment_header_size << UNCOMPRESSED_BITS:
            raise ValueError(
                f"{tbi}: the fragment's first record doesn't start a BGZF block right after its "
                f'{fragment_header_size}-byte header, so its header cannot be trimmed off'
            )
        shift = (data_start - fragment_header_size) << UNCOMPRESSED_BITS
        if merged is None:
            merged = Index(index.config, {}, None)
        for name, contig in index.contigs.items():
            add_contig(merged.contigs.setdefault(name, Contig()), contig, shift)
        if index.n_no_coor is not None:
            merged.n_no_coor = (merged.n_no_coor or 0) + index.n_no_coor
        data_start += data_size
    if merged is None:
        raise ValueError('No fragment holds any data')
    return merged


def add_contig(merged: Contig, contig: Contig, shift: int) -> None:
    """Adds one fragment's share of a contig, with its virtual offsets shifted, to the merged contig."""
    for bin_id, chunks in contig.bins.items():
        merged.bins.setdefault(bin_id, []).extend((start + shift, end + shift) for start, end in chunks)

    # a window's entry is the lowest offset of any record overlapping it, so the lowest across fragments wins
    shifted = [offset + shift for offset in contig.linear]
    common = min(len(merged.linear), len(shifted))
    merged.linear = [min(a, b) for a, b in zip(merged.linear[:common], shifted[:common], strict=True)] + (
        merged.linear[common:] or shifted[common:]
    )

    if contig.meta is not None:
        (first, last), (mapped, unmapped) = contig.meta
        first, last = first + shift, last + shift
        if merged.meta is not None:
            (merged_first, merged_last), (merged_mapped, merged_unmapped) = merged.meta
            first, last = min(first, merged_first), max(last, merged_last)
            mapped, unmapped = mapped + merged_mapped, unmapped + merged_unmapped
        merged.meta = ((first, last), (mapped, unmapped))


def serialise(index: Index) -> bytes:
    """Encodes an index in the .tbi layout, uncompressed."""
    names = b''.join(name.encode() + b'\0' for name in index.contigs)
    parts = [TBI_MAGIC, struct.pack('<8i', len(index.contigs), *index.config, len(names)), names]
    for contig in index.contigs.values():
        bins = dict(contig.bins)
        if contig.meta is not None:
            bins[META_BIN] = list(contig.meta)
        parts.append(struct.pack('<i', len(bins)))
        for bin_id, chunks in bins.items():
            parts.append(struct.pack('<Ii', bin_id, len(chunks)))
            parts.extend(struct.pack('<QQ', start, end) for start, end in chunks)
        parts.append(struct.pack(f'<i{len(contig.linear)}Q', len(contig.linear), *contig.linear))
    if index.n_no_coor is not None:
        parts.append(struct.pack('<Q', index.n_no_coor))
    return b''.join(parts)


def bgzf_compress(data: bytes) -> bytes:
    """Compresses data into BGZF blocks, ending with the EOF block, as htslib expects of an index."""
    blocks = []
    for i in range(0, len(data), BGZF_BLOCK_DATA):
        block = data[i : i + BGZF_BLOCK_DATA]
        compressor = zlib.compressobj(zlib.Z_DEFAULT_COMPRESSION, zlib.DEFLATED, -15)
        deflated = compressor.compress(block) + compressor.flush()
        # gzip header with the BC extra field, whose value is the block's total size minus 1
        header = struct.pack('<4BI2BH2BHH', 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, 18 + len(deflated) + 8 - 1)
        blocks.append(header + deflated + struct.pack('<II', zlib.crc32(block), len(block)))
    return b''.join([*blocks, BGZF_EOF])


def read_fragments(path: str) -> list[tuple[str, int, int]]:
    """Parses the --fragments file into (tbi, header size, data size) rows."""
    fragments = []
    with open(path) as f:
        for line in f:
            if line.strip():
                tbi, fragment_header_size, data_size = line.rstrip('\n').split('\t')
                fragments.append((tbi, int(fragment_header_size), int(data_size)))
    return fragments


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--header_size', type=int, required=True, help='Size of the header object, in bytes')
    parser.add_argument('--fragments', required=True, help='TSV of each fragment: .tbi, header size, data size')
    parser.add_argument('--output', required=True, help='Where to write the merged .tbi')
    args = parser.parse_args(argv)

    index = merge(args.header_size, read_fragments(args.fragments))
    with open(args.output, 'wb') as f:
        f.write(bgzf_compress(serialise(index)))


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO)
    main()
