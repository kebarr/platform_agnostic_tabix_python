"""Pure-Python tabix (.tbi) index writer for BGZF-compressed VCF files.

Avoids a dependency on htslib (pysam, the tabix binary), which has no native
Windows support.

Specifications (https://github.com/samtools/hts-specs):
- tabix.pdf, "The Tabix index file format": the .tbi layout written below.
- SAMv1.pdf section 4.1, "The BGZF compression format": virtual offsets.
- SAMv1.pdf section 5, "Indexing BAM": the binning scheme and linear index,
  which tabix reuses unchanged.

How a tabix index works, in brief:
1. The VCF is BGZF-compressed: a series of independent gzip blocks, each
   holding at most 64 KiB of uncompressed data. Any byte in the uncompressed
   file can be addressed by a 64-bit "virtual offset":
   (compressed offset of the block's start << 16) | (offset within the block).
   A reader seeks to the block, decompresses only that block, then skips into it.
2. The genome is divided into a fixed hierarchy of bins (one 512 Mbp bin, then
   8 x 64 Mbp, 64 x 8 Mbp, 512 x 1 Mbp, 4096 x 128 kbp, 32768 x 16 kbp). Each
   record is assigned to the smallest bin that wholly contains it. For each bin
   the index stores "chunks": virtual offset ranges of the file holding that
   bin's records.
3. To query a region, a reader lists every bin that could overlap it (at most
   one per level, plus neighbours at lower levels), reads those bins' chunks,
   and parses the records in them, discarding any that don't actually overlap.
4. Large bins can hold records far from the query. The "linear index" stores,
   for every 16 kbp window, the lowest virtual offset of any record overlapping
   that window. Chunks that end before that offset are skipped.
"""

import os
import struct
from typing import Dict, List, Optional, Tuple, Union

from Bio import bgzf  # type: ignore

# Header fields (tabix spec). format=2 tells readers the file is VCF, so they
# use VCF coordinate rules (1-based POS, end derived from REF / INFO END).
_TBI_FORMAT_VCF = 2
# 1-based column numbers of sequence name and start (CHROM=1, POS=2). An end
# column of 0 means "no end column": for VCF the end is computed from REF.
_COL_SEQ, _COL_BEG, _COL_END = 1, 2, 0
# Lines beginning with this character are header lines and are not indexed.
_META_CHAR = ord("#")

# Smallest bins and linear-index windows are 2^14 = 16 kbp.
_MIN_SHIFT = 14
# The top-level bin (bin 0) spans 2^29 = 512 Mbp, the most a .tbi can address.
# Longer contigs require the CSI index format, which has configurable depth.
_MAX_POS = 1 << 29
# Pseudo-bin number, one above the highest real bin (37448), used by htslib to
# store per-contig summary data. Defined for BAI in SAMv1 section 5.2; htslib
# also writes it to .tbi files. Readers that don't know it ignore it.
_META_BIN = 37450

Chunk = List[int]  # [start virtual offset, end virtual offset)


def _reg2bin(beg: int, end: int) -> int:
    """Smallest bin wholly containing the 0-based half-open interval [beg, end).

    Direct translation of reg2bin() in SAMv1 section 5.3. Bins are numbered
    level by level, so each level's first bin number is the count of all bins
    in the levels above: (8^level - 1) / 7.
    """
    end -= 1  # convert to the inclusive end the algorithm expects
    # Level 5: 16 kbp bins, numbered 4681 to 37448. If start and end fall in
    # the same 16 kbp window (same value after >> 14), the record fits in it.
    if beg >> 14 == end >> 14:
        return ((1 << 15) - 1) // 7 + (beg >> 14)
    # Level 4: 128 kbp bins, numbered 585 to 4680.
    if beg >> 17 == end >> 17:
        return ((1 << 12) - 1) // 7 + (beg >> 17)
    # Level 3: 1 Mbp bins, numbered 73 to 584.
    if beg >> 20 == end >> 20:
        return ((1 << 9) - 1) // 7 + (beg >> 20)
    # Level 2: 8 Mbp bins, numbered 9 to 72.
    if beg >> 23 == end >> 23:
        return ((1 << 6) - 1) // 7 + (beg >> 23)
    # Level 1: 64 Mbp bins, numbered 1 to 8.
    if beg >> 26 == end >> 26:
        return ((1 << 3) - 1) // 7 + (beg >> 26)
    # Level 0: the single 512 Mbp bin.
    return 0


def _vcf_interval(fields: List[bytes]) -> Tuple[int, int]:
    """0-based half-open interval covered by a VCF record, as htslib computes it.

    The index must use exactly the interval a reader would use, or overlapping
    records can be missed (e.g. a deletion starting just before the region).
    """
    # VCF POS is 1-based; the binning scheme works in 0-based coordinates.
    beg = int(fields[1]) - 1
    # A record covers every reference base in REF, so a 5 bp deletion with
    # REF=ACGTA spans 5 bp even though it has one POS.
    end = beg + len(fields[3])
    # INFO END= overrides REF length (structural variants, gVCF blocks), where
    # REF is a single padding base but the variant spans a longer region.
    if len(fields) > 7 and b"END=" in fields[7]:
        for item in fields[7].split(b";"):
            if item.startswith(b"END="):
                # END is 1-based inclusive, which equals the 0-based exclusive end.
                info_end = int(item[4:])
                if info_end > beg:
                    end = info_end
                break
    # Guarantee a non-empty interval, which _reg2bin requires.
    return beg, max(end, beg + 1)


class _RefIndex:
    """Bins and linear index for a single reference sequence (contig).

    The .tbi stores one such section per contig, in the order the contig names
    appear in the header.
    """

    def __init__(self) -> None:
        # bin number -> list of chunks holding that bin's records
        self.bins: Dict[int, List[Chunk]] = {}
        # Linear index: one virtual offset per 16 kbp window (None until set).
        self.linear: List[Optional[int]] = []
        # Summary data for the _META_BIN pseudo-bin.
        self.off_beg: Optional[int] = None
        self.off_end = 0
        self.n_records = 0
        # Start of the previous record, to check the file is sorted.
        self.last_beg = -1

    def add(self, beg: int, end: int, voff_beg: int, voff_end: int) -> None:
        chunks = self.bins.setdefault(_reg2bin(beg, end), [])
        # Consecutive records in the same bin form one chunk. Because the file
        # is sorted, a run of records in one bin is contiguous in the file, and
        # a reader decompresses and scans the whole chunk in one pass. A new
        # chunk starts whenever a record from another bin interrupts the run.
        if chunks and chunks[-1][1] == voff_beg:
            chunks[-1][1] = voff_end
        else:
            chunks.append([voff_beg, voff_end])

        # Linear index (SAMv1 section 5.1.3): for each 16 kbp window that this
        # record overlaps, record the record's offset if no earlier record has
        # set it. Since records are sorted, the first offset written is the
        # lowest offset of any record that overlaps the window.
        win_end = (end - 1) >> _MIN_SHIFT
        if len(self.linear) <= win_end:
            self.linear.extend([None] * (win_end + 1 - len(self.linear)))
        for w in range(beg >> _MIN_SHIFT, win_end + 1):
            if self.linear[w] is None:
                self.linear[w] = voff_beg

        if self.off_beg is None:
            self.off_beg = voff_beg
        self.off_end = voff_end
        self.n_records += 1

    def linear_filled(self) -> List[int]:
        # Windows with no records would otherwise be 0, which tells a reader to
        # scan from the start of the file. Instead an empty window takes the next
        # window's offset, as htslib does: nothing before that offset can
        # overlap the empty window.
        out = list(self.linear)
        for i in range(len(out) - 2, -1, -1):
            if out[i] is None:
                out[i] = out[i + 1]
        return [0 if v is None else v for v in out]


class TabixIndexer:
    """Accumulate VCF records and their BGZF virtual offsets, then write a .tbi.

    Records must be coordinate-sorted, with each contig in one contiguous block.
    Readers rely on this: they stop scanning a chunk once they reach a record
    starting beyond the query region.
    """

    def __init__(self) -> None:
        # Insertion-ordered, so contig order matches the order in the file.
        self._refs: Dict[bytes, _RefIndex] = {}
        self._current: Optional[bytes] = None

    def add(self, line: bytes, voff_beg: int, voff_end: int) -> None:
        """Index one line. Header lines (starting with '#') are ignored.

        voff_beg and voff_end are the BGZF virtual offsets of the start of this
        line and of the start of the next line.
        """
        if not line or line[0] == _META_CHAR:
            return
        # Only CHROM, POS, REF and INFO are needed, so don't split sample columns.
        fields = line.rstrip(b"\r\n").split(b"\t", 8)
        chrom = fields[0]
        beg, end = _vcf_interval(fields)
        if end > _MAX_POS:
            raise ValueError(
                f"{chrom.decode()}:{beg + 1} exceeds the tabix limit of {_MAX_POS:,} "
                "bp; a CSI index would be needed."
            )

        if chrom != self._current:
            # Each contig has a single index section, so its records must not
            # be split across the file.
            if chrom in self._refs:
                raise ValueError(f"Contig {chrom.decode()!r} is not contiguous.")
            self._refs[chrom] = _RefIndex()
            self._current = chrom
        ref = self._refs[chrom]
        if beg < ref.last_beg:
            raise ValueError(f"VCF is not sorted at {chrom.decode()}:{beg + 1}.")
        ref.last_beg = beg
        ref.add(beg, end, voff_beg, voff_end)

    def write(self, path: Union[str, os.PathLike]) -> None:
        # All integers are little-endian (struct "<"): i = int32, I = uint32,
        # Q = uint64, matching the type column of the tabix spec's table.
        # Contig names are stored as one block of NUL-terminated strings. A
        # contig's position in this list is the reference ID its section uses.
        names = b"".join(name + b"\0" for name in self._refs)
        parts = [
            # Magic string identifying a tabix index.
            b"TBI\1",
            struct.pack(
                "<8i",
                len(self._refs),  # n_ref: number of contigs
                _TBI_FORMAT_VCF,  # format
                _COL_SEQ,  # col_seq
                _COL_BEG,  # col_beg
                _COL_END,  # col_end
                _META_CHAR,  # meta
                0,  # skip: number of leading lines to ignore
                len(names),  # l_nm: length of the names block in bytes
            ),
            names,
        ]
        # One section per contig, in the same order as the names block.
        for ref in self._refs.values():
            # n_bin, counting the pseudo-bin.
            parts.append(struct.pack("<i", len(ref.bins) + 1))
            for bin_id in sorted(ref.bins):
                chunks = ref.bins[bin_id]
                # Bin number then n_chunk, then each chunk as (cnk_beg, cnk_end).
                parts.append(struct.pack("<Ii", bin_id, len(chunks)))
                parts.extend(struct.pack("<QQ", c[0], c[1]) for c in chunks)
            # Pseudo-bin: laid out as a bin with two "chunks", but holding
            # (first record offset, end of last record offset) and
            # (records with coordinates, records without).
            parts.append(
                struct.pack(
                    "<IiQQQQ",
                    _META_BIN,
                    2,
                    ref.off_beg or 0,
                    ref.off_end,
                    ref.n_records,
                    0,  # unmapped records
                )
            )
            # n_intv then the linear index offsets (ioff), one per 16 kbp window.
            linear = ref.linear_filled()
            parts.append(struct.pack(f"<i{len(linear)}Q", len(linear), *linear))
        # Optional trailing n_no_coor: records with no coordinate (none in VCF).
        parts.append(struct.pack("<Q", 0))

        # The spec requires the .tbi itself to be BGZF-compressed; BgzfWriter
        # also appends the standard empty end-of-file block on close.
        with bgzf.BgzfWriter(path, "wb") as f:
            f.write(b"".join(parts))


def index_vcf(
    vcf_path: Union[str, os.PathLike],
    index_path: Optional[Union[str, os.PathLike]] = None,
) -> str:
    """Write a tabix index for an existing BGZF-compressed VCF.

    Returns the index path, which defaults to ``vcf_path + ".tbi"``. A plain
    gzip file will not work: its offsets cannot be expressed as virtual offsets.
    """
    index_path = os.fspath(index_path or f"{os.fspath(vcf_path)}.tbi")
    indexer = TabixIndexer()
    with bgzf.BgzfReader(vcf_path, "rb") as f:
        # BgzfReader.tell() returns the virtual offset of the next byte to read.
        voff = f.tell()
        for line in iter(f.readline, b""):
            # Offset just after this line, which is also the next line's start.
            # At a block boundary Biopython returns (next block, 0) rather than
            # (this block, block length), so it equals the next line's start
            # and adjacent records can be merged into one chunk.
            next_voff = f.tell()
            indexer.add(line, voff, next_voff)
            voff = next_voff
    indexer.write(index_path)
    return index_path
