"""Pure-Python tabix (.tbi) index writer for BGZF-compressed VCF files.

Avoids a dependency on htslib (pysam, the tabix binary), which has no native
Windows support. Format reference: hts-specs, "The Tabix index file format".
"""

import os
import struct
from typing import Dict, List, Optional, Tuple, Union

from Bio import bgzf  # type: ignore

# Tabix header constants for VCF.
_TBI_FORMAT_VCF = 2
_COL_SEQ, _COL_BEG, _COL_END = 1, 2, 0
_META_CHAR = ord("#")

# Binning scheme: 16 kb minimum bin, 6 levels, 2^29 bp maximum coordinate.
_MIN_SHIFT = 14
_MAX_POS = 1 << 29
# Pseudo-bin htslib uses for per-reference metadata (offsets, record counts).
_META_BIN = 37450

Chunk = List[int]  # [start virtual offset, end virtual offset]


def _reg2bin(beg: int, end: int) -> int:
    """Smallest bin wholly containing the 0-based half-open interval [beg, end)."""
    end -= 1
    if beg >> 14 == end >> 14:
        return ((1 << 15) - 1) // 7 + (beg >> 14)
    if beg >> 17 == end >> 17:
        return ((1 << 12) - 1) // 7 + (beg >> 17)
    if beg >> 20 == end >> 20:
        return ((1 << 9) - 1) // 7 + (beg >> 20)
    if beg >> 23 == end >> 23:
        return ((1 << 6) - 1) // 7 + (beg >> 23)
    if beg >> 26 == end >> 26:
        return ((1 << 3) - 1) // 7 + (beg >> 26)
    return 0


def _vcf_interval(fields: List[bytes]) -> Tuple[int, int]:
    """0-based half-open interval covered by a VCF record, as htslib computes it."""
    beg = int(fields[1]) - 1
    end = beg + len(fields[3])
    # INFO END= overrides REF length (structural variants, gVCF blocks).
    if len(fields) > 7 and b"END=" in fields[7]:
        for item in fields[7].split(b";"):
            if item.startswith(b"END="):
                info_end = int(item[4:])
                if info_end > beg:
                    end = info_end
                break
    return beg, max(end, beg + 1)


class _RefIndex:
    """Bins and linear index for a single reference sequence."""

    def __init__(self) -> None:
        self.bins: Dict[int, List[Chunk]] = {}
        self.linear: List[Optional[int]] = []
        self.off_beg: Optional[int] = None
        self.off_end = 0
        self.n_records = 0
        self.last_beg = -1

    def add(self, beg: int, end: int, voff_beg: int, voff_end: int) -> None:
        chunks = self.bins.setdefault(_reg2bin(beg, end), [])
        # Extend the previous chunk if this record follows it directly.
        if chunks and chunks[-1][1] == voff_beg:
            chunks[-1][1] = voff_end
        else:
            chunks.append([voff_beg, voff_end])

        # Linear index: lowest offset of any record overlapping each 16 kb window.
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
        # Empty windows take the next window's offset, as htslib does.
        out = list(self.linear)
        for i in range(len(out) - 2, -1, -1):
            if out[i] is None:
                out[i] = out[i + 1]
        return [0 if v is None else v for v in out]


class TabixIndexer:
    """Accumulate VCF records and their BGZF virtual offsets, then write a .tbi.

    Records must be coordinate-sorted, with each contig in one contiguous block.
    """

    def __init__(self) -> None:
        self._refs: Dict[bytes, _RefIndex] = {}
        self._current: Optional[bytes] = None

    def add(self, line: bytes, voff_beg: int, voff_end: int) -> None:
        """Index one line. Header lines (starting with '#') are ignored."""
        if not line or line[0] == _META_CHAR:
            return
        fields = line.rstrip(b"\r\n").split(b"\t", 8)
        chrom = fields[0]
        beg, end = _vcf_interval(fields)
        if end > _MAX_POS:
            raise ValueError(
                f"{chrom.decode()}:{beg + 1} exceeds the tabix limit of {_MAX_POS:,} "
                "bp; a CSI index would be needed."
            )

        if chrom != self._current:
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
        names = b"".join(name + b"\0" for name in self._refs)
        parts = [
            b"TBI\1",
            struct.pack(
                "<8i",
                len(self._refs),
                _TBI_FORMAT_VCF,
                _COL_SEQ,
                _COL_BEG,
                _COL_END,
                _META_CHAR,
                0,  # lines to skip
                len(names),
            ),
            names,
        ]
        for ref in self._refs.values():
            parts.append(struct.pack("<i", len(ref.bins) + 1))
            for bin_id in sorted(ref.bins):
                chunks = ref.bins[bin_id]
                parts.append(struct.pack("<Ii", bin_id, len(chunks)))
                parts.extend(struct.pack("<QQ", c[0], c[1]) for c in chunks)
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
            linear = ref.linear_filled()
            parts.append(struct.pack(f"<i{len(linear)}Q", len(linear), *linear))
        parts.append(struct.pack("<Q", 0))  # records with no coordinate

        with bgzf.BgzfWriter(path, "wb") as f:
            f.write(b"".join(parts))


def index_vcf(
    vcf_path: Union[str, os.PathLike],
    index_path: Optional[Union[str, os.PathLike]] = None,
) -> str:
    """Write a tabix index for an existing BGZF-compressed VCF.

    Returns the index path, which defaults to ``vcf_path + ".tbi"``.
    """
    index_path = os.fspath(index_path or f"{os.fspath(vcf_path)}.tbi")
    indexer = TabixIndexer()
    with bgzf.BgzfReader(vcf_path, "rb") as f:
        voff = f.tell()
        for line in iter(f.readline, b""):
            next_voff = f.tell()
            indexer.add(line, voff, next_voff)
            voff = next_voff
    indexer.write(index_path)
    return index_path
