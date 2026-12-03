import random

import pytest
from Bio import bgzf  # type: ignore

from malariagen_data.tabix import TabixIndexer, index_vcf

# htslib is only used here as a reference reader for the index we write.
pysam = pytest.importorskip("pysam")

_HEADER = (
    "##fileformat=VCFv4.3\n"
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
    "##contig=<ID=2R>\n##contig=<ID=X>\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
)


def _write_vcf(path, records):
    with bgzf.BgzfWriter(str(path), "wb") as f:
        f.write(_HEADER.encode())
        for chrom, pos, ref, info in records:
            f.write(f"{chrom}\t{pos}\t.\t{ref}\tT\t.\t.\t{info}\n".encode())


def _random_records(rng):
    records = []
    for chrom, length in (("2R", 5_000_000), ("X", 300_000)):
        for pos in sorted(rng.sample(range(1, length), 5_000)):
            ref = rng.choice(["A", "ACGT", "A" * 50])
            info = (
                f"END={pos + rng.randint(1, 100_000)}" if rng.random() < 0.01 else "."
            )
            records.append((chrom, pos, ref, info))
    return records


def test_index_matches_brute_force_overlap(tmp_path):
    rng = random.Random(0)
    records = _random_records(rng)
    vcf = tmp_path / "test.vcf.gz"
    _write_vcf(vcf, records)
    index_vcf(vcf)

    tbx = pysam.TabixFile(str(vcf))
    assert tbx.contigs == ["2R", "X"]
    for _ in range(500):
        chrom = rng.choice(["2R", "X"])
        start = rng.randrange(5_000_000)
        stop = start + rng.choice([1, 1_000, 100_000])
        got = [int(line.split("\t")[1]) for line in tbx.fetch(chrom, start, stop)]
        expected = []
        for c, pos, ref, info in records:
            end = pos - 1 + len(ref)
            if info.startswith("END="):
                end = int(info[4:])
            if c == chrom and pos - 1 < stop and end > start:
                expected.append(pos)
        assert got == expected


def test_unsorted_raises():
    indexer = TabixIndexer()
    indexer.add(b"2R\t100\t.\tA\tT\n", 0, 10)
    with pytest.raises(ValueError, match="not sorted"):
        indexer.add(b"2R\t50\t.\tA\tT\n", 10, 20)


def test_non_contiguous_contig_raises():
    indexer = TabixIndexer()
    indexer.add(b"2R\t100\t.\tA\tT\n", 0, 10)
    indexer.add(b"X\t100\t.\tA\tT\n", 10, 20)
    with pytest.raises(ValueError, match="not contiguous"):
        indexer.add(b"2R\t200\t.\tA\tT\n", 20, 30)
