"""
Tests for whatshap haplotagphase module
"""

import pytest

from whatshap.cli.haplotagphase import compute_votes, consensus, run_haplotagphase
from whatshap.core import Read

from whatshap.vcf import VcfReader, BiallelicVcfVariant


def test_haplotagphase(tmpdir):
    outvcf = tmpdir.join("output.vcf")
    run_haplotagphase(
        variant_file="tests/data/pacbio/variants_haplotagphase.vcf",
        alignment_file="tests/data/pacbio/haplotagged.bam",
        reference="tests/data/pacbio/reference.fasta",
        output=outvcf,
    )
    tables = list(VcfReader(outvcf, phases=True, mav=True))
    for table in tables:
        assert len(table.phases) == 1
        n_unphased = sum(1 for phase in table.phases[0] if phase is None)
        assert n_unphased == 5


def test_nomav_haplototagphase(tmpdir):
    outvcf = tmpdir.join("output.vcf")
    run_haplotagphase(
        variant_file="tests/data/pacbio/variants_haplotagphase.vcf",
        alignment_file="tests/data/pacbio/haplotagged.bam",
        reference="tests/data/pacbio/reference.fasta",
        output=outvcf,
        mav=False,
    )
    tables = list(VcfReader(outvcf, phases=True, mav=True))
    for table in tables:
        assert len(table.phases) == 1
        print([phase for phase in table.phases[0]])
        n_unphased = sum(1 for phase in table.phases[0] if phase is None)
        assert n_unphased == 7


def test_compute_votes():
    a = Read("a", 60, 0, 0, 0, "", 1, 1)
    a.add_variant(1, 0, 30)
    a.add_variant(2, 0, 10)
    a.add_variant(3, 0, 50)
    b = Read("b", 60, 0, 0, 0, "", 2, 1)
    b.add_variant(1, 1, 20)
    b.add_variant(2, 0, 30)
    b.add_variant(3, 0, 90)
    c = Read("c", 60, 0, 0, 0, "", 1, 2)
    c.add_variant(1, 1, 20)
    c.add_variant(3, 0, 10)
    d = Read("d", 60, 0, 0, 0, "", 0, 2)
    d.add_variant(1, 0, 30)
    d.add_variant(2, 0, 10)
    d.add_variant(3, 0, 50)
    e = Read("d", 60, 0, 0, 0, "", 1, 0)
    e.add_variant(1, 0, 30)
    e.add_variant(2, 0, 10)
    e.add_variant(3, 0, 50)
    expected_votes = {
        1: {(0, 0): 50, (0, 1): 0, (1, 1): 20, (1, 0): 0},
        2: {(0, 0): 10, (0, 1): 30},
    }
    votes = compute_votes(
        {1: False, 2: False, 3: True},
        [a, b, c],
        allele_to_id={
            1: {0: 0, 1: 1},
            2: {0: 0, 1: 1},
            3: {0: 0, 1: 1},
        },
    )
    assert votes == expected_votes


@pytest.mark.parametrize(
    "cutoff,phased_lengths",
    [
        (0, [3, 9, 10, 11, 20]),
        (3, [3]),
        (9, [3, 9]),
        (10, [3, 9, 10]),
        (20, [3, 9, 10, 11, 20]),
    ],
)
@pytest.mark.parametrize("before", [False, True])
def test_consensus_cut_homopolymers(cutoff, phased_lengths, before):
    """Variants next to homopolymers longer than the cutoff are not phased"""
    refseq = ""
    position_to_length = {}
    for length in [3, 9, 10, 11, 20]:
        if before:
            refseq += "CG" + length * "A"
            position_to_length[len(refseq) - 1] = length
        else:
            refseq += "CG"
            position_to_length[len(refseq) - 1] = length
            refseq += length * "A"
    refseq += "CG"

    super_reads, _ = consensus(
        only_indels=False,
        gap_threshold=70,
        cut_homopolymers=cutoff,
        refseq=refseq,
        change={
            pos: BiallelicVcfVariant(pos, refseq[pos], refseq[pos] + "T")
            for pos in position_to_length
        },
        phased=dict.fromkeys(position_to_length),
        votes={pos: {(0, 0): 30, (0, 1): 0} for pos in position_to_length},
        id_to_allele={pos: {0: 0, 1: 1} for pos in position_to_length},
    )

    for read in super_reads:
        assert [position_to_length[variant.position] for variant in read] == phased_lengths
