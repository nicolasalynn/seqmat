"""generate_protein stops at the first in-frame stop of the (mutated) mRNA."""
import random
from unittest.mock import patch

import pysam
import pytest

from seqmat import Transcript
from seqmat.seqmat import clear_fasta_cache

COMP = str.maketrans("ACGT", "TGCA")
# Independent oracle: a codon table built here, not imported from seqmat.
_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: _AA[16 * i + 4 * j + k]
         for i, a in enumerate(_B) for j, b in enumerate(_B) for k, c in enumerate(_B)}


def oracle_protein(mrna_from_tis: str) -> str:
    out = []
    for i in range(0, len(mrna_from_tis) - 2, 3):
        aa = CODON[mrna_from_tis[i:i + 3]]
        if aa == "*":
            break
        out.append(aa)
    return "".join(out)


# Plus-strand layout (1-based): exon1 101-150, exon2 301-400, TIS 120, TTS 350.
# Coding = 31 nt of exon1 + 50 nt of exon2 = 81 nt = ATG + 25 x GCT + TAA.
CDS = "ATG" + "GCT" * 25 + "TAA"
UTR3 = "GCAGCATGA" + "C" * 41          # stop-loss reads Q, A, A then TGA
UTR5 = "C" * 19                         # 101-119


def _genome():
    rng = random.Random(7)
    s = list("".join(rng.choices("ACGT", k=2000)))
    exonic = UTR5 + CDS + UTR3          # 19 + 81 + 50 = 150 nt of exon
    pos = list(range(101, 151)) + list(range(301, 401))
    for p, b in zip(pos, exonic):
        s[p - 1] = b
    return "".join(s)


def _write(tmp_path, seq):
    fa = tmp_path / "toy.fa"
    fa.write_text(">chr1\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
    pysam.faidx(str(fa))
    return fa


@pytest.fixture
def plus_genome(tmp_path):
    seq = _genome()
    fa = _write(tmp_path, seq)
    clear_fasta_cache()
    with patch("seqmat.transcript.get_organism_config", return_value={"fasta_full_genome": str(fa)}):
        yield seq
    clear_fasta_cache()


@pytest.fixture
def minus_genome(tmp_path):
    # Mirror the plus layout onto the minus strand: reverse-complement the whole
    # chromosome, so position p on plus becomes 2001 - p on minus.
    seq = _genome().translate(COMP)[::-1]
    fa = _write(tmp_path, seq)
    clear_fasta_cache()
    with patch("seqmat.transcript.get_organism_config", return_value={"fasta_full_genome": str(fa)}):
        yield seq
    clear_fasta_cache()


def _plus():
    return Transcript({
        "transcript_id": "TP", "chrm": "chr1", "rev": False,
        "transcript_start": 101, "transcript_end": 400,
        "donors": [150], "acceptors": [301], "TIS": 120, "TTS": 350,
    }, organism="toy")


def _minus():
    m = lambda p: 2001 - p
    return Transcript({
        "transcript_id": "TM", "chrm": "chr1", "rev": True,
        "transcript_start": m(101), "transcript_end": m(400),
        "donors": [m(150)], "acceptors": [m(301)], "TIS": m(120), "TTS": m(350),
    }, organism="toy")


def _protein(t, *muts):
    t.generate_pre_mrna()
    if muts:
        t.pre_mrna.apply_mutations(list(muts))
    t.generate_mature_mrna()
    return t.generate_protein(inplace=False)


REF = "M" + "A" * 25


def test_reference_protein_ends_at_annotated_stop(plus_genome):
    assert _protein(_plus()) == REF


def test_nonsense_truncates(plus_genome):
    # codon 6 is GCT at coding bases 15-17 (genomic 135-137); replace it with TAA
    p = 120 + 15
    assert plus_genome[p - 1:p + 2] == "GCT"
    prot = _protein(_plus(), (p, "GCT", "TAA"))
    assert prot == "M" + "A" * 4


def test_frameshift_cut_at_first_new_stop_not_full_length(plus_genome):
    p = 120 + 14                         # insert after coding base 14
    ref = plus_genome[p - 1]
    prot = _protein(_plus(), (p, ref, ref + "G"))
    shifted = CDS[:15] + "G" + CDS[15:] + UTR3
    assert prot == oracle_protein(shifted)
    assert "*" not in prot
    assert prot != REF


def test_stop_loss_reads_into_3utr(plus_genome):
    assert plus_genome[347:350] == "TAA"
    prot = _protein(_plus(), (348, "T", "C"))     # TAA -> CAA (Gln)
    assert prot == REF + "QAA"


def test_minus_strand_nonsense_and_reference(minus_genome):
    assert _protein(_minus()) == REF
    # same codon-6 nonsense, expressed in plus-strand coordinates of the minus genome
    p = 2001 - (120 + 15 + 2)            # lowest coordinate of the codon
    ref = minus_genome[p - 1:p + 2]
    assert ref == "GCT".translate(COMP)[::-1]
    prot = _protein(_minus(), (p, ref, "TAA".translate(COMP)[::-1]))
    assert prot == "M" + "A" * 4
