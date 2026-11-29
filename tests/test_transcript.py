"""Transcript against a tiny on-disk FASTA (no genome download needed)."""
import logging
import random
from unittest.mock import patch

import pysam
import pytest

from seqmat import Transcript
from seqmat.seqmat import clear_fasta_cache

COMP = str.maketrans("ACGT", "TGCA")


@pytest.fixture
def genome(tmp_path):
    rng = random.Random(1)
    seq = "".join(rng.choices("ACGT", k=2000))
    fa = tmp_path / "toy.fa"
    fa.write_text(">chr1\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
    pysam.faidx(str(fa))
    clear_fasta_cache()
    with patch("seqmat.transcript.get_organism_config", return_value={"fasta_full_genome": str(fa)}):
        yield seq
    clear_fasta_cache()


def _plus(seq):
    return Transcript({
        "transcript_id": "TP", "chrm": "1", "rev": False,
        "transcript_start": 101, "transcript_end": 400,
        "donors": [150], "acceptors": [301], "TIS": 120, "TTS": 350,
    }, organism="toy")


def _minus():
    return Transcript({
        "transcript_id": "TM", "chrm": "chr1", "rev": True,
        "transcript_start": 400, "transcript_end": 101,
        "donors": [301], "acceptors": [150], "TIS": 380, "TTS": 120,
    }, organism="toy")


def g(seq, a, b):  # 1-based inclusive
    return seq[a - 1:b]


def test_plus_strand_mature_and_orf(genome):
    t = _plus(genome)
    t.generate_mature_mrna()
    assert t.mature_mrna.seq == g(genome, 101, 150) + g(genome, 301, 400)
    # splicing from a loaded pre-mRNA gives the same answer as direct exon fetch
    t2 = _plus(genome)
    t2.generate_pre_mrna()
    t2.generate_mature_mrna()
    assert t2.mature_mrna.seq == t.mature_mrna.seq
    t.generate_protein()
    assert t.orf.seq == g(genome, 120, 150) + g(genome, 301, 350)


def test_minus_strand_mature_and_mutation(genome):
    t = _minus()
    assert t.rev is True
    t.generate_pre_mrna()
    t.generate_mature_mrna()
    plus = g(genome, 101, 150) + g(genome, 301, 400)
    assert t.mature_mrna.seq == plus.translate(COMP)[::-1]

    # + strand SNP inside exon 2, applied to the minus-strand pre-mRNA
    pos = 320
    ref = genome[pos - 1]
    alt = "A" if ref != "A" else "C"
    t.pre_mrna.apply_mutations((pos, ref, alt))
    t.generate_mature_mrna()
    mutated = g(genome, 101, 150) + g(genome, 301, pos - 1) + alt + g(genome, pos + 1, 400)
    assert t.mature_mrna.seq == mutated.translate(COMP)[::-1]
    assert t.pre_mrna.mutated_positions == {pos}


def test_missing_chromosome_is_an_error_not_chr17(genome):
    t = _plus(genome)
    t.chrm = ""
    with pytest.raises(ValueError):
        t._resolve_fasta_path()


def test_unreadable_fasta_warns(genome, caplog):
    t = _plus(genome)
    t.chrm = "chrZZ"   # not in the FASTA
    with caplog.at_level(logging.WARNING, logger="seqmat.transcript"):
        t.generate_pre_mrna()
    assert set(t.pre_mrna.seq) == {"N"}
    assert "all-N placeholder" in caplog.text


def test_contig_names_map_mito_and_scaffolds(tmp_path):
    import pysam
    from seqmat.transcript import _contig_names
    fa = tmp_path / "g.fa"
    fa.write_text(">chrM\nACGT\n>chr14_GL000194v1_random\nACGT\n>chrUn_KI270742v1\nACGT\n")
    pysam.faidx(str(fa))
    assert "chrM" in _contig_names("MT", fa)
    assert "chr14_GL000194v1_random" in _contig_names("GL000194.1", fa)
    assert "chrUn_KI270742v1" in _contig_names("KI270742.1", fa)
    assert _contig_names("12", fa) == ["chr12", "12"]


def test_mito_code_used_for_mt_transcripts():
    from seqmat.transcript import _translate, _MITO_CODON_TABLE
    seq = "ATATGAAGA"  # AUA UGA AGA: Met Trp stop in table 2; Ile stop Arg in the standard code
    assert _translate(seq) == "I*R"
    assert _translate(seq, _MITO_CODON_TABLE) == "MW*"
