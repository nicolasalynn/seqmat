"""GTF -> genes.db build pipeline, on a tiny synthetic Ensembl-style GTF."""
import pickle
import sqlite3

from seqmat.gtf import _parse_gtf_attributes, _read_gtf_pandas, retrieve_and_parse_ensembl_annotations


def _row(chrom, feature, start, end, strand, attrs):
    return "\t".join([chrom, "ensembl", feature, str(start), str(end), ".", strand, ".", attrs])


def _write_gtf(path):
    g1 = 'gene_id "G1"; gene_name "PLUS"; gene_biotype "protein_coding";'
    t1 = g1 + ' transcript_id "T1"; transcript_biotype "protein_coding"; protein_id "P1";'
    t1_tags = t1 + ' tag "basic"; tag "Ensembl_canonical"; tag "MANE_Select";'
    g2 = 'gene_id "G2"; gene_name "MINUS"; gene_biotype "protein_coding";'
    t2 = g2 + ' transcript_id "T2"; transcript_biotype "protein_coding"; protein_id "P2";'
    rows = [
        "#!genome-build GRCh38",
        _row("1", "gene", 100, 600, "+", g1),
        _row("1", "transcript", 100, 600, "+", t1_tags),
        _row("1", "exon", 100, 200, "+", t1),
        _row("1", "exon", 300, 400, "+", t1),
        _row("1", "exon", 500, 600, "+", t1),
        # CDS starts exactly at exon 2's acceptor (300)
        _row("1", "CDS", 300, 400, "+", t1),
        _row("1", "CDS", 500, 550, "+", t1),
        _row("1", "five_prime_utr", 100, 200, "+", t1),
        _row("2", "gene", 1000, 1300, "-", g2),
        _row("2", "transcript", 1000, 1300, "-", t2),
        _row("2", "exon", 1200, 1300, "-", t2),
        _row("2", "exon", 1000, 1100, "-", t2),
        _row("2", "CDS", 1200, 1250, "-", t2),
        _row("2", "CDS", 1050, 1100, "-", t2),
    ]
    path.write_text("\n".join(rows) + "\n")


def test_repeated_attribute_keys_are_kept():
    d = _parse_gtf_attributes('gene_id "G"; tag "basic"; tag "Ensembl_canonical"; tag "MANE_Select";')
    assert d["tag"] == "basic,Ensembl_canonical,MANE_Select"
    assert d["gene_id"] == "G"


def test_reader_drops_unused_features(tmp_path):
    gtf = tmp_path / "x.gtf"
    _write_gtf(gtf)
    df = _read_gtf_pandas(gtf)
    assert set(df["feature"]) == {"gene", "transcript", "exon", "CDS"}


def test_build_genes_db(tmp_path):
    gtf = tmp_path / "x.gtf"
    _write_gtf(gtf)
    retrieve_and_parse_ensembl_annotations(tmp_path, gtf, cons_data=None, n_jobs=1)
    assert not (tmp_path / "genes.db.tmp").exists()
    conn = sqlite3.connect(tmp_path / "genes.db")
    genes = {name: pickle.loads(blob) for name, blob in conn.execute("SELECT gene_name, data FROM genes")}
    conn.close()

    t1 = genes["PLUS"]["transcripts"]["T1"]
    assert t1["primary_transcript"] is True          # tag list survived parsing
    assert (t1["TIS"], t1["TTS"]) == (300, 550)       # CDS at an acceptor keeps its TIS
    assert t1["acceptors"] == [300, 500] and t1["donors"] == [200, 400]

    t2 = genes["MINUS"]["transcripts"]["T2"]
    assert t2["rev"] is True
    assert (t2["transcript_start"], t2["transcript_end"]) == (1300, 1000)
    assert (t2["TIS"], t2["TTS"]) == (1250, 1050)
    assert t2["acceptors"] == [1100] and t2["donors"] == [1200]
    assert (tmp_path / "gene_locations.npz").exists()
