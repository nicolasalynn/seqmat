import pickle
import sqlite3

import numpy as np

from seqmat.genes_db import FORMAT_VERSION, convert_legacy, read_meta
from seqmat.locator import _LocationIndex


def _legacy_db(path):
    gene = {
        "gene_name": "KRAS", "gene_id": "ENSG1", "chrm": "12", "gene_start": 100, "gene_end": 900,
        "rev": True, "biotype": "protein_coding", "tag": [""], "tissue_expression": {"Lung": 1.5},
        "transcripts": {"T1": {"transcript_id": "T1", "acceptors": [500], "donors": [600],
                               "cons_available": True, "cons_vector": [0.1, 0.2], "cons_seq": "MA"}},
    }
    conn = sqlite3.connect(path)
    conn.execute("CREATE TABLE genes (gene_name TEXT, gene_id TEXT, biotype TEXT, data BLOB)")
    conn.execute("INSERT INTO genes VALUES (?,?,?,?)", ("KRAS", "ENSG1", "protein_coding", pickle.dumps(gene)))
    conn.commit()
    conn.close()
    return gene


def test_convert_legacy_roundtrip(tmp_path, monkeypatch):
    src, dst = tmp_path / "v1.db", tmp_path / "v2.db"
    original = _legacy_db(src)
    convert_legacy(src, dst)
    assert read_meta(dst)["format_version"] == str(FORMAT_VERSION)
    assert read_meta(src) == {}

    from seqmat.sqlite_store import load_gene_from_sqlite
    monkeypatch.setattr("seqmat.sqlite_store.get_organism_config", lambda org: {"genes_db": dst})
    g = load_gene_from_sqlite("kras", "x")
    t = g["transcripts"]["T1"]
    np.testing.assert_allclose(t.pop("cons_vector"), [0.1, 0.2], rtol=1e-6)
    expected = dict(original["transcripts"]["T1"])
    expected.pop("cons_vector")
    assert t == expected
    assert {k: v for k, v in g.items() if k != "transcripts"} == {
        k: v for k, v in original.items() if k != "transcripts"
    }

    # locator reads the coordinate columns directly
    idx = _LocationIndex.build_from_db(dst)
    assert idx.query_names("chr12", 500) == ["KRAS"]
