"""On-disk format of ``genes.db``: one place that writes it and reads it.

Format 2 (written by seqmat >= 1.6)::

    meta(key TEXT PRIMARY KEY, value TEXT)            -- format_version, build info
    genes(gene_name, gene_id, biotype, chrm, gene_start, gene_end, rev, data BLOB)
    conservation(transcript_id TEXT PRIMARY KEY, gene_id, scores BLOB, seq TEXT)

* ``genes.data`` is zlib-compressed JSON of the gene dict, *without* the per-
  transcript conservation vectors. JSON instead of pickle: unpickling a file you
  downloaded can execute arbitrary code, and pickles are tied to Python/NumPy
  versions.
* ``conservation.scores`` is the raw little-endian float32 bytes of the vector
  (4 bytes per residue instead of ~9 for a pickled list of Python floats).
* ``chrm``/``gene_start``/``gene_end`` are real columns, so position queries and
  the locator index are plain SQL with no blob decoding.

Format 1 (seqmat <= 1.5) is ``genes(gene_name, gene_id, biotype, data)`` with
pickled dicts. :func:`decode_gene` still reads it.
"""
from __future__ import annotations

import json
import os
import pickle
import sqlite3
import time
import zlib
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple, Union

import numpy as np

FORMAT_VERSION = 2

_SCHEMA = """
CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE genes (
    gene_name TEXT, gene_id TEXT, biotype TEXT,
    chrm TEXT, gene_start INTEGER, gene_end INTEGER, rev INTEGER,
    data BLOB
);
CREATE TABLE conservation (transcript_id TEXT PRIMARY KEY, gene_id TEXT, scores BLOB, seq TEXT);
"""
# Indexes are created after the bulk insert: building an index once over sorted
# data is much faster than maintaining it row by row.
_INDEXES = """
CREATE INDEX idx_genes_name ON genes(gene_name);
CREATE INDEX idx_genes_id ON genes(gene_id);
CREATE INDEX idx_genes_pos ON genes(chrm, gene_start);
CREATE INDEX idx_cons_gene ON conservation(gene_id);
"""

_PICKLE_MAGIC = b"\x80"  # every pickle protocol >= 2 starts with the PROTO opcode


def _json_default(o: Any) -> Any:
    """Let json.dumps handle NumPy scalars/arrays (pandas hands us np.int64 etc.)."""
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(f"Not JSON serializable: {type(o).__name__}")


def encode_gene(gene: Dict[str, Any]) -> Tuple[tuple, List[tuple]]:
    """Split a gene dict into a ``genes`` row and its ``conservation`` rows."""
    gene = dict(gene)
    transcripts = {}
    cons_rows = []
    for tid, t in gene.get("transcripts", {}).items():
        t = dict(t)
        scores = t.pop("cons_vector", None)
        seq = t.pop("cons_seq", None)
        if scores is not None:
            blob = np.asarray(scores, dtype="<f4").tobytes()
            cons_rows.append((tid, gene["gene_id"], blob, seq))
        transcripts[tid] = t
    gene["transcripts"] = transcripts
    data = zlib.compress(
        json.dumps(gene, separators=(",", ":"), default=_json_default).encode(), 6
    )
    row = (
        gene.get("gene_name") or "",
        gene["gene_id"],
        gene.get("biotype") or "",
        str(gene.get("chrm", "")),
        int(gene["gene_start"]) if gene.get("gene_start") is not None else None,
        int(gene["gene_end"]) if gene.get("gene_end") is not None else None,
        int(bool(gene.get("rev"))),
        data,
    )
    return row, cons_rows


def decode_blob(blob: bytes) -> Dict[str, Any]:
    """Decode a ``genes.data`` blob of either format."""
    if blob[:1] == _PICKLE_MAGIC:
        return pickle.loads(blob)  # format 1 (legacy). Only open genes.db files you trust.
    return json.loads(zlib.decompress(blob))


def has_conservation_table(conn: sqlite3.Connection) -> bool:
    return conn.execute(
        "SELECT 1 FROM sqlite_master WHERE type='table' AND name='conservation'"
    ).fetchone() is not None


def attach_conservation(conn: sqlite3.Connection, gene: Dict[str, Any]) -> Dict[str, Any]:
    """Put each transcript's conservation vector back into a decoded format-2 gene."""
    rows = conn.execute(
        "SELECT transcript_id, scores, seq FROM conservation WHERE gene_id = ?",
        (gene["gene_id"],),
    )
    for tid, scores, seq in rows:
        t = gene["transcripts"].get(tid)
        if t is not None:
            # astype makes a native-endian, writable copy (frombuffer alone is a
            # read-only view onto the bytes object).
            t["cons_vector"] = np.frombuffer(scores, dtype="<f4").astype(np.float32)
            t["cons_seq"] = seq
    return gene


class GenesDBWriter:
    """Write a format-2 genes.db atomically.

    Usage::

        with GenesDBWriter(path, meta={"source": "Ensembl 111"}) as w:
            for gene in genes:
                w.add(gene)

    Rows go to ``<path>.tmp``; on a clean exit the indexes are built and the file is
    renamed over ``path``. On an exception the temp file is removed and any existing
    ``path`` is left untouched.
    """

    def __init__(self, path: Union[str, Path], meta: Optional[Dict[str, Any]] = None):
        self.path = Path(path)
        self.tmp = self.path.with_name(self.path.name + ".tmp")
        self.meta = dict(meta or {})
        self.n_genes = 0
        self.conn: Optional[sqlite3.Connection] = None

    def __enter__(self) -> "GenesDBWriter":
        self.tmp.unlink(missing_ok=True)
        self.conn = sqlite3.connect(str(self.tmp))
        # The temp file is disposable until the rename, so skip the journal and
        # fsyncs during the bulk load.
        self.conn.execute("PRAGMA journal_mode=OFF")
        self.conn.execute("PRAGMA synchronous=OFF")
        self.conn.executescript(_SCHEMA)
        return self

    def add(self, gene: Dict[str, Any]) -> None:
        self.add_many([gene])

    def add_many(self, genes: Iterable[Dict[str, Any]]) -> None:
        assert self.conn is not None, "use GenesDBWriter as a context manager"
        gene_rows, cons_rows = [], []
        for g in genes:
            row, cons = encode_gene(g)
            gene_rows.append(row)
            cons_rows.extend(cons)
        self.conn.executemany("INSERT INTO genes VALUES (?,?,?,?,?,?,?,?)", gene_rows)
        self.conn.executemany("INSERT OR REPLACE INTO conservation VALUES (?,?,?,?)", cons_rows)
        self.n_genes += len(gene_rows)

    def __exit__(self, exc_type, exc, tb) -> None:
        assert self.conn is not None
        try:
            if exc_type is None:
                self.conn.executescript(_INDEXES)
                meta = {
                    "format_version": FORMAT_VERSION,
                    "n_genes": self.n_genes,
                    "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                    **self.meta,
                }
                self.conn.executemany(
                    "INSERT INTO meta VALUES (?, ?)", [(k, str(v)) for k, v in meta.items()]
                )
                self.conn.commit()
                self.conn.execute("VACUUM")
        finally:
            self.conn.close()
        if exc_type is None:
            os.replace(self.tmp, self.path)
        else:
            self.tmp.unlink(missing_ok=True)


def read_meta(path: Union[str, Path]) -> Dict[str, str]:
    """Return the ``meta`` table ({} for format-1 files)."""
    from contextlib import closing

    # Read-only: a plain connect() would create an empty genes.db at a wrong path,
    # which then makes that organism look "available" in SEQMAT_DATA_DIR mode.
    with closing(sqlite3.connect(Path(path).resolve().as_uri() + "?mode=ro", uri=True)) as conn:
        try:
            return dict(conn.execute("SELECT key, value FROM meta"))
        except sqlite3.OperationalError:
            return {}



def convert_legacy(src: Union[str, Path], dst: Union[str, Path], batch: int = 2000) -> Path:
    """Rewrite a format-1 (pickled) genes.db as format 2. Returns ``dst``.

    Only for files you trust: format 1 is read with ``pickle``.
    """
    from contextlib import closing

    with closing(sqlite3.connect(str(src))) as conn, GenesDBWriter(dst, meta={"converted_from": "format 1"}) as w:
        buf: List[Dict[str, Any]] = []
        for (blob,) in conn.execute("SELECT data FROM genes"):
            buf.append(decode_blob(blob))
            if len(buf) >= batch:
                w.add_many(buf)
                buf.clear()
        w.add_many(buf)
    return Path(dst)


__all__ = ["FORMAT_VERSION", "GenesDBWriter", "convert_legacy", "decode_blob", "encode_gene", "read_meta"]
