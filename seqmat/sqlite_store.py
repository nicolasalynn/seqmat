"""SQLite backend for gene data loading.

Setup writes ``genes.db`` in the organism directory (or downloads it).
See :mod:`seqmat.genes_db` for the file format; both format 1 (pickled blobs)
and format 2 (JSON + float32 conservation table) are readable.
"""
from __future__ import annotations

import sqlite3
from contextlib import closing
from pathlib import Path
from typing import Any, Dict, Optional

from .config import get_default_organism, get_organism_config
from .genes_db import attach_conservation, decode_blob, has_conservation_table


def get_genes_db_path(organism: Optional[str] = None) -> Optional[str]:
    """Return genes_db path from config if set and file exists; else None."""
    if organism is None:
        organism = get_default_organism()
    try:
        config = get_organism_config(organism)
    except ValueError:
        return None
    path = config.get("genes_db")
    if not path:
        return None
    p = Path(path)
    return str(p) if p.exists() else None


# Exact lookups can use the indexes on gene_name / gene_id (microseconds). The
# case-insensitive fallback scans the whole table (tens of ms on hg38), so we first
# try the casings symbols normally have: as given, HUMAN-style upper, Mouse-style
# capitalized.
_BY_NAME = "SELECT data FROM genes WHERE gene_name = ? LIMIT 1"
_BY_ID = "SELECT data FROM genes WHERE gene_id = ? LIMIT 1"
_BY_NAME_NOCASE = "SELECT data FROM genes WHERE gene_name = ? COLLATE NOCASE LIMIT 1"


def load_gene_from_sqlite(gene_name: str, organism: Optional[str] = None) -> Optional[Dict[str, Any]]:
    """Load a gene dict from genes.db by symbol (case-insensitive) or Ensembl ID.

    Returns ``None`` when genes.db isn't configured or the gene isn't in it.
    A corrupt or unreadable database raises instead of masquerading as "not found".
    """
    db_path = get_genes_db_path(organism)
    if not db_path:
        return None
    key = gene_name.strip()
    attempts = [(_BY_NAME, k) for k in dict.fromkeys((key, key.upper(), key.capitalize()))]
    attempts += [(_BY_ID, key), (_BY_NAME_NOCASE, key)]
    with closing(sqlite3.connect(db_path)) as conn:
        for sql, value in attempts:
            row = conn.execute(sql, (value,)).fetchone()
            if row is not None:
                gene = decode_blob(row[0])
                if has_conservation_table(conn):
                    attach_conservation(conn, gene)
                return gene
    return None
