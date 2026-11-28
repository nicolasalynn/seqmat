"""GTF parsing and ``genes.db`` build pipeline.

Public:
- :func:`retrieve_and_parse_ensembl_annotations` — main builder used by ``seqmat setup``.
- :func:`process_transcript` — turn a transcript's GTF rows into our internal dict.

Reading uses pandas rather than ``gtfparse`` so we can stay on ``pyarrow>=15`` and NumPy 2.
"""
from __future__ import annotations

import logging
import os
import pickle
import re
import sqlite3
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import TYPE_CHECKING, Any, Dict, Iterator, List, Optional, Tuple, Union

if TYPE_CHECKING:
    import pandas as pd

_log = logging.getLogger(__name__)


def _get_pd():
    import pandas as pd
    return pd


_GTF_COLS = [
    "gene_id", "transcript_id", "feature", "start", "end", "strand", "seqname",
    "gene_biotype", "transcript_biotype", "gene_name", "tag", "protein_id",
]
_FEATURE_FILTER = {"gene", "transcript", "exon", "CDS"}
_GTF_FIXED_COLS = ["seqname", "source", "feature", "start", "end", "score", "strand", "frame", "attributes"]
_GTF_ATTR_KEYS = ["gene_id", "transcript_id", "gene_name", "gene_biotype", "transcript_biotype", "tag", "protein_id"]


def _parse_gtf_attributes(attr_str: str) -> Dict[str, str]:
    """Parse a GTF attributes column (``key "value"; key2 "value2"; ...``) into a dict.

    Keys can repeat (Ensembl writes one ``tag`` per tag:
    ``tag "basic"; tag "Ensembl_canonical"; tag "MANE_Select";``). Repeated
    values are joined with commas instead of keeping only the last one.
    """
    out: Dict[str, str] = {}
    if not isinstance(attr_str, str) or not attr_str.strip():
        return out
    for m in re.finditer(r'(\w+)\s+"([^"]*)"', attr_str):
        k, v = m.group(1), m.group(2)
        out[k] = f"{out[k]},{v}" if k in out else v
    return out


def _extract_attributes(attrs: "pd.Series") -> Dict[str, List[str]]:
    """Parse each attributes string once and pull out the ``_GTF_ATTR_KEYS`` columns.

    Note: pandas ``.str`` methods are *not* C-vectorized for object columns; they
    loop in Python per element. Seven ``.str.findall`` passes measured ~5x slower
    than one parse per row, so we parse once and build plain lists.
    """
    parsed = [_parse_gtf_attributes(a) for a in attrs]
    return {key: [d.get(key, "") for d in parsed] for key in _GTF_ATTR_KEYS}


def _read_gtf_pandas(annotations_file: Union[Path, str]) -> "pd.DataFrame":
    """Read a GTF file into a DataFrame with the columns the build pipeline needs.

    Only ``gene``/``transcript``/``exon``/``CDS`` rows are kept; they are filtered
    *before* attributes are parsed (UTR, codon and selenocysteine rows are about a
    third of an Ensembl GTF and were being parsed only to be thrown away).
    """
    pd = _get_pd()
    path = Path(annotations_file)
    df = pd.read_csv(
        path,
        sep="\t",
        comment="#",
        header=None,
        names=_GTF_FIXED_COLS,
        dtype={"seqname": str, "source": str, "feature": str, "strand": str, "frame": str, "attributes": str},
        on_bad_lines="warn",
    )
    df = df[df["feature"].isin(_FEATURE_FILTER)].reset_index(drop=True)
    for key, col in _extract_attributes(df["attributes"]).items():
        df[key] = col
    df = df.drop(columns=["attributes"])
    df["start"] = pd.to_numeric(df["start"], errors="coerce").astype("Int64")
    df["end"] = pd.to_numeric(df["end"], errors="coerce").astype("Int64")
    return df


def process_transcript(
    transcript_df: "pd.DataFrame",
    rev: bool,
    chrm: str,
    cons_data: Optional[Dict[str, Any]],
) -> Optional[Dict[str, Any]]:
    """Turn the GTF rows for one transcript into the internal transcript dict."""
    pd = _get_pd()
    if transcript_df.empty:
        return None

    transcript_rows = transcript_df[transcript_df["feature"] == "transcript"]
    if transcript_rows.empty:
        return None
    transcript = transcript_rows.iloc[0]

    exon_df = transcript_df[transcript_df["feature"] == "exon"]
    cds_df = transcript_df[transcript_df["feature"] == "CDS"]

    transcript_start, transcript_end = (
        (transcript["end"], transcript["start"]) if rev else (transcript["start"], transcript["end"])
    )

    exon_starts, exon_ends = (
        (exon_df["end"], exon_df["start"]) if rev else (exon_df["start"], exon_df["end"])
    )
    exon_starts, exon_ends = exon_starts.tolist(), exon_ends.tolist()

    if transcript_start not in exon_starts or transcript_end not in exon_ends:
        return None

    acceptors, donors = list(exon_starts), list(exon_ends)
    acceptors.remove(transcript_start)
    donors.remove(transcript_end)

    if len(acceptors) != len(donors):
        return None

    data = {
        "transcript_id": transcript["transcript_id"],
        "transcript_biotype": transcript["transcript_biotype"],
        "transcript_start": int(transcript_start),
        "transcript_end": int(transcript_end),
        "tag": transcript["tag"] if "tag" in transcript and pd.notna(transcript["tag"]) else "",
        "primary_transcript": (
            "Ensembl" in transcript["tag"] if "tag" in transcript and pd.notna(transcript["tag"]) else False
        ),
        "rev": rev,
        "chrm": chrm,
    }

    if acceptors and donors:
        data.update({"donors": donors, "acceptors": acceptors})

    if not cds_df.empty:
        # TIS = first coding base, TTS = last coding base, in transcript direction.
        # (The previous approach dropped CDS boundaries that coincided with exon
        # boundaries, so a CDS starting exactly at an acceptor, or ending exactly at
        # a donor, lost its TIS/TTS and the transcript looked non-coding.)
        starts = cds_df["start"].astype("int64")
        ends = cds_df["end"].astype("int64")
        tis, tts = (int(ends.max()), int(starts.min())) if rev else (int(starts.min()), int(ends.max()))
        data.update({
            "TIS": tis,
            "TTS": tts,
            "protein_id": transcript["protein_id"] if "protein_id" in transcript and pd.notna(transcript["protein_id"]) else None,
        })

    if cons_data and transcript["transcript_id"] in cons_data:
        data.update({
            "cons_available": True,
            "cons_vector": cons_data[transcript["transcript_id"]]["scores"],
            "cons_seq": cons_data[transcript["transcript_id"]]["seq"],
        })
    else:
        data.update({"cons_available": False})

    return data


def _iter_gene_rows(chunk_df: "pd.DataFrame", cons_data: Optional[Dict], gtex_df: "pd.DataFrame") -> Iterator[Tuple[str, str, str, bytes]]:
    """Yield ``(gene_name, gene_id, biotype, pickled gene dict)`` rows for genes.db."""
    pd = _get_pd()
    for gene_id, gene_df in chunk_df.groupby("gene_id"):
        biotype = gene_df["gene_biotype"].unique().tolist()
        chrm = gene_df["seqname"].unique().tolist()
        strand = gene_df["strand"].unique().tolist()
        gene_attribute = gene_df[gene_df["feature"] == "gene"]
        if len(biotype) != 1 or len(chrm) != 1 or len(strand) != 1 or len(gene_attribute) != 1 or gene_attribute.empty:
            continue
        gene_attribute = gene_attribute.squeeze()
        rev = gene_attribute["strand"] == "-"
        chrm_str = str(gene_attribute["seqname"]).replace("chr", "")
        transcripts = {}
        for transcript_id, transcript_df in gene_df.groupby("transcript_id"):
            if transcript_id:
                transcript_data = process_transcript(transcript_df, rev, chrm_str, cons_data)
                if transcript_data:
                    transcripts[transcript_id] = transcript_data
        if not transcripts:
            continue
        tag = gene_attribute.get("tag")
        tag_list = tag.split(",") if pd.notna(tag) and isinstance(tag, str) else []
        gene_data = {
            "gene_name": gene_attribute["gene_name"],
            "chrm": chrm_str,
            "gene_id": gene_attribute["gene_id"],
            "gene_start": int(gene_attribute["start"]),
            "gene_end": int(gene_attribute["end"]),
            "rev": rev,
            "tag": tag_list,
            "biotype": gene_attribute["gene_biotype"],
            "transcripts": transcripts,
            "tissue_expression": {},
        }
        try:
            if not gtex_df.empty and gene_id in gtex_df.index:
                tissue_expr = gtex_df.loc[gene_id]
                gene_data["tissue_expression"] = tissue_expr.squeeze().to_dict()
        except Exception:
            pass
        yield gene_data["gene_name"], gene_data["gene_id"], gene_data["biotype"], pickle.dumps(gene_data)


def _process_gene_chunk(args: Tuple[Any, Optional[Dict], Any]) -> List[Tuple[str, str, str, bytes]]:
    """Process-pool worker: materialize one chunk's rows (generators don't pickle)."""
    return list(_iter_gene_rows(*args))


def retrieve_and_parse_ensembl_annotations(
    local_path: Path,
    annotations_file: Path,
    cons_data: Optional[Dict[str, Any]],
    gtex_file: Optional[Path] = None,
    n_jobs: int = 1,
) -> None:
    """Parse Ensembl GTF annotations and create ``genes.db``.

    Set ``n_jobs > 1`` to parallelize gene-chunk processing across workers.
    The :mod:`locator` sidecar (``gene_locations.npz``) is built afterwards so
    fresh setups support position queries immediately.
    """
    pd = _get_pd()

    if gtex_file and gtex_file.exists():
        _log.info("Loading GTEx expression data...")
        gtex_df = pd.read_csv(gtex_file, delimiter="\t", header=2)
        gtex_df["Name"] = gtex_df["Name"].str.split(".").str[0]
        gtex_df = gtex_df.set_index("Name").drop(columns=["Description"])
    else:
        gtex_df = pd.DataFrame()

    _log.info("Reading GTF annotations...")
    annotations = _read_gtf_pandas(annotations_file)

    required_columns = ["gene_id", "gene_biotype", "seqname", "strand", "feature"]
    missing_columns = [col for col in required_columns if col not in annotations.columns]
    if missing_columns:
        raise ValueError(f"GTF missing columns: {missing_columns}. Available: {list(annotations.columns)}")

    annotations = annotations[annotations["feature"].isin(_FEATURE_FILTER)]
    keep_cols = [c for c in _GTF_COLS if c in annotations.columns]
    annotations = annotations[keep_cols].copy()
    _log.info("Annotations shape after filter: %s", annotations.shape)

    unique_genes = annotations["gene_id"].nunique()
    _log.info("Processing %d genes (n_jobs=%d)", unique_genes, n_jobs)

    genes_db = local_path / "genes.db"
    # Build into a temp file and rename at the end: a crash mid-build no longer
    # leaves you with no genes.db (or a half-written one that looks valid).
    tmp_db = local_path / "genes.db.tmp"
    if tmp_db.exists():
        tmp_db.unlink()
    conn = sqlite3.connect(str(tmp_db))
    conn.execute("CREATE TABLE genes (gene_name TEXT, gene_id TEXT, biotype TEXT, data BLOB)")
    conn.execute("CREATE INDEX idx_genes_name ON genes(gene_name)")
    conn.execute("CREATE INDEX idx_genes_id ON genes(gene_id)")
    insert_sql = "INSERT INTO genes (gene_name, gene_id, biotype, data) VALUES (?, ?, ?, ?)"
    if n_jobs > 1:
        gene_ids = annotations["gene_id"].unique()
        n_chunks = min(n_jobs, len(gene_ids))
        chunk_size = (len(gene_ids) + n_chunks - 1) // n_chunks
        chunks = [
            annotations[annotations["gene_id"].isin(gene_ids[i * chunk_size:(i + 1) * chunk_size])]
            for i in range(n_chunks)
        ]
        with ProcessPoolExecutor(max_workers=n_jobs) as pool:
            futures = [pool.submit(_process_gene_chunk, (chunk, cons_data, gtex_df)) for chunk in chunks]
            for done, fut in enumerate(as_completed(futures), 1):
                conn.executemany(insert_sql, fut.result())
                conn.commit()
                _log.info("Gene chunk %d/%d written", done, len(futures))
    else:
        conn.executemany(insert_sql, _iter_gene_rows(annotations, cons_data, gtex_df))
        conn.commit()

    conn.close()
    os.replace(tmp_db, genes_db)
    _log.info("Wrote %s", genes_db)

    # Sidecar position index for chrom/position -> gene lookups.
    try:
        from .locator import _LocationIndex
        idx = _LocationIndex.build_from_db(genes_db)
        idx.save(local_path / "gene_locations.npz")
        _log.info("Wrote %s", local_path / "gene_locations.npz")
    except Exception as exc:
        _log.warning("Failed to build gene_locations.npz sidecar: %s", exc)


__all__ = [
    "retrieve_and_parse_ensembl_annotations",
    "process_transcript",
]
