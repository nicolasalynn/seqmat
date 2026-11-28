#!/usr/bin/env python
"""Build prebuilt seqmat data from source and publish it to Hugging Face.

For each organism this:

1. downloads the Ensembl GTF, the UCSC FASTA, GTEx (hg38) and conservation.db;
2. builds genes.db (format 2) and gene_locations.npz with the current parser;
3. bgzips the FASTA and indexes it (.fai + .gzi), so users never decompress it;
4. writes manifest.json with sha256 + size of every file and build metadata;
5. uploads the folder to ``<repo>/<prefix>/<organism>/`` (a dataset repo).

Usage (needs ``pip install huggingface_hub`` and ``hf auth login`` with a write token)::

    python scripts/publish_prebuilt.py --workdir ~/seqmat-build --organisms hg38 mm39
    python scripts/publish_prebuilt.py --workdir ~/seqmat-build --no-upload   # build only

The download step needs ~5 GB of free disk per organism while running.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import logging
import multiprocessing
import shutil
import time
from pathlib import Path

import pysam

import seqmat
from seqmat.config import DEFAULT_ORGANISM_DATA, ensembl_gtf_url
from seqmat.conservation import convert_conservation_pkl_to_db, load_conservation
from seqmat.download import download_genome_data
from seqmat.genes_db import read_meta
from seqmat.gtf import retrieve_and_parse_ensembl_annotations

log = logging.getLogger("publish_prebuilt")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def build(organism: str, workdir: Path, n_jobs: int) -> Path:
    src = workdir / "src" / organism
    out = workdir / "out" / organism
    src.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)

    log.info("[%s] downloading sources into %s", organism, src)
    files = download_genome_data(organism, src, skip_existing=True)

    cons = None
    if files["cons_file"] is not None:
        cons_db = files["cons_file"]
        if cons_db.suffix == ".pkl":
            cons_db = convert_conservation_pkl_to_db(cons_db, src / "conservation.db")
        cons = load_conservation(cons_db)
        shutil.copy2(cons_db, out / "conservation.db")
        log.info("[%s] conservation for %d transcripts", organism, len(cons))
    else:
        log.warning("[%s] no conservation file found on any mirror", organism)

    log.info("[%s] building genes.db", organism)
    t0 = time.time()
    retrieve_and_parse_ensembl_annotations(
        out, files["ensembl_file"], cons, gtex_file=files["gtex_file"], n_jobs=n_jobs
    )
    log.info("[%s] genes.db built in %.0f s: %s", organism, time.time() - t0, read_meta(out / "genes.db"))
    # Not published: with format 2 the client builds it from genes.db in ~0.2 s.
    (out / "gene_locations.npz").unlink(missing_ok=True)

    log.info("[%s] bgzipping FASTA", organism)
    fa_gz = out / f"{organism}.fa.gz"
    pysam.tabix_compress(str(files["fasta_file"]), str(fa_gz), force=True)
    pysam.faidx(str(fa_gz))  # writes .fa.gz.fai and .fa.gz.gzi
    with pysam.FastaFile(str(fa_gz)) as fa:  # smoke test: random access works
        assert len(fa.references) > 20, fa.references[:5]

    urls = DEFAULT_ORGANISM_DATA[organism]["urls"]
    manifest = {
        "organism": organism,
        "built_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "seqmat_version": seqmat.__version__,
        "sources": urls,
        "genes_db_meta": read_meta(out / "genes.db"),
        "files": {
            p.name: {"sha256": sha256(p), "size": p.stat().st_size}
            for p in sorted(out.iterdir())
            if p.is_file() and p.name != "manifest.json"
        },
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2))
    log.info("[%s] ready: %s", organism, ", ".join(f"{k} ({v['size'] / 1e6:.0f} MB)" for k, v in manifest["files"].items()))
    return out


def upload(out: Path, organism: str, repo: str, prefix: str) -> None:
    from huggingface_hub import HfApi

    api = HfApi()
    api.create_repo(repo, repo_type="dataset", exist_ok=True)
    log.info("[%s] uploading to %s/%s/%s", organism, repo, prefix, organism)
    # manifest.json is uploaded in the same commit, so a reader never sees a
    # manifest that doesn't match the files next to it.
    api.upload_folder(
        folder_path=str(out),
        path_in_repo=f"{prefix}/{organism}",
        repo_id=repo,
        repo_type="dataset",
        commit_message=f"seqmat {seqmat.__version__}: prebuilt {organism}",
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--workdir", type=Path, required=True)
    ap.add_argument("--organisms", nargs="+", default=["hg38", "mm39"])
    ap.add_argument("--repo", default="nicolasalynn/shared-assets")
    ap.add_argument("--prefix", default="seqmat")
    ap.add_argument("--jobs", type=int, default=max(1, multiprocessing.cpu_count() - 1))
    ap.add_argument("--no-upload", action="store_true")
    ap.add_argument("--ensembl-release", type=int, default=None,
                    help="Ensembl release for the GTFs (default: seqmat.config.ENSEMBL_RELEASE)")
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(name)s %(message)s")

    if args.ensembl_release:
        for org in args.organisms:
            DEFAULT_ORGANISM_DATA[org]["urls"]["gtf"] = ensembl_gtf_url(org, args.ensembl_release)
            log.info("[%s] using %s", org, DEFAULT_ORGANISM_DATA[org]["urls"]["gtf"])

    for org in args.organisms:
        out = build(org, args.workdir.expanduser(), args.jobs)
        if not args.no_upload:
            upload(out, org, args.repo, args.prefix)


if __name__ == "__main__":
    main()
