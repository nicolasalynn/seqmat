"""HTTP downloads for genome data: GTF, FASTA, and prebuilt assets.

Public:
- :func:`download`, :func:`download_and_ungzip`
- :func:`download_genome_data`, :func:`download_prebuilt_data`
"""
from __future__ import annotations

import gzip
import hashlib
import json
import logging
import os
import shutil
from pathlib import Path
from typing import Any, Dict, Optional
from urllib.error import HTTPError
from urllib.request import urlopen

from .config import DEFAULT_ORGANISM_DATA, get_prebuilt_mirrors
from .errors import DataUnavailableError

_log = logging.getLogger(__name__)

# Seconds without any data before a download is abandoned (urlopen otherwise waits forever).
_TIMEOUT = 60
_CHUNK = 1 << 20
# HTTP codes that mean "this mirror doesn't have it" (Hugging Face answers 401 for a
# missing repo, S3 answers 403 for a missing key in a public bucket).
_MISSING = {401, 403, 404}


def _mirror_lacks(code: int) -> bool:
    """HTTP status meaning "this mirror can't serve it" (incl. S3's bare wrong-region 301)."""
    return code in _MISSING or 300 <= code < 400


def download(
    external_url: str,
    local_path: Path,
    skip_existing: bool = False,
    sha256: Optional[str] = None,
) -> Path:
    """Download a file from URL into directory ``local_path``. Raises ``HTTPError`` on 4xx/5xx.

    With ``sha256``, the file is hashed while it streams in and rejected
    (:class:`DataUnavailableError`) if the digest doesn't match. An existing file
    is only reused under ``skip_existing`` if it passes the same check.
    """
    local_file_path = Path(local_path) / Path(external_url).name

    if skip_existing and local_file_path.exists():
        if sha256 is None or _sha256_file(local_file_path) == sha256:
            _log.info("File already exists: %s", local_file_path.name)
            return local_file_path
        _log.info("Existing %s fails its checksum; downloading again", local_file_path.name)

    _log.info("Downloading %s", external_url)
    # Stream into a .part file and rename only once complete. Otherwise an
    # interrupted download leaves a truncated file under the final name, which
    # `--pickup` (skip_existing) then happily treats as finished.
    part = local_file_path.with_name(local_file_path.name + ".part")
    digest = hashlib.sha256()
    try:
        with urlopen(external_url, timeout=_TIMEOUT) as response, open(part, "wb") as f:
            while chunk := response.read(_CHUNK):
                digest.update(chunk)
                f.write(chunk)
        if sha256 is not None and digest.hexdigest() != sha256:
            raise DataUnavailableError(
                f"Checksum mismatch for {external_url}: expected {sha256}, got {digest.hexdigest()}"
            )
        os.replace(part, local_file_path)
    finally:
        part.unlink(missing_ok=True)
    _log.info("Wrote %s (%.1f MB)", local_file_path.name, local_file_path.stat().st_size / 1e6)
    return local_file_path


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(_CHUNK):
            digest.update(chunk)
    return digest.hexdigest()


def download_and_ungzip(external_url: str, local_path: Path, skip_existing: bool = False) -> Path:
    """Download a gzipped file and decompress it, leaving only the plain file behind."""
    local_file = Path(external_url).name
    # removesuffix, not rstrip: rstrip(".gz") strips any trailing '.', 'g', 'z'
    # characters ("x.gz.gz" -> "x", "log.gz" -> "lo").
    output_file = Path(local_path) / local_file.removesuffix(".gz")

    if skip_existing and output_file.exists():
        _log.info("Uncompressed file already exists: %s", output_file.name)
        return output_file

    gzipped_file = download(external_url, local_path, skip_existing=skip_existing)
    if gzipped_file.suffix == ".gz" and not output_file.exists():
        _log.info("Decompressing %s", gzipped_file.name)
        part = output_file.with_name(output_file.name + ".part")
        try:
            with gzip.open(gzipped_file, "rb") as f_in, open(part, "wb") as f_out:
                shutil.copyfileobj(f_in, f_out, _CHUNK)
            os.replace(part, output_file)
        finally:
            part.unlink(missing_ok=True)
        gzipped_file.unlink()
    return output_file


def _validate_prebuilt_file(
    path: Path,
    min_size: int,
    kind: str,
    url: str,
    allow_fasta_header: bool = False,
) -> None:
    """Raise :class:`DataUnavailableError` and remove ``path`` if it looks like an error page."""
    size = path.stat().st_size
    if size < min_size:
        path.unlink()
        raise DataUnavailableError(
            f"Prebuilt {kind} from {url} is too small ({size} bytes). "
            "The server may have returned an error page. Check the URL, network, and permissions. "
            "Alternatively run setup with --build-from-sources."
        )
    with open(path, "rb") as f:
        head = f.read(64)
    if head.startswith(b"<?") or head.startswith(b"<!") or b"<html" in head[:32].lower():
        path.unlink()
        raise DataUnavailableError(
            f"Prebuilt {kind} from {url} looks like an HTML/XML error page, not data. "
            "Check the URL and permissions. Alternatively run setup with --build-from-sources."
        )
    if allow_fasta_header and not (head.lstrip().startswith(b">") or head.startswith(b"\x1f\x8b")):
        path.unlink()
        raise DataUnavailableError(
            f"Prebuilt {kind} from {url} does not look like a FASTA file. "
            "Alternatively run setup with --build-from-sources."
        )


def _fetch_manifest(base_url: str, organism: str) -> Optional[Dict[str, Any]]:
    """Return ``{base}/{organism}/manifest.json`` as a dict, or None if the mirror has none."""
    url = f"{base_url}/{organism}/manifest.json"
    try:
        with urlopen(url, timeout=_TIMEOUT) as r:
            return json.loads(r.read())
    except HTTPError as e:
        if _mirror_lacks(e.code):
            return None
        raise
    except (ValueError, OSError) as e:  # bad JSON, network hiccup: fall back to no checksums
        _log.warning("Could not read %s (%s); continuing without checksums", url, e)
        return None


def download_genome_data(organism: str, base_path: Path, skip_existing: bool = False) -> Dict[str, Optional[Path]]:
    """Download GTF (Ensembl) + FASTA (UCSC) + optional GTEx/conservation for an organism."""
    if organism not in DEFAULT_ORGANISM_DATA:
        raise ValueError(
            f"Organism {organism} not supported for download. Available: {list(DEFAULT_ORGANISM_DATA.keys())}"
        )

    urls = DEFAULT_ORGANISM_DATA[organism].get("urls", {})
    if not urls.get("gtf"):
        raise ValueError(f"No GTF URL configured for organism {organism}")
    if not urls.get("fasta"):
        raise ValueError(f"No FASTA URL configured for organism {organism}")

    files: Dict[str, Optional[Path]] = {}
    files["ensembl_file"] = download_and_ungzip(urls["gtf"], base_path, skip_existing=skip_existing)

    files["cons_file"] = None
    for base_url in get_prebuilt_mirrors():
        for ext in (".db", ".pkl"):
            try:
                files["cons_file"] = download(
                    f"{base_url}/{organism}/conservation{ext}", base_path, skip_existing=skip_existing
                )
                break
            except (HTTPError, OSError) as e:
                _log.debug("No conservation%s at %s (%s)", ext, base_url, e)
        if files["cons_file"] is not None:
            break

    files["gtex_file"] = (
        download_and_ungzip(urls["gtex"], base_path, skip_existing=skip_existing) if urls.get("gtex") else None
    )
    files["fasta_file"] = download_and_ungzip(urls["fasta"], base_path, skip_existing=skip_existing)
    return files


def download_prebuilt_data(
    organism: str,
    base_path: Path,
    skip_existing: bool = False,
) -> Dict[str, Optional[Path]]:
    """Download prebuilt ``genes.db`` and FASTA, trying each mirror in turn.

    Mirror layout: ``{base}/{organism}/genes.db`` and ``{base}/{organism}/{organism}.fa.gz``.
    When the mirror publishes ``manifest.json``, every file is checked against its
    sha256, and a bgzipped FASTA (with ``.fai`` and ``.gzi`` indexes) is kept
    compressed: pysam reads it directly, so nothing is unpacked on disk.
    Conservation is not downloaded here; it is only fetched during ``--build-from-sources``.
    """
    if organism not in DEFAULT_ORGANISM_DATA:
        raise ValueError(
            f"Organism {organism} not supported. Available: {list(DEFAULT_ORGANISM_DATA.keys())}"
        )
    base_path = Path(base_path)
    base_path.mkdir(parents=True, exist_ok=True)

    errors = []
    for base_url in get_prebuilt_mirrors():
        try:
            return _download_prebuilt_from(base_url, organism, base_path, skip_existing)
        except DataUnavailableError as e:
            _log.info("Mirror %s unavailable for %s: %s", base_url, organism, e)
            errors.append(f"{base_url}: {e}")
    raise DataUnavailableError(
        f"No mirror has prebuilt data for {organism}:\n  " + "\n  ".join(errors)
        + "\nRun setup with --build-from-sources to generate data from GTF/FASTA sources."
    )


def _download_prebuilt_from(
    base_url: str, organism: str, base_path: Path, skip_existing: bool
) -> Dict[str, Optional[Path]]:
    manifest = _fetch_manifest(base_url, organism)
    listed: Dict[str, Dict[str, Any]] = (manifest or {}).get("files", {})

    def get(name: str, is_gz: bool = False) -> Path:
        url = f"{base_url}/{organism}/{name}"
        try:
            if is_gz:
                return download_and_ungzip(url, base_path, skip_existing=skip_existing)
            return download(url, base_path, skip_existing=skip_existing, sha256=listed.get(name, {}).get("sha256"))
        except HTTPError as e:
            if _mirror_lacks(e.code):
                raise DataUnavailableError(f"{url} not found (HTTP {e.code})") from e
            raise

    files: Dict[str, Optional[Path]] = {"cons_file": None}
    files["genes_db"] = get("genes.db")
    _validate_prebuilt_file(files["genes_db"], min_size=100_000, kind="genes.db", url=base_url)

    fa_gz = f"{organism}.fa.gz"
    if f"{fa_gz}.gzi" in listed:
        # bgzipped FASTA + its two indexes, kept compressed.
        files["fasta_file"] = get(fa_gz)
        get(f"{fa_gz}.fai")
        get(f"{fa_gz}.gzi")
    else:
        # Legacy layout: plain-gzip FASTA (decompressed here) or an uncompressed .fa.
        fasta_plain_path = base_path / f"{organism}.fa"
        if skip_existing and fasta_plain_path.exists():
            files["fasta_file"] = fasta_plain_path
        else:
            try:
                files["fasta_file"] = get(fa_gz, is_gz=True)
            except (DataUnavailableError, gzip.BadGzipFile):
                (base_path / fa_gz).unlink(missing_ok=True)
                files["fasta_file"] = get(f"{organism}.fa")

    _validate_prebuilt_file(
        files["fasta_file"], min_size=1_000_000, kind="FASTA", url=base_url, allow_fasta_header=True
    )
    return files


__all__ = [
    "download",
    "download_and_ungzip",
    "download_genome_data",
    "download_prebuilt_data",
    "DataUnavailableError",
]
