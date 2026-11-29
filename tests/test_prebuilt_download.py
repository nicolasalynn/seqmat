"""download_prebuilt_data against a local HTTP server: mirror fallback, checksums, bgzip FASTA."""
import functools
import hashlib
import http.server
import json
import random
import threading

import pysam
import pytest

from seqmat.download import download_prebuilt_data
from seqmat.errors import DataUnavailableError


@pytest.fixture
def server(tmp_path):
    root = tmp_path / "www"
    root.mkdir()
    handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=str(root))
    handler.log_message = lambda *a, **k: None
    httpd = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    yield root, f"http://127.0.0.1:{httpd.server_address[1]}"
    httpd.shutdown()


def _publish(org_dir, tamper=False):
    """Write a bgzipped FASTA + indexes, a fake genes.db and a manifest, like the publish script."""
    org_dir.mkdir(parents=True)
    rng = random.Random(0)
    seq = "".join(rng.choices("ACGT", k=4_500_000))
    fa = org_dir / "hg38.fa"
    fa.write_text(">chr1\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
    pysam.tabix_compress(str(fa), str(org_dir / "hg38.fa.gz"), force=True)
    fa.unlink()
    pysam.faidx(str(org_dir / "hg38.fa.gz"))
    (org_dir / "genes.db").write_bytes(b"SQLite format 3\x00" + b"\x00" * 200_000)
    files = {}
    for p in org_dir.iterdir():
        files[p.name] = {"sha256": hashlib.sha256(p.read_bytes()).hexdigest(), "size": p.stat().st_size}
    if tamper:
        files["genes.db"]["sha256"] = "0" * 64
    (org_dir / "manifest.json").write_text(json.dumps({"files": files}))
    return seq


def test_falls_back_to_second_mirror_and_keeps_bgzip(server, tmp_path, monkeypatch):
    root, url = server
    seq = _publish(root / "good" / "hg38")
    monkeypatch.setattr("seqmat.download.get_prebuilt_mirrors", lambda: [f"{url}/missing", f"{url}/good"])
    out = tmp_path / "out"
    files = download_prebuilt_data("hg38", out)
    assert files["fasta_file"].name == "hg38.fa.gz"          # kept compressed
    assert {p.name for p in out.iterdir()} == {"genes.db", "hg38.fa.gz", "hg38.fa.gz.fai", "hg38.fa.gz.gzi"}
    with pysam.FastaFile(str(files["fasta_file"])) as fa:   # random access works on the bgzip file
        assert fa.fetch("chr1", 2_000_000, 2_000_050) == seq[2_000_000:2_000_050]


def test_checksum_mismatch_rejects_file(server, tmp_path, monkeypatch):
    root, url = server
    _publish(root / "bad" / "hg38", tamper=True)
    monkeypatch.setattr("seqmat.download.get_prebuilt_mirrors", lambda: [f"{url}/bad"])
    with pytest.raises(DataUnavailableError, match="Checksum mismatch"):
        download_prebuilt_data("hg38", tmp_path / "out")
    assert not (tmp_path / "out" / "genes.db").exists()


def test_stale_config_mirror_does_not_hide_defaults(monkeypatch):
    # Older versions saved the legacy S3 URL in config.json; it must not replace the defaults.
    from seqmat import config
    monkeypatch.delenv("SEQMAT_PREBUILT_DATA_BASE_URL", raising=False)
    monkeypatch.setattr(config, "load_config", lambda: {"prebuilt_data_base_url": "https://old.example/"})
    mirrors = config.get_prebuilt_mirrors()
    assert mirrors[0] == "https://old.example"
    assert mirrors[1:] == [m.rstrip("/") for m in config._PREBUILT_MIRRORS_DEFAULT]


def test_redirecting_mirror_falls_through(server, tmp_path, monkeypatch):
    # S3 answers a wrong-region request with a bare 301; treat it like a missing mirror.
    root, url = server
    _publish(root / "good" / "hg38")

    class Moved(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            self.send_response(301); self.end_headers()
        log_message = lambda *a, **k: None
    httpd = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Moved)
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    try:
        moved = f"http://127.0.0.1:{httpd.server_address[1]}"
        monkeypatch.setattr("seqmat.download.get_prebuilt_mirrors", lambda: [moved, f"{url}/good"])
        files = download_prebuilt_data("hg38", tmp_path / "out")
        assert files["fasta_file"].name == "hg38.fa.gz"
    finally:
        httpd.shutdown()
