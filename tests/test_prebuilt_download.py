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
