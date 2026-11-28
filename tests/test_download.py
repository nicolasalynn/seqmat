import gzip

from seqmat.download import download, download_and_ungzip


def test_download_and_ungzip_from_file_url(tmp_path):
    src = tmp_path / "src"
    src.mkdir()
    gz = src / "data.log.gz"            # rstrip(".gz") would have produced "data.lo"
    with gzip.open(gz, "wb") as f:
        f.write(b">chr1\nACGT\n")
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    out = download_and_ungzip(gz.as_uri(), out_dir)
    assert out.name == "data.log"
    assert out.read_bytes() == b">chr1\nACGT\n"
    assert sorted(p.name for p in out_dir.iterdir()) == ["data.log"]   # no .gz, no .part


def test_download_skip_existing(tmp_path):
    src = tmp_path / "a.txt"
    src.write_text("new")
    dest = tmp_path / "d"
    dest.mkdir()
    (dest / "a.txt").write_text("old")
    assert download(src.as_uri(), dest, skip_existing=True).read_text() == "old"
    assert download(src.as_uri(), dest).read_text() == "new"
