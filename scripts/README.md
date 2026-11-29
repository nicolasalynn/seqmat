# Scripts

Helper scripts for maintainers.

## publish_prebuilt.py

Build `genes.db` (format 2), a bgzipped FASTA with `.fai`/`.gzi`, and a `manifest.json`
(sha256 + size per file) from Ensembl/UCSC sources, then upload them to the Hugging Face
dataset `nicolasalynn/shared-assets` under `seqmat/{organism}/`.

```bash
pip install huggingface_hub && hf auth login      # write token
python scripts/publish_prebuilt.py --workdir ~/seqmat-build --organisms hg38 mm39
python scripts/publish_prebuilt.py --workdir ~/seqmat-build --no-upload   # build only
```

To convert an existing format-1 `genes.db` without rebuilding (keeps its old annotation
bugs, only changes the storage format):

```python
from seqmat.genes_db import convert_legacy
convert_legacy("genes.db", "genes_v2.db")
```

## upload_prebuilt_to_s3.sh (legacy)

Upload `genes.db`, FASTA, and conservation data to the SeqMat prebuilt S3 bucket (e.g. `seqmat-prebuilt-public`).

**Usage:**
```bash
./scripts/upload_prebuilt_to_s3.sh [DATA_ROOT] [BUCKET]
```
- `DATA_ROOT`: path to seqmat data root (where `hg38/`, `mm39/` live), or set `SEQMAT_DATA_DIR`
- `BUCKET`: S3 bucket name in the account you’re authenticated to

Uploads per organism: `genes.db` (if present), `{org}.fa.gz` (from `{org}.fa` or `{org}.fa.gz`), and when present both `conservation.db` and `conservation.pkl`.

**Example:**
```bash
export SEQMAT_PREBUILT_BUCKET=seqmat-prebuilt-public
./scripts/upload_prebuilt_to_s3.sh
# or
./scripts/upload_prebuilt_to_s3.sh /path/to/seqmat_base seqmat-prebuilt-public
```

See repo README (Data Setup) for S3 bucket setup: public read, restricted upload.

---

## convert_conservation_to_db.py

Convert `conservation.pkl` to `conservation.db` (SQLite, same pattern as genes.db).

**Usage:**
```bash
# From repo root; path = directory containing conservation.pkl, or path to the .pkl file
python scripts/convert_conservation_to_db.py /path/to/hg38
# or
python scripts/convert_conservation_to_db.py /path/to/hg38/conservation.pkl
```
Writes `conservation.db` in the same directory. Prebuilt download tries `.db` first, then `.pkl`.
