"""Read goodpjw2008's submission.csv v179 locally or fetch that exact Kaggle file."""

from pathlib import Path
import hashlib
import io
import re
import urllib.request
import zipfile

URL = (
    "https://www.kaggle.com/api/v1/datasets/download/"
    "goodpjw2008/squares-in-squares-union-register-packings/submission.csv?datasetVersionNumber=179"
)
DIGEST = "161c6802e5afdf1901fb4a1498ef0a1f30c48e55002115e23504aaf6c8521945"


def read_csv(path):
    if path:
        raw = Path(path).read_bytes()
    else:
        with urllib.request.urlopen(URL, timeout=120) as response:
            raw = response.read()
    if raw.startswith(b"PK"):
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            (csvfile,) = [
                v for v in z.infolist() if v.filename.split("/")[-1] == "submission.csv"
            ]
            if csvfile.file_size > 60_000_000:
                raise ValueError("unexpected dataset size")
            raw = z.read(csvfile)
    if hashlib.sha256(raw).hexdigest() != DIGEST:
        raise ValueError(
            "Expected submission.csv from Union Register v179. File SHA-256 differs."
        )
    return raw


def extract(raw, n):
    rows = re.findall(rb"^\d+," + str(n).encode("ascii") + rb",[^\r\n]+", raw, re.MULTILINE)
    if len(rows) != n or [int(row.split(b",")[2]) for row in rows] != list(range(n)):
        raise ValueError(f"Unexpected seed rows for {n}")
    return rows
