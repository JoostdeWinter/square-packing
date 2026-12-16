"""Validate checksums for all listed members of this extracted archive."""
from pathlib import Path
import hashlib
ROOT=Path(__file__).resolve().parent.parent
seen=set()
for line in (ROOT/'SHA256SUMS').read_text(encoding='utf-8').splitlines():
    expected,name=line.split('  ',1)
    path=(ROOT/name).resolve()
    if not path.is_relative_to(ROOT) or name in seen or not path.is_file():
        raise ValueError(f'Unexpected or missing member {name}')
    if hashlib.sha256(path.read_bytes()).hexdigest()!=expected:
        raise ValueError(f'Content mismatch for {name}')
    seen.add(name)
if not {'verify.py','README.md','records.csv'}<=seen:
    raise ValueError('Incomplete manifest')
print(f'All {len(seen)} listed files match SHA256SUMS.')
