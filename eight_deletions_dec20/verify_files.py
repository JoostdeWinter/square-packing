"""Check the files listed in the manifest, excluding the manifest itself."""
import hashlib
from pathlib import Path
base=Path(__file__).resolve().parent
lines=(base/'SHA256SUMS').read_text(encoding='ascii').splitlines()
seen=set()
for line in lines:
    digest,name=line.split('  ',1)
    p=(base/name).resolve()
    if name in seen or base not in p.parents or hashlib.sha256(p.read_bytes()).hexdigest()!=digest:
        raise SystemExit('FAIL '+name)
    seen.add(name)
print('PASS',len(seen),'file digests')
