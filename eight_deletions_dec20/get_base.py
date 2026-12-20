"""Download Poojan Vachharajani's reference files into base/ and check their SHA-256.
The files come from his pinned commit of square-packing-proofs (folder k2minus7-family).
Python 3.10 or later, standard library only.
"""
import hashlib
import urllib.request
from pathlib import Path

COMMIT = 'e544dcb0c1961ddb24a6e4e19b081b34cacaec2d'
URL = f'https://raw.githubusercontent.com/pj-mathematician/square-packing-proofs/{COMMIT}/k2minus7-family/'
FILES = [
    ('FAMILY66P_c22518d8f2f4b052.tar.gz', 'certificate/FAMILY66P_c22518d8f2f4b052.tar.gz',
     'c22518d8f2f4b052e729caa9f2618a6e341820dc83304d3319a56f893463de47'),
    ('incumbent.board.json', 'board/incumbent.board.json',
     '923dac7316257cad3248797fb6646a9b252202c57d8a1011e7e0d46c343fc3e8'),
    ('PROOF.md', 'PROOF.md',
     'f90994a1c6687d817f8e5216b93b540f68fe6a8a971d057bd893b957e90de250'),
    ('REPLAY.md', 'certificate/REPLAY.md',
     '6b02efeef3326d5f9423d6d3eec82fbb74cdb249104e21c82be330e0ea81f8a8'),
]

base = Path(__file__).resolve().parent / 'base'
base.mkdir(exist_ok=True)
for name, source, digest in FILES:
    target = base / name
    if not (target.is_file() and hashlib.sha256(target.read_bytes()).hexdigest() == digest):
        with urllib.request.urlopen(URL + source, timeout=120) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != digest:
            raise SystemExit('FAIL ' + name)
        target.write_bytes(data)
    print('PASS', name)
print('PASS', len(FILES), 'reference files in base/')
