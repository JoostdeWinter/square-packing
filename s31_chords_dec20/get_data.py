"""Download wlo2's four input files and his licence into data/ and check their SHA-256.
The files come from the pinned commit of https://github.com/wlo2/s31-exact-proof (MIT licence).
Python 3.9 or later, standard library only.
"""
import hashlib
import urllib.request
from pathlib import Path

COMMIT = 'c9e65f422b1a5fa7a9d2adcb4fe675d34d3ca5d9'
URL = f'https://raw.githubusercontent.com/wlo2/s31-exact-proof/{COMMIT}/'
FILES = [
    ('cover6.py', 'tools/cover6.py', 'ce83884ff3a49c97eaaa1a8cad69cddbe841898ceb2527a340e9f051a4dcdd8c'),
    ('initial-64', 'lean_cover/part2/initial-64', '55f320de1f4df00e8f85deaaad067c9ef65cccc5b9d520ad743a3bac59a01526'),
    ('cert-64', 'lean_cover/part2/cert-64', '7d0d3eed29947bcf3590333b8ecfffd2680e5455007fefa5556f3603c2d94176'),
    ('classes.csv', 'data/classes.csv', 'ad47ca604ff56c9da7d566150ea797940f7ed854e7c84bdc8362c59ecbc74028'),
    ('LICENSE', 'LICENSE', 'de3c3fb98a8d2fe4fa97a7d8a65dbfe42bdb248454b72870707c1f213a2c204f'),
]

data = Path(__file__).resolve().parent / 'data'
data.mkdir(exist_ok=True)
for name, source, digest in FILES:
    target = data / name
    if not (target.is_file() and hashlib.sha256(target.read_bytes()).hexdigest() == digest):
        with urllib.request.urlopen(URL + source, timeout=180) as response:
            content = response.read()
        if hashlib.sha256(content).hexdigest() != digest:
            raise SystemExit('FAIL ' + name)
        target.write_bytes(content)
    print('PASS', name)
print('PASS', len(FILES), 'input files of wlo2 in data/')
