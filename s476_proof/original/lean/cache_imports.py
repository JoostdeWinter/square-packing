"""Use the Mathlib cache for exactly the directly imported modules and their closure."""
import os,re,subprocess
from pathlib import Path
w=Path(__file__).parent.resolve()
os.chdir(w)
mods=set()
for lib in ['SqCover','SqCheck']:
    for f in (w/lib).rglob('*.lean'):
        mods.update(re.findall(r'^import (Mathlib\.[\w.]+)',f.read_text(encoding='utf-8'),re.M))
if not mods:raise RuntimeError('No direct Mathlib imports found')
subprocess.run(['lake','exe','cache','get',*sorted(mods)],check=True)
