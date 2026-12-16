"""Re-encode final MPFR coordinates to exact rational answers and compare bytes."""
from pathlib import Path
from tempfile import TemporaryDirectory
import sys, os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
from polish import loadpath, rational, writecert, packcheck
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent))
from cornercheck import check
cases=[127,232,271,304,306,308]
with TemporaryDirectory() as directory:
    for n in (list(map(int,sys.argv[1:])) or cases):
        if n not in cases:
            raise ValueError(n)
        p=loadpath(base/f'{n}.txt')
        output=Path(directory)/f'{n}.cert'
        writecert(output,rational(p,packcheck(p)[1],75))
        check(output)
        if output.read_bytes() != (base.parent/'certificates'/output.name).read_bytes():
            raise ValueError(f"Certificate differs for {n}.")
        print(n,"matches exactly")
