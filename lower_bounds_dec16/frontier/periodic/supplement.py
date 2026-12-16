"""Extra G70 corner coverage check. Uses unmodified de Winter grid verifier."""
from pathlib import Path
import tempfile,sys,subprocess,os,time
from audit import ROOT,read
sys.dont_write_bytecode=True
import gridverify
if not __debug__:raise SystemExit('Enable assertions')
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from portable_timing import clock as cpu, UNIT, WINDOWS, trap_wall

if __name__=='__main__':
    read()
    t0=cpu()
    with tempfile.TemporaryDirectory() as d:
        work=Path(d)
        exe=work/'quick'
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',ROOT/'quick.cpp','-o',exe],check=True)
        gridverify.verify(ROOT/'G70_8.68363.txt',work,exe,1,5)
    print('PASS',UNIT,'seconds including compilation',round(cpu()-t0,3))
