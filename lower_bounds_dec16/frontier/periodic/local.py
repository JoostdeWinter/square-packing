"""Combine the unmodified Karakuş mesh-16 driver with de Winter's exact checker."""
from pathlib import Path
import tempfile,sys,subprocess,os,time
from audit import ROOT,read
sys.dont_write_bytecode=True
sys.path.insert(0,str(ROOT/'upstream'))
import periodic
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
        if WINDOWS:
            periodic.compile_checker=trap_wall
        periodic.verify(work,exe,1,16)
    if '--field-only' not in sys.argv:
        import gridverify
        from audit import SUPPLEMENT
        with tempfile.TemporaryDirectory() as d:
            work=Path(d)
            exe=work/'quick'
            subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',ROOT/'quick.cpp','-o',exe],check=True)
            gridverify.verify(SUPPLEMENT,work,exe,1,5)
    print('PASS',UNIT,'seconds including compilation',round(cpu()-t0,3))
