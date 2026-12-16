"""Find the native compiler and run the actual wall checker before queuing work."""
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT=Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit('Run with Python assertions enabled.')

def integrity():
    count=0
    for line in (ROOT/'SHA256SUMS').read_text(encoding='utf-8').splitlines():
        sha,name=line.split('  ',1)
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=sha:
            raise SystemExit(f'File mismatch: {name}. Extract a fresh copy of the complete ZIP.')
        count+=1
    if not count:
        raise SystemExit('Empty SHA256SUMS.')
    print('PASS',count,'file checksums',flush=True)

def prepare():
    if sys.version_info < (3,10) or sys.maxsize < 2**32:
        raise SystemExit('Use 64-bit Python 3.10 or later.')
    if os.name=='nt':
        os.environ['PYTHONUTF8']='1'
        base=Path(os.environ.get('LOCALAPPDATA',str(Path.home()/'AppData/Local')))
        options=[Path(os.environ['CXX'])] if os.environ.get('CXX') else []
        # Search the WinLibs location used by winget, then standard native installs.
        options.extend(sorted((base/'Microsoft/WinGet/Packages').glob('BrechtSanders.WinLibs*/mingw64/bin/g++.exe'),reverse=True))
        options.extend(Path(p) for p in (r'C:\msys64\ucrt64\bin\g++.exe',r'C:\mingw64\bin\g++.exe'))
        for prog in ('g++','c++'):
            found=shutil.which(prog)
            if found:
                options.append(Path(found))
        compiler=None
        for opt in options:
            p=shutil.which(str(opt))
            if p is not None:
                compiler=Path(p).resolve()
                break
        if compiler is None:
            raise SystemExit('No native 64-bit g++ found. See WINDOWS.md for WinLibs setup.')
        os.environ['CXX']=str(compiler)
        # Keep the compiler's runtime DLLs ahead of copies shipped with Git Bash.
        os.environ['PATH']=str(compiler.parent)+os.pathsep+os.environ.get('PATH','')
        print('Compiler',compiler,flush=True)
        for folder in (ROOT,Path(tempfile.gettempdir())):
            if not str(folder).isascii():
                print('The compiler and proof programs use narrow filenames. If a file fails to open, use short ASCII paths for extraction, TEMP and TMP.',flush=True)
    elif not shutil.which(os.environ.get('CXX','c++')):
        raise SystemExit('C++ compiler not found. Set CXX to the compiler executable.')

def preflight(wall=True):
    """Test C++17, signed 128-bit arithmetic, data paths and the C++ runtime."""
    print('Checking the compiler and runtime before starting the proof jobs...',flush=True)
    with tempfile.TemporaryDirectory() as work:
        w=Path(work)
        source=w/'probe.cpp'
        source.write_text('''#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#ifdef NDEBUG
#error Assertions required
#endif
int main(int argc, char** argv) {
  static_assert(sizeof(__int128_t)==16 && sizeof(void*)==8);
  std::ifstream in(argv[1]);
  std::int64_t n;
  if (!(in >> n) || std::clamp<std::int64_t>(n,0,1000)!=116) return 1;
  std::cout << (long long)((__int128_t(n)<<80)>>80) << "\\n";
}
''',encoding='ascii')
        inp=w/'data with spaces.txt'
        inp.write_text('116\n',encoding='ascii')
        exe=w/'probe'
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',source,'-o',exe],check=True)
        assert subprocess.check_output([exe,inp],text=True).strip()=='116'
    if wall:
        # Use the same imports as both the standalone and strongest corner proofs.
        for folder in ('polish','strict'):
            subprocess.run([sys.executable,'-B','-c','import checked; assert checked.old.M==16'],
                           cwd=ROOT/'frontier'/folder,check=True)
        code = ('import tempfile, local; from pathlib import Path; '
                'd=tempfile.TemporaryDirectory(); local.WINDOWS=True; '
                'local.low(Path(d.name)); d.cleanup()')
        subprocess.run([sys.executable,'-B','-c',code],cwd=ROOT/'frontier'/'strong',check=True)
    print('PASS setup. No geometry results are inferred from this test.',flush=True)

if __name__=='__main__':
    integrity()
    prepare()
    preflight()
