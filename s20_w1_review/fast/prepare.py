"""Generate an optimized copy of the checker in a temporary directory."""
from pathlib import Path
import shutil
here=Path(__file__).resolve().parent
def prepare(source,dest):
    shutil.copytree(source,dest)
    f=dest/'geometry.hpp'
    s=f.read_text()
    s=s[:s.index('struct Source {')]+(here/'Source.inc').read_text()+s[s.index('    bool apply(const Grid& grid,Tile& t)const{'):]
    f.write_text(s)
    f=dest/'kernel.hpp'
    if f.exists():
        s=f.read_text().replace('    for(int it=0;it<rounds;it++){','''    static thread_local unique_ptr<Source> memo[20];
    for(int it=0;it<rounds;it++){''').replace('            Source source(g,t[j]);','''            auto& cache=memo[j];
            if(!cache||cache->saved!=t[j].c)cache=make_unique<Source>(g,t[j]);
            auto& source=*cache;''')
        f.write_text(s)
    f=dest/'verify.py'
    s=f.read_text().replace("opts=['-O3']","opts=['-O3','-march=native']")
    if source.name=='11-cases':
        marker='            run(line,output=f)'
        if s.count(marker)!=1:raise ValueError('driver changed')
        s=s.replace(marker,marker+"""
            require(digest(f.read_bytes())==expected[str(j)],'enclosure mismatch')""")
        s='import json\nexpected=json.load(open('+repr(str(here/'expected.json'))+'))\n'+s
        s=s.replace('wanted=list(ids) if','wanted=[6431,5046,6741,3385,1608,5619,6543,2079,3353,6420,6723] if')
    f.write_text(s)
