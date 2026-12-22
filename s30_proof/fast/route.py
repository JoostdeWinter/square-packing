"""Construct either a selector-recording or selector-reading translation unit."""
from pathlib import Path
import subprocess as sp
import tempfile
import sys
import os

HERE=Path(__file__).resolve().parent
PROOF=HERE.parent/'proof'

def once(source,old,new):
    if source.count(old)!=1:
        raise ValueError('Unexpected original source near '+old)
    return source.replace(old,new)

def generate(original,record=False):
    s=original
    if record:
        s=once(s,'void search(int d){','ofstream choices;\nvoid search(int d){')
        s=once(s,'if((searchMode&16777216)&&d>=12)lookahead::pick(par,best,kind,v);','''if((searchMode&16777216)&&d>=12){
     ll before=sources;
     lookahead::pick(par,best,kind,v);
     choices << (best*2+kind/2) << " " << (sources-before) << "\\n";
   }''')
        begin='choices.open("rec/"+to_string(idx)+".txt");if(!choices)throw runtime_error("hints");'
        end='choices.close(); if(!choices)throw runtime_error("write hints");'
    else:
        s=once(s,'#include "picks.h"','#include "route.h"')
        begin='lookahead::begin(idx);'
        end='lookahead::finish();'
    s=once(s,'int idx=stoi(argv[1]);','int idx=stoi(argv[1]); '+begin)
    s=once(s,'bool success=!failed&&!stalled;',end+'bool success=!failed&&!stalled;')
    return '#define RANK_SPAN 1\n'+s

def collect(folder):
    """Sum source visits spent solely on discarded lookahead probes."""
    lines=['index,trial_visits,selectors']
    for p in sorted(folder.glob('*.txt'),key=lambda p:int(p.stem)):
        pairs=[tuple(map(int,l.split())) for l in p.read_text().splitlines()]
        lines.append('%d,%d,%s'%(int(p.stem),sum(y for x,y in pairs),
                     bytes(x for x,y in pairs).hex()))
    return '\n'.join(lines)+'\n'

def regenerate():
    import shutil
    with tempfile.TemporaryDirectory() as work:
        d=Path(work)
        (d/'rec').mkdir()
        shutil.copytree(PROOF/'data',d/'data')
        shutil.copyfile(PROOF/'order',d/'order')
        (d/'record.cc').write_text(generate((PROOF/'sight.cc').read_text(),True))
        sp.run(['g++','-DBINS=64','-O3','-march=native','-std=c++17','-I',str(PROOF),
                'record.cc','-o','record'],cwd=d,check=True)
        for f in sorted((PROOF/'second').glob('*.out')):
            ref=[l.split() for l in f.read_text().splitlines()]
            args=[d/'record',ref[0][1],'6','13','30000',ref[0][6],'90','6000','0']
            out=sp.check_output(args+[r[1] for r in ref[1:]],text=True,cwd=d).splitlines()
            if len(out)!=len(ref):raise ValueError(f.name)
            for record,line in zip(ref,out):
                fields=line.split()
                if len(fields)!=len(record) or any(b!=c for k,(b,c) in
                        enumerate(zip(fields,record)) if k not in (17,18,26)):
                    raise ValueError('Recorder changed a tree in '+f.name)
            print('Reconstructed',f.name,flush=True)
        if collect(d/'rec')!=(HERE/'routes.csv').read_text():
            raise ValueError('Different selector records')
        print('Selectors reproduced. No direct or prerequisite proof checks here.')

if __name__=='__main__':
    regenerate()
