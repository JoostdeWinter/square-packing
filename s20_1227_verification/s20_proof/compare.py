"""Compare recalculated proof files with the preceding version's full run."""
import json,re,hashlib,sys,os
from argparse import ArgumentParser
from pathlib import Path
root=Path(__file__).resolve().parent

def files(d):
    # The replay directory can contain reruns under numbered subdirectories.
    book=json.loads((d/'audit.json').read_text())
    def place(stage):
        entry=book.get(stage)
        if not entry:raise ValueError('incomplete replay at '+stage)
        name=entry['directory']
        if not re.fullmatch(stage+r'(?:-[0-9]+)?',name):raise ValueError('bad stage directory')
        p=d/name
        if p.is_symlink() or not p.is_dir():raise ValueError('bad stage path')
        return p
    covers=place('covers');a=place('stage1');b=place('stage2')
    end=place('endpoint');final=place('final')
    yield 'covers',covers,['cover_all.py.log','orbits.py.log']
    yield '32-bin setup and list',a,['marks.txt','start','remaining.txt']
    yield '32-bin profiles',a,['profiles']
    yield 'mask records',a,['classes']
    yield '64-bin setup',b,['marks.txt','start','shifts.txt','depth.txt']
    yield '64-bin profiles',b,['profiles']
    yield '64-bin decisions',b,['checks']
    yield 'surviving enclosures',b,['poses']
    yield 'reduction files',end,[p.name for p in end.iterdir() if p.name not in ('tools','shortcut.py.log')]
    yield 'terminal work files',final,['calc']
    yield 'terminal histories',final,['decisions.json']

def summary(base,names):
    rows=[]
    def visit(key):
        p=base/key
        if p.is_symlink():raise ValueError('unexpected symlink '+str(p))
        if p.is_dir():
            for child in os.listdir(p):visit(key+'/'+child)
        elif p.is_file():
            rows.append([key,hashlib.sha256(p.read_bytes()).hexdigest()])
        else:raise ValueError('missing file '+str(p))
    for k in names:visit(k)
    buf=json.dumps(sorted(rows),separators=(',',':')).encode('ascii')
    return [len(rows),hashlib.sha256(buf).hexdigest()]

def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('audit',type=Path,help='completed local audit directory')
    d=parser.parse_args().audit
    expected=json.loads((root/'results/reference-digests.json').read_text())
    count=0
    for name,p,names in files(d):
        outcome=summary(p,names)
        if outcome!=expected.pop(name):raise ValueError('different calculation in '+name)
        print('Matched',outcome[0],name)
        count+=outcome[0]
    if expected:raise ValueError('missing file groups')
    print('PASS',count,'calculation files match the previous fast release')
    print('This comparison checks file equality only.')
if __name__=='__main__':main()
