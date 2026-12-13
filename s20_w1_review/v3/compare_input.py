"""Optional provenance audit. Run against a full copy of the pinned s20_proof folder."""
from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
import sys, shutil, subprocess, json

def check(ok):
    if not ok: raise ValueError('input or output mismatch')

def hashfile(path):
    return sha256(path.read_bytes()).hexdigest()

def extract(folder,work,jobs):
    check(hashfile(folder/'SHA256SUMS')=='11903e8c9eaa7df99b0697b9eebc5383a9049c11e05243340d8db798a285e4f1')
    for line in (folder/'SHA256SUMS').read_text().splitlines():
        h,name=line.split(None,1)
        check(hashfile(folder/name)==h)
    copy=work/'source'
    shutil.copytree(folder,copy)
    path=copy/'run.py'
    old=path.read_text()
    key='    pending=[];tot=0'
    check(old.count(key)==1)
    path.write_text(old.replace(key,"    write(work/'raw.txt',report.stdout)\n"+key))
    dest=work/'first'
    subprocess.run([sys.executable,'-Bu',str(path),str(dest),'--jobs',str(jobs)],check=True)
    return dest

def compare(folder,d):
    expected=json.loads((folder/'results/reference-digests.json').read_text())
    for name,paths in [('32-bin setup and list',['marks.txt','start','remaining.txt']),
                       ('32-bin profiles',['profiles']),('mask records',['classes'])]:
        items=[]
        for s in paths:
            p=d/s
            for file in sorted(p.rglob('*')) if p.is_dir() else [p]:
                if file.is_file():items.append([file.relative_to(d).as_posix(),hashfile(file)])
        buf=json.dumps(sorted(items),separators=(',',':')).encode('ascii')
        check([len(items),sha256(buf).hexdigest()]==expected[name])
        print('Matched',len(items),name)
    late=set((folder/'results/unresolved-at-five.txt').read_text().splitlines())
    middle=set((d/'remaining.txt').read_text().splitlines())
    check(len(late)==88 and len(middle)==594 and late<=middle)
    rows=[]
    for line in (d/'raw.txt').read_text().splitlines():
        a,b,count,*v=map(int,line.split())
        check(len(v)==21*count)
        for t in range(0,len(v),21):
            p=f'{a}_{b} '+' '.join(map(str,v[t:t+20]))
            check((v[t+20]==0)==(p in middle))
            rows.append(p+' '+str(0 if p in late else 1 if p in middle else 2))
    check(len(set(rows))==8400 and sorted(rows)==(Path(__file__).parent/'assignments.txt').read_text().splitlines())
    print('Matched all 8400 assignment rows and comparison labels')

if __name__=='__main__':
    source=Path(sys.argv[1]).resolve()
    with TemporaryDirectory() as work:
        compare(source,extract(source,Path(work),int(sys.argv[2]) if len(sys.argv)>2 else 4))
