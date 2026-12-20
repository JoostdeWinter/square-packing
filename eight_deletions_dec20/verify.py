"""Replay all 14 bounds. By default use the published reference lemma in #1331.
Pass --all to also derive the reference floor from its source data.
"""
import argparse, io, os, struct, subprocess, sys, tempfile, time, zlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'area'))
import replay, rebuild, check316, contraction, tables
def run(command, **kw):
    return subprocess.run(command,check=True,**kw)
def hints(name='branches.z'):
    s=io.BytesIO(zlib.decompress((ROOT/'line'/name).read_bytes()))
    parts=[]
    for i in range(24):
        size,=struct.unpack('<I',s.read(4))
        assert 0<size<16000000
        data=s.read(size)
        assert len(data)==size
        parts.append(data)
    assert not s.read(1)
    return parts

def line(exe,idx,part,cost):
    data=ROOT/'line'
    cmd=[exe,'18','10','316','25000000',str(check316.T),data/'lines.txt',str(idx),'24',data/'fine']
    proc=run(cmd,input=part,capture_output=True)
    words=proc.stdout.decode().split()
    assert words[:6]==['GEOMETRY_PASS','316','part',str(idx),'of','24']
    def get(k):return int(words[words.index(k)+1])
    assert get('failures')==0 and get('nodes')==len(part) and get('cost')==cost
    assert get('threshold')==check316.T and get('base_balance')==316*check316.T-cost
    assert get('roots')==(60543+23-idx)//24
    assert proc.stderr.decode().strip()=='leaf checks '+str(part.count(b'\x01'))
    return 316,(get('roots'),get('adjusted_regions'),part.count(b'\x01'))

def area_part(exe,n,data,stride,idx):
    p=run([exe,str(idx),str(stride),'0'],input=data,stdout=subprocess.PIPE)
    return n,replay.read_log(p.stdout.decode(),stride,idx,0)

def compiler(o):
    flags=[os.environ.get('CXX','g++'),'-O3','-std=c++17','-UNDEBUG']
    if not o.portable:flags+=['-march=native']
    if o.sanitize:flags+=['-fsanitize=undefined','-fno-sanitize-recover=all']
    if os.name=='nt':flags+=['-Wl,--stack,67108864']
    return flags

def crosscheck(tmp,o):
    data=ROOT/'line'
    combined=tmp/'thresholds'
    combined.write_text(str(check316.T)+'\n'+(data/'fine').read_text('ascii'),encoding='ascii')
    exe=tmp/('second.exe' if os.name=='nt' else 'second')
    flags=['-DREPEAT_GRID=1','-DBOARD=18','-DTILES=316','-DRESOLUTION=10','-DSHORTEN=25000000']
    run([*compiler(o),*flags,data/'other.cpp','-o',exe])
    def test(item):
        i,part=item
        proc=run([exe,data/'lines.txt',combined,str(i),'24'],input=part,stdout=subprocess.PIPE)
        words=proc.stdout.decode().split()
        assert len(words)==9 and words[:2]==['CROSS',str(i)]
        roots,nodes,leaves,empty,depth,cost,delta=map(int,words[2:])
        assert nodes+roots==2*(leaves+empty) and depth<=69 and roots>0
        assert cost==315999463712 and delta==316*check316.T-cost
        assert nodes-empty==len(part) and leaves==part.count(b'\x01')
        return roots,nodes,leaves,empty
    parts=sorted(enumerate(hints('other.z')),key=lambda p:-len(p[1]))
    with ThreadPoolExecutor(max_workers=o.jobs) as pool:
        counts=tuple(map(sum,zip(*pool.map(test,parts))))
    assert counts==(337242,45564396,22949404,1415)
    print('PASS second 316 geometry, 337242 roots, 22949404 fresh leaf checks',flush=True)

def verify(tmp,o):
    flags=compiler(o)
    area_ids={112,113,135,136,160,161,187,188} & o.requested
    if not area_ids and 316 not in o.requested:return
    def build(src,name):
        exe=tmp/(name+('.exe' if os.name=='nt' else ''))
        run([*flags,ROOT/src,'-o',exe])
        return exe
    with ThreadPoolExecutor(max_workers=min(o.jobs,2)) as b:
        if area_ids:ae=b.submit(build,'area/src/cover.cpp','area')
        if 316 in o.requested:
            le=b.submit(build,'line/fast.cpp','line')
            cost=check316.check()
        table=tables.get('area/bounds.csv')
        tasks=[]
        checks={}
        stride=13
        for r in table:
            if int(r['n']) not in area_ids:continue
            rebuild.check(r)
            n,L,total,rule,body=replay.inspect(r)
            assert rule==0 and n not in checks
            checks[n]=L,total,{}
            nodes=[int(row.split()[1]) for row in (ROOT/f'area/logs/{n}.txt').read_text().splitlines() if row[0].isdigit()]
            body=body.encode()
            for i in range(stride):
                tasks.append((sum(nodes[i::stride]),area_part,(ae,n,body,stride,i)))
        assert set(checks)==area_ids
        if 316 in o.requested:
            for j,s in enumerate(hints()):tasks.append((len(s)*0.3,line,(le,j,s,cost)))
    def task(call,params):
        return call(params[0].result(),*params[1:])
    lines=[]
    with ThreadPoolExecutor(max_workers=o.jobs) as pool:
        todo=[pool.submit(task,fn,args) for count,fn,args in sorted(tasks,key=lambda x:-x[0])]
        for part in as_completed(todo):
            n,items=part.result()
            if n==316:
                lines.append(items)
            else:
                L,total,records=checks[n]
                assert records.keys().isdisjoint(items.keys())
                records.update(items)
                if len(records)==84:
                    loss,bins,leaves=replay.charge(records)
                    assert loss==bins==0 and n>total
                    print('PASS',n,'>',float(L),'all 84 roots,',leaves,'leaves',flush=True)
    assert all(len(entry[2])==84 for entry in checks.values())
    if 316 in o.requested:
        assert len(lines)==24 and tuple(map(sum,zip(*lines)))==(60543,264,10092381)
        print('PASS 316 > 17.975, 60543 regions, 10092381 fresh leaf checks',flush=True)

def main():
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):raise SystemExit('Enable assertions first.')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--jobs',type=int,default=max(1,min(6,os.cpu_count() or 1)),choices=range(1,33),metavar='N')
    ap.add_argument('--all',action='store_true',help='also recheck the published reference floor')
    ap.add_argument('--reference',action='store_true',help='check only the reference floor')
    ap.add_argument('--portable',action='store_true',help='omit -march=native')
    ap.add_argument('--sanitize',action='store_true',help='extra undefined behaviour checks')
    ap.add_argument('--cross',action='store_true',help='also run the slower alternate line program')
    options={int(r['n']) for r in tables.get('bounds.csv')}
    ap.add_argument('--n',type=int,nargs='+',choices=sorted(options),metavar='N',
                    help='choose endpoints: '+', '.join(map(str,sorted(options))))
    o=ap.parse_args()
    o.requested=set(o.n or options)
    if o.reference and (o.n or o.all or o.cross):ap.error('--reference runs separately')
    if o.cross and 316 not in o.requested:ap.error('--cross requires 316 in the selection')
    start=time.monotonic()
    def elapsed():
        return f'{time.monotonic()-start:.2f} s'
    print('Workers',o.jobs,flush=True)
    run([sys.executable,'-B',ROOT/'verify_files.py'])
    if not o.reference:
        tables.verify()
        cited=bool(o.requested & {833,891,892,952,953})
        if cited:
            contraction.main()
            run([sys.executable,'-B',ROOT/'from_literal.py'])
        with tempfile.TemporaryDirectory() as tmp: verify(Path(tmp),o)
        label='14 endpoints' if not o.n else 'n = '+', '.join(map(str,sorted(o.requested)))
        print('PASS',label,'using #1331 as cited.' if cited else '', 'Time',elapsed(),flush=True)
    if o.cross:
        stage=time.monotonic()
        with tempfile.TemporaryDirectory() as tmp:crosscheck(Path(tmp),o)
        print('Second geometry %.2f s'%(time.monotonic()-stage),flush=True)
    if o.all or o.reference:
        opts=[flag for flag in ['--portable','--sanitize'] if getattr(o,flag[2:])]
        run([sys.executable,'-B',ROOT/'reference/run.py','--jobs',str(o.jobs),*opts])
        print('PASS reference included. Family transfer and new deductions are written proofs.',flush=True)
    elif cited:
        print('Side-23 reference computation omitted. Pass --all to include it.')
    print('COMPLETE',elapsed())
if __name__=='__main__':main()
