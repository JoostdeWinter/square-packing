"""Audit the 40 strongest claims or replay an explicitly selected set of proofs."""
import argparse, csv, hashlib, importlib.util, json, os, platform, re
import subprocess, sys, tempfile, time, zipfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
TURBO = 'Turbo-packing-extended.zip'
INTEGER = 'SquareMath-Integer-Proofs.zip'
HANDOFF = 'SquareMath-24h-Handoff.zip'
BUNDLES = {TURBO:'Turbo-packing-extended', INTEGER:'square-proofs', HANDOFF:'Handoff'}
EXACT = {k*k-7 for k in range(19,34)}
FOUR = {30,38,43,58}
REMAINING = {137,162,189,217,248,281,316,352,353,391,392,432,433,476,521,568,617,668,721,776,833}
ALL = EXACT | FOUR | REMAINING
PARTS = 8
NT = os.name == 'nt'
def digest(b):
    return hashlib.sha256(b).hexdigest()

def readcsv(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def readjson(p):
    return json.loads(p.read_bytes())

def module(name,p):
    spec=importlib.util.spec_from_file_location(name,p)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

def audit_files(dest):
    manifest=(HERE/'SHA256SUMS').read_bytes()
    checked=set()
    for line in manifest.decode().splitlines():
        h,n=line.split('  ',1)
        assert n not in checked and digest((HERE/n).read_bytes())==h, 'Changed file '+n
        checked.add(n)
    assert set(BUNDLES)|{'check40.py','Lower-bounds.csv','expected.json','accounting.py','checkers/line.cpp','checkers/repeat.cpp','checkers/replay.cpp'} <= checked
    assert {'evidence/remaining-21.txt','evidence/ordered-36.txt','evidence/FiveBounds-replay.txt','evidence/Integers-30-58.txt'} <= checked
    print('SHA-256 OK for',len(checked),'package files.',flush=True)
    for name,prefix in BUNDLES.items():
        # Verify the internal manifest in memory. Only materialize files
        # needed for this set of certificates and their reference checkers.
        with zipfile.ZipFile(HERE/name) as z:
            seen=set()
            for item in z.infolist():
                assert item.filename.startswith(prefix+'/')
                path=item.filename[len(prefix)+1:]
                assert path not in seen and '\\' not in path and ':' not in path
                assert not path.startswith('/') and '..' not in path.split('/')
                seen.add(path)
            hashes={}
            for line in z.read(prefix+'/SHA256SUMS').decode().splitlines():
                h,rel=line.split('  ',1)
                rel=rel.removeprefix('./')
                assert rel in seen and rel not in hashes
                hashes[rel]=h
            for rel in seen:
                if not rel or rel.endswith('/'):continue
                blob=z.read(prefix+'/'+rel)
                if rel in hashes:
                    assert digest(blob)==hashes[rel],rel
                if name==TURBO:
                    if rel!='results.csv' and not rel.startswith(('seven/proofs/','repair33/direct/','shortened/','repeating/')):continue
                    if '/credits/' in rel or ('/logs/' in rel and rel.split('/logs/')[-1].count('/')):continue
                elif name==INTEGER:
                    if rel.startswith('data/') and not rel.startswith(('data/30/','data/58/')):continue
                elif not rel.startswith(('FiveBounds/','base/src/','base/area.py')):continue
                output=dest/prefix/rel
                output.parent.mkdir(exist_ok=True,parents=True)
                output.write_bytes(blob)
    return digest(manifest)

def stats(text):
    p=re.search(r'roots (\d+) nodes (\d+) depth (\d+)',text)
    if not p:
        p=re.search(r'(\d+) roots\s+(\d+) visits\s+depth (\d+)',text)
    assert p, text[:90]
    return list(map(int,p.groups()))

def check_receipt(s,case,j,stride=None):
    if stride is None:stride=PARTS
    n=case['n']
    k,u,nn,d,t=case['params']
    roots=case['cover'][0]
    assert nn==n
    count=len(range(j,roots,stride))
    start=(f"PASS {n} part {j} of {stride} threshold {t} cost {case['cost']} "
           f"margin {case['margin']} roots {count} nodes ")
    assert s.startswith(start) and re.fullmatch(r'\d+ depth \d+ failures 0 CPU [\d.eE+-]+\s*',s[len(start):]), s[:220]
    a=stats(s)
    assert a[0]==count and a[1]>=count>0 and 0<=a[2]<=51
    return a

def reduced(parts):
    return [sum(r[0] for r in parts),sum(r[1] for r in parts),max(r[2] for r in parts)]

def audit(dest,compare=False):
    fast=module("accounting",HERE/"accounting.py")
    t=dest/BUNDLES[TURBO]
    i=dest/BUNDLES[INTEGER]
    h=dest/BUNDLES[HANDOFF]
    # The source modules below are read only after the archive and internal hashes pass.
    iv=module('integer_verify',i/'verify.py')
    area=module('area',h/'base/area.py')
    repeat=module('repeating_grid',t/'repeating/run.py')
    line={folder:module('charge',t/folder/'charge.py') for folder in ('seven/proofs','repair33/direct','shortened')}
    turbo={int(r['n']):r for r in readcsv(t/'results.csv')}
    integer={int(r['n']):r for r in readcsv(i/'claims.csv')}
    hand={n:readjson(h/f'FiveBounds/{n}.json') for n in (38,43,58,162,189)}
    merged=readcsv(HERE/'Lower-bounds.csv')
    raw=readjson(HERE/'expected.json')
    cases={v['n']:v for v in raw}
    assert set(cases)==ALL=={int(r['n']) for r in merged} and len(raw)==len(merged)==40
    assert {n for n in integer if n>=354 and integer[n]['relation']=='='}==EXACT
    assert set(turbo)==EXACT|REMAINING|{58}
    for r in merged:
        n=int(r['n'])
        c=cases[n]
        winners=[]
        if n in turbo: winners.append((Q(turbo[n]['endpoint']),turbo[n]['relation']))
        if n in integer: winners.append((Q(integer[n]['side']),integer[n]['relation']))
        if n in hand: winners.append((Q(hand[n]['side']),'>' if n in (38,43) else '>='))
        best=max(winners,key=lambda x:(x[0],{'=':2,'>':1,'>=':0}[x[1]]))
        assert (Q(c['endpoint']),c['relation'])==best==(Q(r['exact_endpoint']),r['relation'])
        q,rel=best
        assert (rel=='=')==(n in EXACT) and (rel=='>')==(n in (38,43))
        if n in EXACT: assert q.denominator==1 and q*q==n+7
        if n in (38,43):
            c['folder']=h
            c['input']=fast.area_input(hand[n],h/f'FiveBounds/{n}.gz')
            if compare:assert c['input']==area.prepare(hand[n],h/f'FiveBounds/{n}.gz')
            msg=f"PASS {n} > {c['endpoint']} 84 angular roots"
            assert msg in (h/'FiveBounds/replay.log').read_text().splitlines() and c['cover']==[84,None,None]
            assert (h/'FiveBounds/replay.log').read_bytes()==(HERE/'evidence/FiveBounds-replay.txt').read_bytes()
        elif n in (30,58):
            c['folder']=i
            c['iv']=iv
            row=c['row']=integer[n]
            k,nn,u,d=iv.accounting(row)
            c['cost']=int(row['S'])+int(row['L'])
            c['margin']=int(row['margin'])
            c['params']=(k,u,nn,d,int(row['T']))
            s=(HERE/'evidence/Integers-30-58.txt').read_text()
            G=int(row['G'])
            N=k*G-d
            cuts={G//2,N//2}
            for jj in range(k*u+1):
                x=jj*(G//u)-(0 if 2*jj<k*u else d//2 if 2*jj==k*u else d)
                cuts.update(y for y in (x-G//2,x+G//2) if G//2<=y<=N//2)
            bounds=sorted(cuts)
            gaps=[b-a for a,b in zip(bounds,bounds[1:])]
            small=[1,8,16,24] if u<=12 else [1,8,16] if u<20 else [1,8]
            assert d>0 and c['cover'][0]==7*len(gaps)**2
            assert c['cross'][0]==(10-len(small))*len(gaps)**2+sum(
                sum(3 if 320*g>top*G else 1 for g in gaps)**2 for top in small)
            for a,label in [('cover','primary'),('cross','cross')]:
                key=f"VERIFIED {a} n={n} roots={c[a][0]} nodes={c[a][1]}"
                assert key in s.splitlines()
                parts={}
                for record in s.splitlines():
                    if record.startswith(f"{a} {n} PASS "):
                        out=record.split(' ',2)[-1]
                        if a=='cover':
                            j=int(out.split()[3])
                            assert out.startswith(f"PASS {n} part {j} of 3 margin {c['margin']} roots ")
                            data=stats(out)
                            assert data[0]==len(range(j,c['cover'][0],3))
                        else:
                            j,roots,v,l,e,dep,cost,m=map(int,out.split()[1:])
                            assert 2*(l+e)==v+roots and cost==c['cost'] and m==c['margin']
                            data=[roots,v,dep]
                        assert j not in parts
                        parts[j]=data
                assert set(parts)==set(range(3)) and reduced(parts.values())==c[a]
                assert [str(n),label,*map(str,c[a])] in [z.split() for z in (i/'checks.tsv').read_text().splitlines()]
        else:
            group=c['group']
            folder=c['folder']=t/group
            periodic=group=='repeating'
            assert c['type']==('repeat' if periodic else 'line')
            if periodic:
                c['path']=folder/'data'/str(n)/'lines.txt'
                result=fast.periodic_data(c['path'].parent)
                if compare:assert result==repeat.audit(c['path'].parent)
                params,side,cost,count=result
                assert params[2]==n and side==q
                margin=n*params[-1]-cost
            else:
                row=next(z for z in readcsv(folder/'charges.csv') if int(z['n'])==n)
                result=fast.line_data(row,folder/'charges'/str(n))
                if compare:assert result==line[group].check_data(row)
                cost,S,P,T,margin,w=result
                assert S==P==0 and Q(row['side'])==q
                c['path']=folder/'charges'/str(n)/'lines.txt'
                params=(int(row['board']),int(row['resolution']),n,int(row['shorten']),T)
                count=7*w*w
            c.update(cost=cost,params=params,margin=margin)
            assert margin==params[-1]*n-cost>0
            log='first.txt' if n==1082 else str(n)+('.txt' if periodic else '_first.txt')
            text=(folder/'logs'/log).read_text()
            assert 'PASS ' in text and 'FAIL' not in text and c['cover'][0]==count and stats(text)==c['cover']
            if n==1082:
                assert f"PASS s({n}) = {q} " in text and 'COMPLETE' in text
                assert f"total <= {cost}   required {n} x {params[-1]}   margin {margin}" in text
            elif text.startswith('PASS '):
                assert check_receipt(text.splitlines()[0],c,0,1)==c['cover']
            else:
                assert periodic and f"PASS s({n}) >= {q} " in text
                assert f"cost {cost}   threshold {params[-1]}   margin {margin}   roots {count}" in text
            if periodic:
                details=folder/'logs'/f'{n}_parts.txt'
                if details.is_file():
                    parts=details.read_text().splitlines()
                    assert len(parts) in (10,12)
                    assert reduced([check_receipt(out,c,j,len(parts)) for j,out in enumerate(parts)])==c['cover']
            if n in EXACT:
                second='second.txt' if n==1082 else str(n)+'_second.txt'
                text=(folder/'logs'/second).read_text()
                assert 'COMPLETE' in text and f'PASS s({n}) = {q} ' in text and c['cross']==stats(text)
                assert f"total <= {cost}   required {n} x {params[-1]}   margin {margin}" in text
                assert c['cross'][0]==32*((params[0]-1)*params[1]//2)**2
    rows=(HERE/'evidence/remaining-21.txt').read_text().splitlines()
    seen=defaultdict(dict)
    for s in rows:
        n,j=int(s.split()[1]),int(s.split()[3])
        assert n in REMAINING and j not in seen[n]
        seen[n][j]=check_receipt(s,cases[n],j)
    assert set(seen)==REMAINING
    for n in seen:
        assert set(seen[n])==set(range(PARTS)) and reduced(seen[n].values())==cases[n]['cover']
    # Version 2 full geometry tests, in addition to the earlier records.
    tests=HERE/'evidence/v2'
    for n in (137,189,354):
        lines=(tests/f'primary-{n}.txt').read_text().splitlines()
        assert len(lines)==8
        data=[check_receipt(out,cases[n],j,8) for j,out in enumerate(lines)]
        assert reduced(data)==cases[n]['cover']
    c=cases[354]
    k,u,_,_,_=c['params']
    for stride in (8,17):
        lines=(tests/f'second-354-{stride}.txt').read_text().splitlines()
        assert len(lines)==stride
        data=[]
        for j,out in enumerate(lines):
            tok=out.split()
            assert tok[0]=='PASS' and len(tok)==9
            jj,roots,v,l,e,dep,cost,m=map(int,tok[1:])
            assert (jj,cost,m)==(j,c['cost'],c['margin']) and 2*(l+e)==v+roots
            assert roots==32*len(range(j,((k-1)*u//2)**2,stride)) and 0<=dep<=54
            data.append([roots,v,dep])
        assert reduced(data)==c['cross']
    # Current grid checkers. Their rows are sorted by left end and then by right end,
    # so the visit counts no longer depend on the standard library's sort.
    grid={n for n in cases if cases[n]['type'] in ('line','repeat')}
    assert grid==EXACT|REMAINING and all(('ordered' in cases[n])==(n in grid) for n in cases)
    seen=defaultdict(dict)
    for s in (HERE/'evidence/ordered-36.txt').read_text().splitlines():
        n,j=int(s.split()[1]),int(s.split()[3])
        assert n in grid and j not in seen[n]
        seen[n][j]=check_receipt(s,cases[n],j,8)
    assert set(seen)==grid
    for n in grid:
        c=cases[n]
        assert set(seen[n])==set(range(8)) and reduced(seen[n].values())==c['ordered']
        assert c['ordered'][0]==c['cover'][0] and c['ordered'][2]==c['cover'][2]
    print('All 49 v2 records match. Primary checks at 137, 189, 354 and both splits of the second check at 354.')
    print('The 168 additional receipts for 21 counts agree with the original roots, visits and maximum depths.')
    print('The 288 receipts of the 36 grid counts with the fixed segment order agree with the ordered counts.')
    print('AUDIT OK. All 40 selected endpoints, exact budgets, source hashes and stored counts agree.')
    print('15 equalities, 23 non-strict inequalities, 2 strict inequalities. Second traversals recorded for 17 counts.')
    if compare:print('Reference comparison OK. All 36 grid budgets agree. Both area inputs match byte for byte.')
    return cases

def shell(args,**kw):
    p=subprocess.run([str(x) for x in args],text=True,encoding='utf-8',errors='replace',capture_output=True,**kw)
    if p.returncode:
        raise RuntimeError(f'{Path(str(args[0])).name} exited with {p.returncode} '
                           f'(0x{p.returncode & 0xffffffff:08X})\n'
                           f'arguments: {list(map(str,args[1:]))}\nstdout: {p.stdout[-1200:]}\nstderr: {p.stderr[-1800:]}')
    return p.stdout

def recipe(c,a):
    n=c['n']
    f=c['folder']
    if c['type']=='area':
        return 'area',f/'base/src/cover.cpp',[]
    k,u,_,d,_=c['params']
    defines=[f'-DBOARD={k}',f'-DTILES={n}',f'-DRESOLUTION={u}',f'-DSHORTEN={d}']
    if c['type']=='selectors':
        key='selector_cross' if a.cross else 'cover'
        return key+str(n),f/'src'/(key+'.cpp'),defines
    if a.cross:
        if a.original:
            return 'cross'+str(n),f/'src/replay.cpp',defines
        c['runtime_board']=[k,n]
        return 'replay'+str(u),HERE/'checkers/replay.cpp',[f'-DRESOLUTION={u}']
    key=c['type']
    if a.original:
        src=f/('check.cpp' if key=='repeat' else 'src/line.cpp')
    else:
        src=HERE/'checkers'/(key+'.cpp')
    return key,src,[]

def command(c,exe,j,cross):
    n=c['n']
    offset=[j,PARTS]
    if c['type']=='area':return [exe]
    if c['type']=='selectors':
        f=c['folder']/'data'/str(n)
        if cross:return [exe,f/'lines.txt',f/'points.txt',c['images'],*offset]
        return [exe,f/'lines.txt',f/'selectors.txt',f/'points.txt',*offset]
    if cross:
        return [exe,c['path'],c['path'].parent/'points.txt',*offset,*c.get('runtime_board',[])]
    return [exe,*c['params'],c['path'],*offset]

def parse(c,j,cross,out):
    n=c['n']
    if c['type']=='area':
        lines=out.splitlines()
        assert len(lines)==85 and lines[-1]=='PASS 84'
        for i,z in enumerate(lines[:-1]):
            k,nodes,leaves,least,splits,depth=map(int,z.split())
            assert k==i and nodes>=leaves>0 and least>=2**48
        return [84,0,0]
    k,u,_,d,t=c['params']
    if cross:
        tok=out.split()
        assert tok[0]=='PASS' and len(tok)==9
        jj,roots,v,l,e,dep,cost,m=map(int,tok[1:])
        assert (jj,cost,m)==(j,c['cost'],c['margin']) and roots>0 and 2*(l+e)==v+roots and 0<=dep<=54
        if n in EXACT: assert roots==32*len(range(j,((k-1)*u//2)**2,PARTS))
        return [roots,v,dep]
    if c['type']=='selectors':
        lines=out.splitlines()
        assert len(lines)==2 and lines[0]==f"Lines {c['row']['L']} selectors {c['row']['S']} points 0 threshold {t}"
        assert lines[1].startswith(f"PASS {n} part {j} of {PARTS} margin {c['margin']} roots ")
        r=stats(lines[1])
        assert r[0]==len(range(j,c['cover'][0],PARTS)) and r[1]>=r[0] and 0<=r[2]<=51
        return r
    return check_receipt(out,c,j)

def select(a):
    choices={'all':ALL, 'remaining':REMAINING, 'exact':EXACT,'four':FOUR, 'second':EXACT|{30,58}}
    if a.n:
        chosen=set(a.n)
        if not chosen<=ALL:raise SystemExit('Unknown count in --n')
    else:
        chosen=choices[a.run]
    if a.cross and not chosen<=choices['second']:
        raise SystemExit('A second checker is available for the 15 exact values and for 30 and 58.')
    return sorted(chosen)

def replay(dest,cases,manifest,a):
    selected=select(a)
    outdir=HERE/'work'
    outdir.mkdir(exist_ok=True)
    label='cross' if a.cross else 'cover'
    logdir=outdir/(time.strftime('%Y%m%d-%H%M%S')+'-'+str(os.getpid())+'-'+str(time.time_ns()%1000000))
    logdir.mkdir()
    flags=['-std=c++17','-O3','-UNDEBUG']
    if not a.portable and not a.original:flags+=['-march=native']
    if NT:
        flags+=['-static','-mstackrealign','-Wl,--stack,67108864','-Wl,--no-insert-timestamp']
        if a.portable: flags+=['-fno-tree-vectorize']
    if a.sanitize:flags+=['-fsanitize=undefined','-fno-sanitize-recover=all']
    version=shell([a.cxx,'--version']).splitlines()[0]
    print('Compiler',version,flush=True)
    started=time.perf_counter()
    ready={}
    tasks=[]
    with (logdir/'progress.txt').open('w',encoding='utf-8') as log:
        def say(*z):
            print(*z,flush=True)
            print(*z,file=log,flush=True)
        say('Platform',platform.platform(),version,flags,'Workers',a.jobs,'Parts',PARTS,'Selected',selected)
        say('Run folder',logdir)
        for n in selected:
            c=cases[n]
            key,source,defines=recipe(c,a)
            parts=1 if a.smoke or n in (38,43) else PARTS
            # Reuse completed data only. No compiler output is executed
            # from the cache, even when resuming an interrupted job.
            build=digest(json.dumps([manifest,a.cxx,version,flags,defines,key,
                                     digest(source.read_bytes()),label,PARTS]).encode())
            saved_build=outdir/'cache'/('build-'+build+'.txt')
            def location(binary):
                return outdir/'cache'/digest(json.dumps([build,binary,n]).encode())
            if not a.fresh and saved_build.is_file():
                binary=saved_build.read_text(encoding='ascii').strip()
                assert re.fullmatch('[a-f0-9]{64}',binary)
                folder=location(binary)
                if all((folder/f'{j}.json').is_file() for j in range(parts)):
                    tasks.extend((n,j,None,folder) for j in range(parts))
                    continue
            if build not in ready:
                exe=dest/(key+('.exe' if NT else ''))
                say('Compile',source.name,*defines)
                shell([a.cxx,*flags,*defines,source,'-o',exe])
                ready[build]=exe,digest(exe.read_bytes())
                saved_build.parent.mkdir(parents=True,exist_ok=True)
                temp=saved_build.with_suffix('.'+str(os.getpid())+'.tmp')
                temp.write_text(ready[build][1],encoding='ascii')
                temp.replace(saved_build)
            if a.cross and c['type']=='selectors':
                c['images']=dest/('tags-'+str(n)+'.txt')
                c['iv'].expand_images(c['row'],c['folder']/'data'/str(n),c['images'])
            exe,binary=ready[build]
            folder=location(binary)
            folder.mkdir(parents=True,exist_ok=True)
            tasks.extend((n,j,exe,folder) for j in range(parts))
        # Start long cases early. The final workers then finish short parts.
        if not a.smoke:
            tasks.sort(key=lambda t:-(cases[t[0]][label][1] or 0) if t[2] is not None else 1)
        def one(task):
            n,j,exe,folder=task
            c=cases[n]
            file=folder/f'{j}.json'
            if file.exists() and not a.fresh:
                saved=readjson(file)
                assert saved['signature']==folder.name and digest(saved['out'].encode())==saved['sha256']
                output=saved['out']
                data=parse(c,j,a.cross,output)
                reused=True
            else:
                assert exe is not None, 'Cached partition disappeared. Run the command again.'
                output=shell(command(c,exe,j,a.cross),input=c.get('input'))
                data=parse(c,j,a.cross,output)
                temp=file.with_suffix('.'+str(os.getpid())+'.tmp')
                temp.write_text(json.dumps(dict(signature=folder.name,out=output,sha256=digest(output.encode()))),encoding='utf-8')
                temp.replace(file)
                reused=False
            (logdir/f'n{n:04d}-{j:02d}.txt').write_text(output,encoding='utf-8')
            return n,j,data,reused
        stats_by_n=defaultdict(dict)
        count=cachehits=completed=0
        pool=ThreadPoolExecutor(a.jobs)
        futures={pool.submit(one,t):t for t in tasks}
        try:
            for future in as_completed(futures):
                n,j,exe,folder=futures[future]
                try:
                    _,_,row,used=future.result()
                except BaseException as e:
                    say('STOP at',n,'part',j,repr(e))
                    raise
                count+=1
                cachehits+=int(used)
                rows=stats_by_n[n]
                assert j not in rows
                rows[j]=row
                elapsed=time.perf_counter()-started
                if a.smoke:
                    say('SMOKE ONLY',n,'part 0 of',PARTS,'(roots, visits, depth)',row)
                elif len(rows)==(1 if n in (38,43) else PARTS):
                    expected=cases[n][label]
                    if label=='cover' and not a.original and 'ordered' in cases[n]:
                        expected=cases[n]['ordered']
                    actual=reduced(rows.values())
                    assert actual==[v or 0 for v in expected],(n,actual,expected)
                    completed+=1
                    say(f"OK {completed}/{len(selected)}   n={n}   {label}   roots={actual[0]}",
                        '' if n in (38,43) else f'visits={actual[1]} depth={actual[2]}',
                        f'elapsed={elapsed:.1f}s')
                elif count%8==0:
                    say(f'{count}/{len(tasks)} partitions complete in {elapsed:.1f}s')
        finally:
            pool.shutdown(wait=True,cancel_futures=True)
        assert count==len(tasks)
        if a.smoke:
            say('SMOKE ONLY. Partial tests do not establish any bound.')
        else:
            assert completed==len(selected)
            say('COMPLETE',completed,('count.' if completed==1 else 'counts.'),count-cachehits,'new partitions.',cachehits,'reused local partitions.',f'Seconds including builds {time.perf_counter()-started:.2f}')
            if cachehits:say('Use --fresh to force new geometry for every selected partition.')

def main():
    global PARTS
    if not __debug__:raise SystemExit('Use Python without -O or PYTHONOPTIMIZE.')
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group()
    group.add_argument('--run',choices=['remaining','exact','four','all','second'])
    group.add_argument('--n',type=int,nargs='+')
    group.add_argument('--smoke',action='store_true',help='Test one partition of each C++ family')
    parser.add_argument('--parts',type=int,help='Partition count, 1 to 64. Defaults to 8, or 17 for second checks.')
    parser.add_argument('--jobs',type=int,default=min(8,os.cpu_count() or 1))
    parser.add_argument('--cross',action='store_true',help='Use with --n or --run exact for a second traversal')
    parser.add_argument('--compare',action='store_true',help='Also run the archived accounting and compare it with the fast audit')
    parser.add_argument('--fresh',action='store_true',help='Ignore previously completed local partitions')
    parser.add_argument('--original',action='store_true',help='Use the archived C++ instead of the optimized line checkers')
    parser.add_argument('--portable',action='store_true',help='Avoid processor-specific compiler options')
    parser.add_argument('--sanitize',action='store_true',help='Ask GCC for undefined behaviour checks')
    parser.add_argument('--cxx',default=os.getenv('CXX','g++'))
    a=parser.parse_args()
    if a.run=='second':a.cross=True
    if a.smoke:
        a.n=[30,354] if a.cross else [30,137,354]
        a.fresh=True
    if a.parts is not None and not 1<=a.parts<=64:parser.error('Use 1 through 64 partitions')
    if a.parts is not None and a.smoke:parser.error('Smoke tests always use one part in 64')
    if not 1<=a.jobs<=64:parser.error('Use 1 through 64 workers')
    if a.cross and not (a.run or a.n):parser.error('Specify --run second or --n')
    start=time.perf_counter()
    with tempfile.TemporaryDirectory() as td:
        dest=Path(td).resolve()
        signature=audit_files(dest)
        cases=audit(dest,a.compare or a.original)
        print(f'Audit time {time.perf_counter()-start:.2f} s.',flush=True)
        if not a.run and not a.n:
            print('AUDIT ONLY. Saved evidence and arithmetic checked. No new geometry run.')
            return
        PARTS=64 if a.smoke else a.parts or (17 if a.cross else 8)
        replay(dest,cases,signature,a)
if __name__=='__main__':main()
