"""Audit the comparison offline or replay the selected lower-bound certificates."""
from pathlib import Path
import os, sys, tempfile, subprocess, time, csv, argparse, math, hashlib, json
from fractions import Fraction as Q
from collections import defaultdict, Counter
from contextlib import redirect_stdout, nullcontext
import io
if not __debug__:
    raise SystemExit('Use Python with assertions enabled.')
ROOT = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
os.environ['DW1246_ROOT'] = os.environ['SMALL_REF'] = str(ROOT/'ref')
sys.path[:0] = [str(ROOT/d) for d in ('ref','large','large_end','smallalt/deliver','smallhigh','frontier/wedge')]
import replay, geometry as geo, gridverify, cert, join, signed, phase_period, multi, padcut
import replay_small, replay_economy, verify_high, extra_grid
from single import project
from diced import slices
from frontier.polish import net
from frontier.strict import windows
BASE = ROOT/'frontier/baseline'
HALF = ROOT/'frontier/periodic'
EXACT = {'exact10':ROOT/'analytical/ninetyfour', 'exact11':ROOT/'eleven', 'exact12-31':ROOT/'analytical/eighteen'}
MINIMUM = 1 << 48
assert geo.M == MINIMUM


def cpu():
    t = os.times()
    return t.user + t.system + t.children_user + t.children_system


def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))


def run(path, *args, verbose=False):
    r = subprocess.run([sys.executable,'-B',path,*args], cwd=path.parent, text=True,
                       stdout=None if verbose else subprocess.PIPE)
    if r.returncode:
        if r.stdout:
            print(r.stdout)
        r.check_returncode()


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_claim(r, base):
    n, m, t = map(int,(r['n'],r['source'],r['border']))
    assert 1 <= n <= 1000 and base[n]['status'] == 'open'
    assert 1 <= m <= 1000 and t >= 0
    side = Q(r['side'])
    assert side > Q(r['comparison']) == Q(base[n]['lower'])
    assert side - Q(r['comparison']) == Q(r['gain'])
    k = math.isqrt(n)
    assert k*k < n and k < side <= k+1
    assert side <= Q(base[n]['upper']), (n,side,base[n]['upper'])
    # Grow a hypothetical packing by t layers of k+i plus k+i-1 unit squares.
    assert math.isqrt(m) == k+t and m <= n + (k+t)**2 - k*k
    if r['proof'] in EXACT:
        assert r['relation'] == '=' and side == k+1
    else:
        assert r['relation'] == ('>=' if r['proof'].startswith('shifted/') else '>')
    if not r['proof'].startswith('period/'):
        assert all(r[j] == '0' for j in ('k','d','A'))
    return m, side+t


def periodic(name, items, binary, args):
    paths = [ROOT / d / (name+'.json') for d in ('large/fields','large_end/fields','frontier/fam/fields')]
    [path] = [p for p in paths if p.is_file()]
    w = cert.Witness(path.with_suffix('.txt'))
    j = json.loads(path.read_text())
    assert w.sha == j['sha256'] and w.mass0 == Q(j['mass0'])
    assert w.c1 == Q(j['c1']) and w.c2 == Q(j['c2']) and w.trim == j['trim']
    assert [r[0] for r in j['bins']] == list(range(84))
    for i,depth,num,leaves,low in j['bins']:
        assert 1 <= depth <= 8 and num >= leaves > 0 and low >= MINIMUM
    for m,L,r in items:
        k,d,A = map(int,(r['k'],r['d'],r['A']))
        assert k == math.isqrt(m) and k >= w.k0
        assert L == k + w.alpha + Q(d,w.S)
        if 1000<=A<=1896:
            mass = padcut.joined_mass(w,k,d,A)
        elif d and 2305<=A<=3072:
            mass = windows.joined_mass(w,k,d,A)
        elif d and 2049<=A<=2304:
            mass = net.joined_mass(w,k,d,A)
        elif d and 1<=A<=128:
            mass = signed.joined_mass(w,k,d,A)
        elif d and 129<=A<=640:
            mass = phase_period.joined_mass(w,k,d,A)
        elif d and 641<=A<=896:
            mass = multi.joined_mass(w,k,d,A)
        elif d:
            mass = join.joined_mass(w,k,d,A)
        else:
            assert A == 0
            mass = w.mass(k)
        assert 0 < mass < m, (name,m,mass)
    if binary:
        hints = {r[0]:r[1] for r in j['bins']}
        actual = cert.prove(w.path, binary, workers=args.workers, hints=hints)
        if args.match:
            assert actual['bins'] == j['bins']
        print('nodes',sum(t[2] for t in actual['bins']),'least',min(t[-1] for t in actual['bins']))


def mid(name, binary, args, folder):
    path = ROOT/folder/'grids'/(name+'.txt')
    rec = json.loads((ROOT/folder/'receipts'/(name+'.json')).read_text())
    assert digest(path) == rec['sha256']
    if folder=='micro' and rec['n']>=485:
        from micro import blocks
        logs=rec['receipts']
        assert sorted((e,i) for e,i,*_ in logs)==[(f'b{x}{y}',i) for x in range(2) for y in range(2) for i in range(84)]
        for e,i,d,num,leaves,low in logs:
            assert 1<=d<=8 and num>=leaves>0 and low>=MINIMUM
        hints={(e,i):d for e,i,d,*_ in logs}
        n,L,mass,got=blocks.check(path,binary,args.workers,hints)
        assert n==rec['n'] and L==Q(rec['L']) and mass==Q(rec['mass'])<n
        if binary and args.match:assert got==logs
        return n,L
    if folder=='micro' and rec['n']>=325:
        from micro import fullgrid
        n,L,mass,rows = fullgrid.load(path)
    else:
        n,L,mass,rows = gridverify.load(path)
    assert n == rec['n'] and L == Q(rec['L']) and mass == Q(rec['mass']) < n
    logs = rec['receipts']
    assert sorted((e,i) for e,i,*_ in logs) == [('full',i) for i in range(84)]
    for e,i,d,num,leaves,low in logs:
        assert 1 <= d <= 8 and num >= leaves > 0 and low >= MINIMUM
    if binary:
        def box(low,p,q):
            a,b = math.floor(low), math.ceil(geo.G*L/2)
            return a,a,b,b
        hints = {(e,i):d for e,i,d,*_ in logs}
        got = replay.directions(binary,args.workers,rows,[('full',box)],hints)
        if args.match:
            assert sorted(map(list,got)) == sorted(logs)
        print('nodes',sum(t[3] for t in got),'least',min(t[-1] for t in got))
    return n,L


def check(proof, items, binary, args):
    claims = {(m,L) for m,L,r in items}
    if proof in EXACT:
        for n,L in claims:
            k = math.isqrt(n+6)
            assert n == k*k-6 and L == k
            assert proof == ('exact10' if k==10 else 'exact11' if k==11 else 'exact12-31') and 10<=k<=31
        run(EXACT[proof]/'verify.py', *([] if args.replay else ['--quick']), verbose=args.verbose)
        return
    if proof == 'gold28':
        from gold import extend
        L=extend.check(binary,args.workers,args.whole,args.match)
        assert claims == {(28,L)}
        return
    if proof == 'core':
        run(ROOT/'audits/kminus.py',verbose=args.verbose)
        assert claims <= {(int(r['n']),Q(r['lower'])) for r in read(ROOT/'audits/kminus.csv')}
        return
    if proof in ('refit','fractional'):
        folder=EXACT['exact12-31']
        run(folder/(proof+'.py'), *([] if args.replay else ['--quick']), verbose=args.verbose)
        assert claims <= {(int(r['n']),Q(r['lower'])) for r in read(folder/(proof+'.csv'))}
        return
    if proof in ('polish','strict'):
        folder=ROOT/'frontier'/proof
        run(folder/'inequalities.py',verbose=args.verbose)
        assert claims <= {(int(r['n']),Q(r['side'])) for r in read(folder/'endpoints.csv')}
        if args.replay:
            if args.fast:
                assert binary
                run(ROOT/'accelerated/mesh.py',proof,str(binary),verbose=args.verbose)
            else:
                run(folder/'checked.py',*(['--stock'] if args.stock else []),verbose=args.verbose)
        return
    if proof in ('phase','phase-strong'):
        wedge=ROOT/'frontier/wedge'
        strong=proof=='phase-strong'
        run(wedge/'phase.py',*(['--strong'] if strong else []),verbose=args.verbose)
        assert claims <= {(int(r['n']),Q(r['side'])) for r in read(wedge/(proof+'.csv'))}
        if strong and args.replay:
            run(ROOT/'frontier/strong/local.py',verbose=args.verbose)
        return
    if proof == 'wedge':
        wedge=ROOT/'frontier/wedge'
        run(wedge/'audit.py',verbose=args.verbose)
        assert claims <= {(int(r['n']),Q(r['side'])) for r in read(wedge/'endpoints.csv')}
        return
    if proof == 'half':
        run(HALF/'audit.py',verbose=args.verbose)
        assert claims <= {(int(r['n']),Q(r['side'])) for r in read(HALF/'endpoints.csv')}
        if args.replay and args.whole and not args.strong:
            run(HALF/'local.py',verbose=args.verbose)
        return
    kind,name = proof.split('/')
    assert name and all(c.isalnum() or c in '.-_' for c in name)
    if kind == 'shifted':
        from analytical.shifted import verify as shifted
        n=int(name)
        k,d=shifted.CASES[n]
        assert claims=={(n,k-Q(d,shifted.G))}
        run(ROOT/'analytical/shifted/verify.py',name,*([] if args.replay else ['--quick']),verbose=args.verbose)
        return
    if kind == 'clearance':
        from frontier.clearance import verify as clearance
        path=project.ROOT/'fields'/(name+'.txt')
        row=clearance.check(path,project)
        assert claims=={(row['n'],Q(row['side']))}
        saved=[r for r in read(ROOT/'frontier/clearance/endpoints.csv') if r['profile']==path.name]
        assert saved == [{key:str(value) for key,value in row.items()}]
        if args.replay:
            project.replay(args.projector,[path])
        return
    if kind == 'projection':
        path=project.ROOT/'fields'/(name+'.txt')
        assert claims == {project.load(path)}
        if args.replay:
            project.replay(args.projector,[path])
        return
    if kind == 'chord':
        path=slices.ROOT/'validated'/(name+'.txt')
        assert claims=={slices.load(path)}
        if args.replay:
            slices.replay(args.chord,[path])
        return
    if kind == 'period':
        periodic(name,items,binary,args)
        return
    if kind in ('mid','micro'):
        folder='smallgrid' if kind=='mid' else 'micro'
        n,L=mid(name,binary,args,folder)
        if claims != {(n,L)} and n<485:
            L=extra_grid.check(ROOT/folder/'grids'/(name+'.txt'),n,L,binary,args.workers,args.match)
        assert claims=={(n,L)}
        return
    n = int(name.removesuffix('-new'))
    assert name==str(n) or (name==str(n)+'-new' and kind in ('tiny','grid'))
    if kind in ('grid','strip'):
        L = verify_high.verify(n,kind,binary,args.workers,args.whole,args.match,tag=name)
        if kind=='grid' and claims!={(n,L)}:
            L=extra_grid.check(ROOT/'smallhigh/newgrids'/(name+'.txt'),n,L,binary,args.workers,args.match)
    elif kind in ('tiny','tinystrip'):
        if kind == 'tiny':
            replay_small.check(n,binary,args.workers,tag=name)
        else:
            replay_economy.check(n,binary,args.workers,args.whole,args.match)
        path = replay_small.ROOT / ('proofs' if kind=='tiny' else 'strips') / (name+'.json')
        L = Q(json.loads(path.read_text())['side'])
    else:
        raise ValueError('Unknown proof '+proof)
    assert claims == {(n,L)}, (proof, claims, n, L)


def timed(payload):
    p,items,binary,args=payload
    t,w=cpu(),time.monotonic()
    if args.fast and binary:
        import full_batch
        full_batch.install()
    with (nullcontext() if args.verbose else redirect_stdout(io.StringIO())):
        check(p,items,binary,args)
    return p,cpu()-t,time.monotonic()-w,len(items)


def schedule(jobs,binary,args):
    if not jobs:return
    if args.jobs==1:
        for p,items in sorted(jobs.items()):
            yield timed((p,items,binary,args))
        return
    from concurrent.futures import ProcessPoolExecutor, as_completed
    # An earlier start for the largest single proofs reduces the tail of the run.
    def priority(p):
        if p in ('strict','polish','phase-strong') or (p=='half' and args.whole):return 2000
        if p.startswith('micro/') and jobs[p][0][0]>=485:return 500+jobs[p][0][0]
        if p.startswith(('projection/','clearance/','chord/')):return -1
        if p in EXACT:return 800 if not args.whole else 210
        if not args.whole and p.startswith(('strip/','tinystrip/')):return 0
        if p.startswith('period/'):return 180
        return max((n for n,L,r in jobs[p]),default=0)
    order=sorted(jobs,key=priority,reverse=True)
    with ProcessPoolExecutor(max_workers=min(args.jobs,len(order))) as pool:
        table={pool.submit(timed,(p,jobs[p],binary,args)):p for p in order}
        try:
            for f in as_completed(table):
                result=f.result()
                assert result[0]==table[f]
                yield result
        except BaseException:
            for pending in table:
                pending.cancel()
            print('Verification stopped. Pending jobs cancelled, waiting for active checks to exit.',file=sys.stderr,flush=True)
            raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay',choices=['best','economy','standalone','both','all'],help='also run coverage checks')
    parser.add_argument('--after-standalone',action='store_true',
                        help='with --replay best only, assume a completed full standalone run of this same release')
    parser.add_argument('--case',nargs='+',type=int,help='restrict verification to these counts')
    parser.add_argument('--whole',action='store_true',help='discharge predecessor geometry too')
    parser.add_argument('--jobs',type=int,default=1,help='number of certificates to verify in parallel')
    parser.add_argument('--workers',type=int,default=1,help='parallel angle bins')
    backend=parser.add_mutually_exclusive_group()
    backend.add_argument('--fast',action='store_true',help='replay all required geometry with shared translations and batched roots')
    backend.add_argument('--compact',action='store_true',help='generate exact strip trees in C++')
    backend.add_argument('--stock',action='store_true',help='use unchanged de Winter checker for area grids')
    backend.add_argument('--legacy',action='store_true',help='use the earlier batch checker with a vertex hash table')
    parser.add_argument('--verbose',action='store_true')
    parser.add_argument('--match',action='store_true',help='compare geometry statistics where supported')
    parser.add_argument('--resume',action='store_true',
                        help='save each finished job and reuse your own local progress for this selection')
    parser.add_argument('--timing',type=Path,help='write per-certificate CPU and elapsed seconds')
    args=parser.parse_args()
    assert args.workers >= 1 and args.jobs >= 1
    if args.resume and (not args.fast or args.replay not in ('standalone','best') or args.timing):
        parser.error('--resume requires --fast and --replay standalone or best, without --timing')
    if args.fast:
        if not args.replay or args.match:
            parser.error('--fast requires --replay and cannot be combined with --match')
        args.whole=True
        if args.after_standalone:
            print("Accelerated continuation after a successful full standalone replay.",flush=True)
        elif args.resume:
            print("Accelerated replay with local progress enabled. Only use your own saved checks.",flush=True)
        else:
            print("Accelerated verification from scratch. Historical traversal counters may differ.",flush=True)
    if args.after_standalone:
        if args.replay!='best':parser.error('--after-standalone requires --replay best')
        args.whole=True
    if args.replay in ('standalone','all'):
        args.whole=True
    is_windows=os.name=='nt'
    start,wall=cpu(),time.monotonic()
    if is_windows and args.replay:
        import setup_check
        setup_check.prepare()
        print('Windows timings report elapsed seconds. Child CPU time is unavailable.',flush=True)
    run(BASE/'rebuild.py',verbose=args.verbose)
    base={int(r['n']):r for r in read(BASE/'baseline.csv')}
    assert sorted(base) == list(range(1,1001))
    jobs=defaultdict(list)
    tables={}
    for file in ('best','economy','standalone'):
        if args.replay=='both' and file=='standalone':continue
        if args.replay and args.replay not in ('both','all',file):
            continue
        table = read(ROOT/(file+'.csv'))
        ns = [int(r['n']) for r in table]
        assert ns == sorted(n for n,v in base.items() if v['status']=='open')
        tables[file] = {int(r['n']):Q(r['side']) for r in table}
        if args.case:
            assert set(args.case) <= set(ns), sorted(set(args.case)-set(ns))
            table=[r for r in table if int(r['n']) in args.case]
        for r in table:
            m,L = source_claim(r,base)
            jobs[r['proof']].append((m,L,r))
        print(file,'counts',len(table),'n below 325',sum(int(r['n'])<325 for r in table),
              'exact',sum(r['relation']=='=' for r in table),flush=True)
    if 'best' in tables:
        for column in tables.values():
            assert all(tables['best'][n]>=v for n,v in column.items())
    assert jobs
    with tempfile.TemporaryDirectory() as work:
        binary=None
        args.strong='phase-strong' in jobs
        if 'phase' in jobs or args.strong:
            jobs['wedge']
        if 'wedge' in jobs:
            jobs['half']
        if 'core' in jobs:
            jobs['refit']
        if 'refit' in jobs:
            jobs['fractional']
        if 'fractional' in jobs:
            jobs['exact12-31']
        reused=set()
        if args.after_standalone:
            # Always check the new deductions. Only skip identical pose domains.
            prior=defaultdict(set)
            old=read(ROOT/'standalone.csv')
            assert [int(r['n']) for r in old]==sorted(n for n,v in base.items() if v['status']=='open')
            for r in old:
                prior[r['proof']].add(source_claim(r,base))
            if 'refit' in prior:prior['fractional']
            if 'fractional' in prior:prior['exact12-31']
            quick=argparse.Namespace(**vars(args))
            quick.replay=None
            for p in sorted(set(prior).intersection(jobs)):
                # For a periodic field the same compressed board covers all
                # its sizes and joins. The mass and join check is still needed.
                if not {(m,L) for m,L,r in jobs[p]}<=prior[p]:
                    continue
                check(p,jobs[p],None,quick)
                reused.add(p)
                del jobs[p]
                print('REUSE',p,'from prior full standalone replay',flush=True)
            print('ASSUMPTION: same standalone proofs and inputs already verified in full.',flush=True)
        progress=None
        total_jobs=len(jobs)
        if args.resume:
            from progress import Progress
            progress=Progress(args,jobs)
            for p in sorted(progress.done):
                del jobs[p]
        if is_windows and args.replay and jobs:
            wall_needed=bool({'strict','polish','phase-strong'} & jobs.keys()) or ('half' in jobs and args.whole)
            setup_check.preflight(wall=wall_needed)
        if args.replay and any(p.startswith(('projection/','clearance/')) for p in jobs):
            args.projector=project.compile_checker(Path(work)/'projection')
        if args.replay and any(p.startswith('chord/') for p in jobs):
            args.chord=slices.compile_checker(Path(work)/'chord')
        if args.replay and any((args.fast and p in ('strict','polish')) or p=='gold28' or '/' in p and not p.startswith(('projection/','clearance/','chord/','shifted/')) for p in jobs):
            if args.stock:
                binary=replay.build(Path(work))
            else:
                binary=Path(work)/('packed' if args.compact else 'batch')
                source=ROOT/('smallhigh/batch.cpp' if args.legacy else 'smallhigh/speedup/batch_split.cpp')
                if args.compact:source=ROOT/'smallhigh/speedup/compact.cpp'
                if args.fast:source=ROOT/'accelerated/check.cpp'
                flags=['-ffp-contract=off'] if args.fast else []
                subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',*flags,source,'-o',binary],check=True)
        if args.timing:
            args.timing.write_text('proof,cpu_s,wall_s,rows\n')
        completed=set()
        for p,c,elapsed,rows in schedule(jobs,binary,args):
            assert p in jobs and len(jobs[p])==rows and p not in completed
            completed.add(p)
            if progress is not None:
                progress.passed(p)
            if args.timing:
                with args.timing.open('a') as f:
                    print(p,'' if is_windows else '%.2f'%c,'%.3f'%elapsed,rows,sep=',',file=f)
            if args.verbose or args.replay:
                measurement='elapsed %.2f s'%elapsed if is_windows else 'CPU %.2f s'%c
                print('PASS',p,'rows',rows,measurement,flush=True)
        assert completed==set(jobs)
        if progress is not None:
            progress.complete()
            print('Finished',len(jobs),'checks now and',total_jobs-len(jobs),
                  'in earlier local sessions. Times cover this invocation only.',flush=True)
    used=[] if is_windows else ['CPU %.2f s'%(cpu()-start)]
    print('PASS',total_jobs,'shared certificates',*used,'wall %.2f s'%(time.monotonic()-wall))
    if args.after_standalone:
        print('Conditional on the full standalone replay. Reused',len(reused),'coverage checks.')
    if not args.replay:
        print('Arithmetic and receipt audit only. Use --replay to test pose coverage.')
    elif not args.whole:
        print('Uses prior T-403, T-422 and T-395 coverage where applicable. Add --whole to replay those too.')


if __name__ == '__main__':
    main()
