"""Small review driver. Run without options for the short checks.
Use --full to execute the unmodified integer all-positions test.
"""
from pathlib import Path
import argparse,hashlib,sys,os,re,subprocess,tempfile,json,time
sys.dont_write_bytecode=True
from limit import read_certificate,U,limits
from rational import audit
root=Path(__file__).parent.resolve()
cert=root/'certificates/cover_k22.txt'
orig=root/'certificates/verify_exact.c'
second=root/'certificates/verify_finite_b.c'
def need(b,reason):
    if not b:raise ValueError(reason)
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def rows(log):
    return [tuple(map(int,m)) for m in re.findall(r'column\s+(\d+) done: bounds (\d+), accepted boxes (\d+), special (\d+), open (\d+),',log)]
def low(log):return int(re.search(r'smallest accepted bound: (\d+) ticks',log).group(1))
def quick():
    for line in (root/'SHA256SUMS').read_text(encoding='ascii').splitlines():
        h,q=line.split('  ',1)
        p=(root/q).resolve()
        need(p.is_relative_to(root) and sha(p)==h,q)
    need(sha(cert)=='55854bd30375177610b2dcba338ffd6f64c43f125777fafbb15df06a0dc578ed','witness digest')
    need(sha(orig)=='b6b4fd2e05813b34abff773b9c907656f91541847c5e6ef86c1dc896221a6efc','checker digest')
    need(sha(second)=='b476897d31879dfc99243da28461c0ba05b0f39641e6f98faf1c139f14afea91','secondary digest')
    k,a,l,m=read_certificate(cert)
    need(k==22 and m==294387744499304 and m<476*U,'mass')
    print(f'Mass {m}/{U} = {m/U:.12f}, slack {(476*U-m)/U:.12f}.')
    vals=list(limits(cert))
    need(len(vals)==16256 and min(vals)[0]==15847296,'limit check')
    print('16,256 limiting checks passed.')
    audit(22,cert)
    folder=root/'evidence/b22'
    order=json.loads((folder/'index.json').read_bytes())
    need(order==[f'b22_{i}' for i in range(11)],'column order')
    counts=[0]*4;mins=[];cpu=0;allrows=[]
    for i,name in enumerate(order):
        meta=json.loads((folder/(name+'.json')).read_bytes())
        text=(folder/(name+'.out')).read_text(encoding='ascii')
        need(meta['command'][2:]==[str(i)]*2 and meta['code']==0 and meta['sha256']==sha(cert),'receipt')
        need(f'PARTIAL RUN: columns {i} to {i} accepted, no claim' in text,'incomplete partial')
        need('K^2 - total mass = 4954296162712 / 618475290624' in text and 'so c = 8' in text,'mass output')
        r=rows(text)
        need(len(r)==1 and r[0][0]==i and r[0][-1]==0,'coverage')
        counts=[x+y for x,y in zip(counts,r[0][1:])]
        allrows.append((i,*counts))
        cpu+=meta['cpu'];mins.append(low(text))
    need(counts==[538222840,237279648,197880,0] and min(mins)==482,'integer totals')
    print(f'11 saved columns agree, {counts[0]:,} bounds, zero open, {cpu:.3f} CPU s.')
    if (root/'evidence/exact22.json').exists():
        m=json.loads((root/'evidence/exact22.json').read_bytes())
        o=(root/'evidence/exact22.out').read_text()
        need(m['code']==0 and m['source_sha256']==sha(orig) and m['sha256']==sha(cert),'repeat digests')
        need(rows(o)==allrows and low(o)==482 and 'PROVED: s(22^2-8) = s(476) = 22' in o,'repeat outcome')
        print('All cumulative counts match the saved single invocation.')
    need(sha(root/'lean/certificates/cover_k22.txt')==sha(cert),'Lean table differs')
    if (root/'evidence/second22.json').exists():
        m=json.loads((root/'evidence/second22.json').read_bytes())
        o=(root/'evidence/second22.out').read_text()
        need(m['code']==0 and m['source_sha256']==sha(second) and m['sha256']==sha(cert),'diagnostic digests')
        need('ACCEPTED: s(22^2-8) = s(476) = 22' in o and o.count('open 0,')==11,'diagnostic outcome')
        print('Additional diagnostic accepted the certificate.')
    ldir=root/'evidence/lean'
    merged=ldir/'assembled22.log'
    if merged.exists():
        from native_report import native_report
        for i in range(12):
            for j in range(0,12,2):
                key=f'SqCover.Block22.B{i:02d}_{j:02d}'
                info=json.loads((ldir/(key+'.json')).read_bytes())
                need(info['key']==key and info['status']==0,'module result')
                need('Build completed successfully' in (ldir/(key+'.log')).read_text(encoding='utf-8'),'module log')
        native_report(merged.read_text(encoding='utf-8'),22)
    return allrows
def repeat(workers,cross,ref):
    need(workers>0,'positive worker count')
    opts=[] if cross else ['-fsanitize=signed-integer-overflow,shift','-fsanitize-undefined-trap-on-error']
    src=second if cross else orig
    env=dict(os.environ,OMP_NUM_THREADS=str(workers),OMP_WAIT_POLICY='PASSIVE')
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/('checker.exe' if os.name=='nt' else 'checker')
        subprocess.run(['gcc','-O3','-march=native','-fopenmp',*opts,str(src),'-o',str(exe),*(['-lm'] if cross else [])],cwd=d,check=True)
        cmd=[str(exe),str(cert)]
        print('Running',src.name,'on',workers,'workers',flush=True)
        log=''
        with subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,env=env) as proc:
            for t in proc.stdout:
                print(t,end='',flush=True);log+=t
            need(proc.wait()==0,'checker rejected the table')
        if cross:
            need('ACCEPTED: s(22^2-8) = s(476) = 22' in log,'unexpected diagnostic output')
        else:
            need('PROVED: s(22^2-8) = s(476) = 22' in log and rows(log)==ref and low(log)==482,'fresh replay differs')
            print('PASS. Fresh integer replay matches all counters.')
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    group=a.add_mutually_exclusive_group()
    group.add_argument('--full',action='store_true')
    group.add_argument('--cross',action='store_true')
    a.add_argument('--workers',type=int,default=1)
    args=a.parse_args();start=time.process_time();ref=quick()
    print('Quick checks passed in %.3f CPU s. The all-positions search requires --full.'%(time.process_time()-start))
    if args.full or args.cross:repeat(args.workers,args.cross,ref)
