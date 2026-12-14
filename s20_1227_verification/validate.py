"""Require a bijection between required input keys and checked cases."""
from pathlib import Path
import collections, sys, hashlib, os
import gridcheck, cornercheck
from endpoints import parse
def identifiers():
    rows=Path('spec/v3/assignments.txt').read_text().splitlines()
    ix={}
    for i,line in enumerate(rows,1):
        key,label=line.rsplit(' ',1)
        pair,*seq=key.split()
        l,r=map(int,pair.split('_'))
        assert 0<l<2**22 and l.bit_count()==20
        assert 0<r<2**22 and r.bit_count()==20
        assert sorted(map(int,seq))==[k for k in range(22) if r&(1<<k)]
        assert key not in ix and label in ('0','1','2')
        ix[key]=i
    assert len(ix)==8400
    return ix
def priority():
    ix=identifiers()
    data=Path('expected403.txt').read_bytes()
    assert hashlib.sha256(data).hexdigest()=='2d3ec4834d4cebe5d871d22a0c00d873b7ad12a1596085b9194def6b78420b74'
    rows=data.decode().splitlines()
    assert len(set(rows))==len(rows)==403 and len(set(k.split()[0] for k in rows))==328
    return {ix[k] for k in rows}
def checks(folder,mode):
    need=priority()
    jobs=need if mode=='403' else set(range(1,8401))
    seen={};qq=set();counts=collections.Counter()
    for rec in (folder/'results.txt').read_text().splitlines():
        num,status,ne,np,ng,nq,seconds,extra=rec.split()
        i=int(num)
        assert i in jobs and i not in seen and status=='OK' and int(extra)==0
        e,p,g,q=map(int,(ne,np,ng,nq))
        assert min(e,p,g,q)>=0 and q<=1
        name=folder/'out'/f'{i}.box'
        if name.exists():
            tags=[tag for tag,n,t in parse(name)]
            assert p==tags.count('P') and q==tags.count('Q')
        else:
            assert p==q==0
        assert e+p+q>0
        if q:qq.add(i)
        seen[i]=(e,p,g,q)
        counts['mixed' if (p and e) else 'special' if q else 'path' if p else 'empty']+=1
    assert set(seen)==jobs and qq=={1608,2079,3353,6420,6431}
    print('Totals for',len(jobs),'assignments',dict(counts))
    for sample in sorted({len(need),len(jobs)}):
        group=need if sample==len(need) else jobs
        print('Rows',sample,'empty leaves, path leaves, gap children, special leaves',tuple(map(sum,zip(*(seen[i] for i in group)))))
    root=Path.cwd()
    os.chdir(folder)
    try:
        H=hashlib.sha256()
        for row in [1608,2079,3353,6420]:gridcheck.check(row,H)
        print('Row SHA-256',H.hexdigest())
        assert H.hexdigest()=='0877c690033850e8f25dfd6d1f6015f777b64575cdfc368809ae84d59cc50037'
        cornercheck.checks()
    finally:os.chdir(root)
    print('PASS all requested assignments and analytical leaves')
if __name__=='__main__':
    assert __debug__
    assert sys.argv[2] in ('403','all')
    checks(Path(sys.argv[1]),sys.argv[2])
