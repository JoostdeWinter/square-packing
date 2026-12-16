"""Recompute the comparison table with certified outward rounding at open counts.
Python 3.10+ standard library. See README.md for data sources and scope.
"""
import csv, gzip, hashlib, io, json
from pathlib import Path
from math import isqrt
from fractions import Fraction as Q
from collections import Counter
if not __debug__: raise SystemExit('Run with assertions enabled')
base=Path(__file__).resolve().parent
def read(name,expected):
    data=(base/name).read_bytes()
    assert hashlib.sha256(data).hexdigest()==expected,(name,'source changed')
    return data
survey=list(csv.DictReader(io.StringIO(read('survey.csv','5704e29c28915085ab6056b983979a907bd88d423ccf16b182350d74efa70961').decode())))
iv=json.loads(gzip.decompress(read('intervals.json.gz','f16a8dd646955bc1f0bab5db4acb0fa7d5084736495d743205f767d7e5c1722a')))['intervals']
cells=[(Q(r['d0']), Q(r['d1']), Q(r['certified_line']['alpha']), Q(r['certified_line']['beta'])) for r in iv]
assert len(cells)==34 and cells[0][0]==0 and cells[-1][1]==1 and all(c[1]==d[0] for c,d in zip(cells,cells[1:]))
P=10**30
def ceil(x):
    return -((-x.numerator)//x.denominator)
def decimal(x):
    d=x*P
    assert d.denominator==1
    a,b=divmod(d.numerator,P)
    return (str(a)+'.'+str(b).rjust(30,'0')).rstrip('0').rstrip('.')
def root_ceil(offset,r):
    """Compute ceil(P*(offset + sqrt(r)))/P with integer square root."""
    assert r>=0
    candidate=Q((offset*P).__floor__()+isqrt((r*P*P).__floor__()),P)
    while candidate < offset or (candidate-offset)**2 < r: candidate+=Q(1,P)
    prev=candidate-Q(1,P)
    assert prev < offset or (prev-offset)**2 < r
    return candidate
def hosono(n):
    k=isqrt(n)
    out=Q(k)
    for d0,d1,a,b in cells:
        r=n+4*(a*a+b-a*k)
        if r<0 or (k+d0>=2*a and (k+d0-2*a)**2>=r):continue
        right=min(root_ceil(2*a,r),Q(ceil((k+d1)*P),P))
        out=max(out,right)
    return out
# Additional upper-bound reports, for sanity checking only.
recent={
 497:('22.780287243615',1269),592:('24.796759942813',1269),636:('25.727422603429',1270),
 328:('18.599535464706',1271),335:('18.794815920090',1271),374:('19.825475474573',1271),
 379:('19.929312281196',1271),423:('20.993713390956',1271),737:('27.638828568400',1271),
 908:('30.605884508462',1271),971:('31.636789314450',1271)}
def row(r):
    n=int(r['n'])
    U=Q(r['verified_upper_display'])
    A=Q(r['reported_lower_display'])
    upper,us=U,'Survey'
    if r['claim_only_upper_display']: upper,us=Q(r['claim_only_upper_display']),'Survey-claim'
    if n in recent: upper,us=Q(recent[n][0]),'#'+str(recent[n][1])
    assert upper<=U
    k=isqrt(n)
    if r['survey_status']=='proved':
        L=U
        src='Survey-closed'
        st='closed'
        if n==190:src='T-421'
    elif n<325:
        if n in (165,191,192):
            assert U==A==isqrt(n)+1
            L,src,st=U,'T-421-transfer','closed'
        elif n==28: L,src,st=Q('5.74608'),'T-422','open'
        elif r['de_winter_1246']:L,src,st=Q(r['de_winter_1246']),'T-403','open'
        else:
            assert abs(A-U)<Q(1,10**11)
            L,src,st=U,'Survey-reported-exact','reported-closed'
        assert st!='open' or (L==A==Q(r['verified_lower_display']))
    elif (k+1)**2-n<=5:
        assert (k+1)**2-n in (4,5) and A==U==k+1
        L,src,st=U,'T-081' if (k+1)**2-n==4 else 'T-298','reported-closed'
    else:
        L=hosono(n)
        assert abs(L-A)<=Q(1,10**8)
        assert L>root_ceil(Q(1,2),Q(n-k)+Q(1,4))
        src,st='T-180','open'
        if n>=k*k+k-5:
            kar=Q(2*k+1,2)+Q(1,84*k+42)
            if kar>L: L,src=Q(ceil(kar*P),P),'T-395'
    assert L<=upper and (L<upper)==(st=='open')
    return dict(n=n,lower=decimal(L) if st=='open' else r['verified_upper_display'],
                source=src,upper=str(recent[n][0]) if n in recent else r['claim_only_upper_display'] or r['verified_upper_display'],
                status=st,upper_source=us,verified_upper=r['verified_upper_display'])
def build():
    rows={int(r['n']):row(r) for r in survey}
    assert sorted(rows)==list(range(1,1025))
    # Prefix maxima over source counts cover arbitrary deletion.
    prefix=[Q(0)]
    for r in rows.values():prefix.append(max(prefix[-1],Q(r['lower'])))
    for n,r in rows.items():
        if r['status']!='open':continue
        j=isqrt(n)
        for k in range(j,33):
            t=k-j
            available=min(n+k*k-j*j,1024)
            assert prefix[available]-t<=Q(r['lower']),(n,k,available)
    table=[rows[n] for n in range(1,1001)]
    for bound in (range(1,325),range(325,1001)):
        print(bound,Counter(rows[n]['source'] for n in bound))
    assert Counter(r['source'] for r in table if r['status']=='open')=={'T-403':218,'T-422':1,'T-395':56,'T-180':542}
    return table
if __name__=='__main__':
    data=build()
    out=io.StringIO()
    w=csv.DictWriter(out,fieldnames=data[0].keys(),lineterminator='\n')
    w.writeheader()
    w.writerows(data)
    filename=base/'baseline.csv'
    if filename.exists():
        assert out.getvalue()==filename.read_text()
        print('PASS matching baseline.csv')
    else:
        filename.write_bytes(out.getvalue().encode())
        print('Created baseline.csv')
