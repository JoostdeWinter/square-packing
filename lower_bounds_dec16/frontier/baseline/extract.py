"""Recreate the compact source table from SquareMath pages and the #1246 archive.
Run this inside baseline/, on an unchanged checkout with local source files in ../.
"""
import csv, gzip, hashlib, io, json, re
from pathlib import Path
from decimal import Decimal as D, ROUND_FLOOR, getcontext
from math import isqrt
getcontext().prec=85
if not __debug__: raise SystemExit('Run with assertions enabled')
def read(p,expected):
    data=Path(p).read_bytes()
    assert hashlib.sha256(data).hexdigest()==expected,(p,'source changed')
    return data.decode()
html=read('../frontier','617245ac8f3fa82dda07c2c896e42059f186994ef15f1e7a2fcded4a48ce3693')
supplement=json.loads(read('../cases.json','1f0efd6980d58df8465ecac7d66b98384e5674b06b45b33fb0199de8dc4a2b2f'))['cases']
deWinter={int(r['n']):r['side'] for r in csv.DictReader(io.StringIO(read('../ref/results.csv','30d56cdf5500f65ef3e374b513c4d8f035042293700416070e554a9ff6228806')))}
assert len(deWinter)==220
rows={int(n):re.findall(' data-value="([^"]*)"', s) for n,s in re.findall('<tr id="n-(\\d+)"(.*?)</tr>',html)}
assert sorted(rows)==list(range(1,325))
with open('survey.csv','w',newline='') as fp:
    w=csv.writer(fp,lineterminator='\n')
    w.writerow(['n','survey_status','reported_lower_display','verified_lower_display','verified_upper_display','claim_only_upper_display','de_winter_1246'])
    for n,r in rows.items():
        assert int(r[0])==n and len(r)==8
        if n in deWinter:
            assert D(r[5])==D(r[6]) and D(r[5])>=D(deWinter[n])
            assert (D(r[5])==D(deWinter[n]))==(n not in {28,190})
        w.writerow([n,r[2],r[5],r[6],r[4],'',deWinter.get(n,'')])
    assert [r['n'] for r in supplement]==list(range(325,1025))
    for r in supplement:
        n=r['n']
        k=isqrt(n)
        L=(D(n-k)+D('0.25')).sqrt()+D('0.5') if r['status']=='open' else D(isqrt(n-1)+1)
        V=L.quantize(D('1e-10'),rounding=ROUND_FLOOR)
        U=V+D(r['gapVal'])
        if r['isGrid']: assert U==isqrt(n-1)+1
        else: assert str(U).startswith(r['verifiedUpper'].strip('…'))
        assert abs(D(r['verifiedLower'].strip('…'))-V)<D('1e-8')
        w.writerow([n,r['status'],r['lower'].strip('…'),r['verifiedLower'].strip('…'),format(U.normalize(),'f'),r['upper'].strip('…') if r['claimOnly'] else '',''])
