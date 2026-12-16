"""Write center/angle coordinates for local scoring. Scaling centers by
1+eta leaves tiny positive gaps that protect the decimal angles.
"""
import csv, sys
from pathlib import Path
from decimal import Decimal as D, localcontext
import mpmath as mp
def export(certs, path, decimals=75, eta='1e-57'):
    with localcontext() as ctx, mp.workdps(110), open(path,'w',encoding='utf-8',newline='') as out:
        ctx.prec=108
        def number(s):
            a,sep,b=s.partition('/')
            return D(a)/D(b or '1')
        writer=csv.writer(out,lineterminator='\n')
        writer.writerow(['id','n','square_id','x','y','angle'])
        for cert in certs:
            header,*rows=Path(cert).read_text().strip().splitlines()
            n=int(header.split()[0])
            assert len(rows)==n
            for i,row in enumerate(rows):
                x,y,t=map(number,row.split())
                angle=D(mp.nstr(2*mp.atan(mp.mpf(str(t))),100))
                scale=1+D("2.1e-15" if n==127 and decimals==15 else eta)
                origin=D(6) if n==127 and decimals==15 else D(0)
                v=((x-origin)*scale,(y-origin)*scale,angle)
                writer.writerow([n*(n-1)//2+i,n,i]+[format(vv,f'.{decimals}f') for vv in v])
if __name__=='__main__':
    certs=sys.argv[1:]
    export(certs,'exact-decimals.csv')
    export(certs,'float-safe.csv',15,'1.7e-14')
