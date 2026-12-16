"""Batch the same 84 angular roots per edge. See BATCH.md."""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from functools import lru_cache
from math import ceil
from pathlib import Path
import subprocess
import tempfile
import geometry as geo
if not __debug__:
    raise SystemExit('Enable assertions.')
G,AQ=geo.G,geo.AQ
assert G==2**30 and AQ==10**7 and geo.M==2**48
assert (2*83+1+400)**2>=2*400**2 and 2*707107**2>10**12


def profile(j,depth):
    """Board-independent terms of geo.angle_tree and extension.domain."""
    assert 0<=j<84 and 1<=depth<=8
    bins=[(j,200,0)]
    records=[]
    for a,b,d in bins:
        first=len(bins)
        if d<depth:
            for r in (3*a-1,3*a,3*a+1):
                if r>=0 and (2*r-1+6*b)**2<2*(6*b)**2:
                    bins.append((r,3*b,d+1))
            assert first<len(bins)
        p,q=max(0,2*a-1),2*b
        low=G*(q*q+2*p*q-p*p),2*(q*q+p*p)
        p=2*a+1
        if (q+p)**2>=2*q*q:
            high=707107*G,10**6
        else:
            high=G*(q*q+2*p*q-p*p),2*(q*q+p*p)
        assert b*b+a*a<=10**13
        records.append((f'{b*b-a*a} {2*a*b} {b*b+a*a} {G//2} 0 ',*low,*high,
                        f' {(AQ+b-1)//b} {first} {len(bins)-first}\n'))
    return records


short=lru_cache(maxsize=256)(profile)
deep=lru_cache(maxsize=7)(profile)


def tree(edge,j,depth,frame,old,side):
    """Write exactly one strip or full-board tree in reference format."""
    assert edge in ('x','y','full')
    assert isinstance(frame,F) and isinstance(old,F) and isinstance(side,F)
    assert side>=old and (edge=='full' or side>old)
    a,b=(G*(frame-side)/2).as_integer_ratio()
    c,d=(G*(frame-old)/2).as_integer_ratio()
    mid=ceil(G*frame/2)
    terms=(short if depth<=6 else deep)(j,depth)
    parts=[str(len(terms))+'\n']
    for head,p,q,r,s,tail in terms:
        lo=(a*q+b*p)//(b*q)
        limit=mid if edge=='full' else min(mid,-((-c*s-d*r)//(d*s)))
        assert 0<=lo<=limit
        x=limit if edge=='x' else mid
        y=limit if edge=='y' else mid
        parts.append(f'{head}{lo} {lo} {x} {y}{tail}')
    return ''.join(parts)


def strips(exe,workers,frame,old,rows,roots,match,crop=False):
    """For roots [edge,j,u,depth,...] with each u in units of 1e-8."""
    assert workers>=1
    assert sorted((e,j) for e,j,*_ in roots)==[(e,j) for e in ('x','y') for j in range(84)]
    with tempfile.TemporaryDirectory() as tmp:
        folder=Path(tmp)
        grids={}
        if crop:
            for i,e in enumerate(('x','y')):
                grids[e]=folder/f'grid_{e}'
                geo.write_grid(grids[e],[(r,m) for r,m in rows if 2*r[i]<=3])
        else:
            grids['x']=grids['y']=folder/'grid'
            geo.write_grid(grids['x'],rows)

        def job(item):
            key,items=item
            edge=items[0][0]
            path=folder/f'roots_{key}'
            packed=Path(exe).name=="packed"
            with path.open('w') as out:
                print(len(items),file=out)
                for e,j,u,depth,*_ in items:
                    assert edge==e
                    side=old+F(u,10**8)
                    if packed:
                        assert side>old and e in ('x','y')
                        a,b=(G*(frame-side)/2).as_integer_ratio()
                        c,d=(G*(frame-old)/2).as_integer_ratio()
                        # For enormous rational offsets, round the lower
                        # shift down and the upper shift up in lattice units.
                        if max(b,d)>10**15 or max(abs(a),abs(c))>=2**63:
                            scale=10**11
                            a,b=a*scale//b,scale
                            c,d=-((-c*scale)//d),scale
                        assert max(abs(a),abs(c))<2**63
                        print(e,j,depth,a,b,c,d,ceil(G*frame/2),file=out)
                    else:
                        out.write(tree(edge,j,depth,frame,old,side))
            if packed:
                import os
                if os.environ.get('CHECK_STRIP_INPUT')=='1':
                    outdata=subprocess.check_output([exe,'--compact',grids[edge],path,'dump'],text=True)
                    assert outdata==''.join(tree(e,j,k,frame,old,old+F(u,10**8)) for e,j,u,k,*_ in items)
                    del outdata
            result=subprocess.run([exe,'--compact' if packed else '--batch',grids[edge],path,'strip'],text=True,
                                  capture_output=True,check=True)
            lines=result.stdout.splitlines()
            assert len(lines)==len(items)
            answers=[]
            for index,(line,record) in enumerate(zip(lines,items)):
                e,j,u,k,*saved=record
                name,ix,n,l,clips,level,t,changes=line.split()
                assert name=='PASS' and int(ix)==index
                report=[int(n),int(l),int(t)]
                assert report[0]>=report[1]>0 and report[2]>=geo.M
                if match:
                    assert report==saved,(record,report)
                answers.append((edge,j,k,*report))
            return answers

        groups=[]
        for edge in ('x','y'):
            data=[r for r in roots if r[0]==edge]
            parts=min(84,(workers+1)//2)
            groups.extend(data[k::parts] for k in range(parts))
        with ThreadPoolExecutor(workers) as pool:
            result=[r for group in pool.map(job,enumerate(groups)) for r in group]
        assert sorted((e,j) for e,j,*_ in result)==[(e,j) for e in ('x','y') for j in range(84)]
        return sorted(result)
