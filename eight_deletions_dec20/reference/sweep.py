# Adapted from P. Vachharajani's r63_astra/sweep.py (Apache 2.0).
# December 20 changes: gather translated weights once, use the lower
# envelope filter and evaluate the residual on sparse sites by grouping
# identical polynomials instead of rescanning every rank separately.
import argparse
from collections import Counter, defaultdict
import ctypes
from functools import lru_cache
import hashlib
import json
import multiprocessing
from time import monotonic

import numpy as np
from geometry import AREA, C, D, HERE, S, SUPPORT, add, minus, product, sign, times, topology
from price import INC, INC_PIN, bern, form, literal

PD, QD = 2**20, 2**26


def prepare():
    global unit,positions,west,south,fields,rounded,ceiling,digits,kinds,call
    unit,rate=literal(INC)
    positions=[(east,north) for east in range(5,115) for north in range(5,115) if min(east,north)<106]
    west,south=np.array(positions,dtype=np.int32).T
    kinds={(kind,dy,dx):index for index,(kind,dy,dx) in enumerate((kind,dy,dx) for kind in ('a','h','v') for dy in range(-7,9) for dx in range(-7,9))}
    # All needed indices lie in [-2,122]. Precompute once per orientation.
    tilemap={k:np.array([[rate(k,y,x) for x in range(-2,123)] for y in range(-2,123)],dtype=np.int64) for k in ('a','h','v')}
    fields=np.stack([tilemap[k][south+dy+2,west+dx+2] for k,dy,dx in kinds])
    assert int(fields.min())>=0
    rates,inverse=np.unique(fields,return_inverse=True)
    table=[int(value)*QD//unit for value in rates]
    ceiling=max(table)
    assert ceiling<2**24 and fields.shape==(768,12019)
    rounded=np.ascontiguousarray(np.array(table,dtype=np.int32)[inverse].reshape(fields.shape))
    digits=bern(AREA)
    assert min(digits)>0
    call=ctypes.CDLL(str(HERE/'lower.so')).lower
    call.restype=None
    call.argtypes=[ctypes.c_int]*3+[ctypes.c_void_p]*3+[ctypes.c_int64,ctypes.c_void_p]
    topology()


def fitted(ids):
    nodes=topology()[0]
    def gap(index,axis,origin): return minus(add(nodes[index][axis],times(origin,D)),times(5,product(SUPPORT,add(C,S))))
    cuts=[]
    for axis in (0,1):
        assert all(sign(gap(index,axis,6))>0 for index in ids)
        signs=[sign(gap(index,axis,5)) for index in ids]
        assert min(signs)>=0 or max(signs)<=0
        cuts.append(6 if min(signs)<0 else 5)
    return (west>=cuts[0]) & (south>=cuts[1])


@lru_cache(18000)
def directed(row, copies):
    return tuple((PD*coefficient)//(copies*debit) for coefficient,debit in zip(bern(row),digits,strict=True))


def check(code):
    ids,terms=form(code)
    ordered=sorted(terms)
    indices=np.array([kinds[key] for key in ordered],dtype=np.int32)
    byterm=[directed(terms[key],len(ids)) for key in ordered]
    assert all(abs(value)<2**26 for row in byterm for value in row)
    matrix=np.ascontiguousarray(np.array(byterm,dtype=np.int32).T)
    assert max(int(value) for value in np.abs(matrix.astype(np.int64)).sum(axis=1))*(ceiling+1)+PD*QD<2**62
    count=len(positions)
    uncertain=np.empty((25,count),dtype=np.uint8)
    call(count,len(ordered),25,rounded.ctypes.data,indices.ctypes.data,matrix.ctypes.data,PD*QD,uncertain.ctypes.data)
    fits=fitted(ids)
    suspects=uncertain & fits
    ranks,sites=np.nonzero(suspects)
    exact_count=len(ranks)
    if exact_count:
        # Entry q at site i is evaluated with its original exact weight.
        # The polynomials and the weights here are Python integers.
        grouped=defaultdict(list)
        for key,idx in zip(ordered,indices):grouped[terms[key]].append(idx)
        active,cols=np.unique(sites,return_inverse=True)
        sums=[]; coeffs=[]
        for poly,indices0 in grouped.items():
            vals=fields[np.array(indices0)[:,None],active]
            safe=int(vals.max())*len(indices0)<2**63
            sums.append(vals.sum(axis=0,dtype=np.int64 if safe else object))
            coeffs.append(bern(poly))
        sums=np.array(sums,dtype=object)
        mul=np.array(coeffs,dtype=object).T
        for rank in np.unique(ranks):
            pos=cols[ranks==rank]
            residual=mul[rank] @ sums[:,pos]
            assert min(residual)>=len(ids)*unit*digits[rank],(code,int(rank))
    return [code,int(fits.sum()),exact_count,len(ordered)]


def chunk(bounds):
    start,end=bounds
    results=[]; begin=monotonic()
    for code in range(start,end):
        results.append(check(code))
        if len(results)%2000==0:
            print('sweep',start,code+1,'/',end,round(monotonic()-begin,1),'s',flush=True)
    raw=(json.dumps(dict(board=INC_PIN,range=[start,end],counts=results),separators=(',',':'))+'\n').encode()
    path=HERE/f'sweep_{start}_{end}.json'
    path.write_bytes(raw)
    print('PASS range',start,end,'controls',len(results),'fitted',sum(row[1] for row in results),'exact restored',sum(row[2] for row in results),'sha256',hashlib.sha256(raw).hexdigest(),flush=True)


if __name__=='__main__':
    import sys
    assert __debug__ and sys.dont_write_bytecode
    workers=int(sys.argv[1])
    prepare()
    # Seven fixed ranges reproduce the published digest regardless of jobs.
    jobs=[(i*807,(i+1)*807) for i in [3,5,4,6,2,1,0]]
    with multiprocessing.get_context('fork').Pool(min(workers,7)) as pool:
        pool.map(chunk,jobs,chunksize=1)
