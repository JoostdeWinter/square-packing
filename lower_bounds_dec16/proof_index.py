"""Locate every verification job, its principal data and the timed uses of that job."""
from pathlib import Path
import csv,sys,json,io
from collections import defaultdict
root=Path(__file__).resolve().parent
if not __debug__:raise SystemExit('Enable assertions')
def rows(name):
    with (root/name).open(newline='') as f:return list(csv.DictReader(f))
old={r['n']:'ref/'+r['witness'] for r in rows('ref/catalog.csv') if r['best']=='1'}
def locations(proof):
    k,_,n=proof.partition('/')
    if k=='period':
        path,=[f'{d}/fields/{n}' for d in ('large','large_end','frontier/fam') if (root/d/'fields'/(n+'.txt')).is_file()]
        return 'large/PERIODIC.md',path+'.txt',path+'.json'
    if k in ('mid','micro','grid'):
        folder={'mid':'smallgrid','micro':'micro','grid':'smallhigh'}[k]
        base=folder+('/newgrids/' if k=='grid' else '/grids/')
        ticket=folder+('/newgrids/' if k=='grid' else '/receipts/')
        return dict(mid='smallgrid/SEARCH.md',micro='micro/FULLGRID.md',grid='smallhigh/METHOD.md')[k],base+n+'.txt',ticket+n+'.json'
    if k=='tiny':
        j='smallalt/deliver/proofs/'+n+'.json'
        return 'smallalt/deliver/METHOD.md','smallalt/deliver/witness/'+json.loads((root/j).read_text())['witness'],j
    if k=='tinystrip':return 'smallalt/deliver/METHOD.md',old[n],'smallalt/deliver/strips/'+n+'.json'
    if k=='strip':return 'smallhigh/METHOD.md',old[n],'smallhigh/receipts/'+n+'.json'
    if k=='projection':return 'single/PROJECTION.md','single/fields/'+n+'.txt','single/fields/'+n+'.log'
    if k=='chord':return 'diced/SLICES.md','diced/validated/'+n+'.txt','diced/validated/'+n+'.log'
    if k in ('half','polish','strict'):
        base='frontier/'+('periodic' if k=='half' else k)+'/'
        return base+'README.md',base+'endpoints.csv',base+'geometry.log'
    if k=='shifted':return 'analytical/shifted/README.md','analytical/shifted/'+n+'/','analytical/shifted/receipt.log'
    if k=='core':return 'audits/kminus.md','audits/kminus.csv','audit-logs/kminus.log'
    if k=='gold28':return 'gold/README.md','gold/rectangles.txt','gold/strip.json'
    if k in ('fractional','refit'):
        a='analytical/eighteen/'+k
        return a+'.md',a+'.csv',a+('_replay.txt' if k=='fractional' else '_sanitizer.txt')
    if k=='exact10':return 'analytical/ninetyfour/README.md','analytical/ninetyfour/','analytical/ninetyfour/receipt.log'
    if k=='exact11':return 'eleven/README.md','eleven/lines.txt','eleven/replay.txt'
    if k=='exact12-31':return 'analytical/eighteen/README.md','analytical/eighteen/','analytical/eighteen/replay.txt'
    raise ValueError(proof)
def main():
    timings={}
    targets={}
    for table,file in [('best','best'),('standalone','standalone'),('economy','fast')]:
        timings[table]={r['proof']:r['cpu_s'] for r in rows('timings/'+file+'.csv')}
        targets[table]=defaultdict(list)
        for r in rows(table+'.csv'):targets[table][r['proof']].append(r['n'])
        assert set(targets[table])<=set(timings[table])
    records=[]
    for p in sorted(set().union(*timings.values())):
        method,witness,receipt=locations(p)
        extra=''
        if p.split('/')[0] in ('mid','micro','grid'):
            j=json.loads((root/receipt).read_text())
            test='smallhigh/extra/'+(j.get('grid_sha256') or j['sha256'])+'.json'
            if (root/test).exists():extra=test
        for path in [method,witness,receipt,extra]:
            assert (root/path).exists(),(p,path)
        r=dict(proof=p,method=method,main_input=witness,record=receipt,available_extra_strip=extra)
        for t in timings:
            r[t+'_cpu_s']=timings[t].get(p,'')
            r[t+'_counts']=' '.join(targets[t][p])
        records.append(r)
    f=io.StringIO()
    w=csv.DictWriter(f,fieldnames=records[0].keys(),lineterminator='\n')
    w.writeheader();w.writerows(records)
    out=root/'proof-index.csv'
    if '--write' in sys.argv:out.write_bytes(f.getvalue().encode())
    assert len(records)==561 and out.read_bytes()==f.getvalue().encode()
    print('PASS',len(records),'proof identifiers, file paths and timing links')
if __name__=='__main__':main()
