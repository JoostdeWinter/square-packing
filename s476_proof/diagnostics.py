"""Checks of the parser and the finite-area bound. These are diagnostics only."""
from fractions import Fraction as F
from pathlib import Path
import math, random, subprocess, sys

def need(ok,message):
    if not ok: raise ValueError(message)

def root_box(index):
    # Independent decoding of block, subcell and tilt.
    pos,angle=divmod(index,27)
    block,subcell=divmod(pos,144)
    a,b=divmod(block,11)
    i,j=divmod(subcell,12)
    x,y=12*a+i,12*b+j
    end=math.isqrt(2<<100)+1-(1<<50)
    return (x<<48,(x+1)<<48,y<<48,(y+1)<<48,angle<<44,min(end,(angle+1)<<44))

def leaf(index,line):
    pending=[root_box(index)]
    for op in line:
        b=pending.pop()
        if op in 'TP': return op,b
        if op=='Q':continue
        axis='xyu'.index(op)
        q=2*axis
        m=(b[q]+b[q+1])//2
        pending.append(b[:q]+(m,)+b[q+1:])
        pending.append(b[:q+1]+(m,)+b[q+2:])
    return None

def upright(table,x,y):
    # The original clipping routine assumes positive tilt. For tilt zero
    # sum cell overlaps and all closed chords on integer lines directly.
    k,a,lines,_=table
    def spans(z):
        parts=[]
        for i in range(math.floor(z*12),math.ceil((z+1)*12)):
            w=min(F(i+1,12),z+1)-max(F(i,12),z)
            parts.append((min(i,k*12-1-i),w))
        return parts
    xs,ys=spans(x),spans(y)
    m=sum(a[i][j]*dx*dy for i,dx in xs for j,dy in ys)
    for z,other in [(x,ys),(y,xs)]:
        for i in range(math.ceil(z),math.floor(z+1)+1):
            m+=sum(lines[min(i,k-i)][j]*d for j,d in other)
    return m/(1<<32)-1

def test(tmp,exe,guide,cert,root):
    sys.path.insert(0,str(root/'original'))
    from rational import at,read_certificate
    genuine=read_certificate(cert)
    def invoke(what,data='',file=cert,reject=None):
        proc=subprocess.run([exe,file,what],input=data,text=True,cwd=tmp,
                            stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        output=proc.stdout
        if reject is not None:
            need(proc.returncode==1 and ('REJECTED: '+reject) in output,
                 'unexpected result: '+output[:300])
            print('Correctly rejected:',reject)
        else:
            need(proc.returncode==0,output)
        return output

    with guide.open(encoding='ascii') as g:
        first=g.readline().strip()
    need('accepted first tree' in invoke('tree',first),'control tree')
    for data,reason in [('Q','false symmetry exclusion'),('T','uncertified leaf'),
                        ('?','unknown guide token'),('x'*60,'split too deep'),
                        (first[:-1],'incomplete tree'),(first+'P','trailing tokens')]:
        invoke('tree',data,reject=reason)
    for count,reason in [(470447,'missing or empty tree'),(470449,'extra data after last tree')]:
        (tmp/'bad.txt').write_bytes(b'xTT\n'*count)
        invoke('file',reject=reason)
    changed=tmp/'weak.txt'
    rows=cert.read_text(encoding='ascii').splitlines()
    def weaken(i,j):
        a=rows.copy()
        p=a[i].split()
        p[j]='0'
        a[i]=' '.join(p)
        changed.write_text('\n'.join(a)+'\n',encoding='ascii')
    weaken(1,1)
    invoke('tree',first,changed,'diagonal symmetry')
    # Removing a segment from the first line preserves all required
    # symmetries and lowers the mass. Only geometry can detect the failure.
    weaken(133,7)
    bad=read_certificate(changed)
    unit=144*(1<<32)
    need(475*unit<=bad[3]<genuine[3]<476*unit,'weakened mass or symmetry')
    near=('0.00000001','0.00000001','0.00000001')
    need(at(bad,near)<0<at(genuine,near),'rational check of altered line')
    invoke('tree',first,changed,'uncertified leaf')
    print('Independent rational clipping also rejects the weaker line.')
    # Recover boxes without using the C subdivision code. Sample every
    # angle band and add some nearly upright and other difficult roots.
    rnd=random.Random(476)
    ids={int(i*27+j) for j in range(27) for i in [rnd.randrange(14000),rnd.randrange(14000)]}
    ids.update({((x//12*11+y//12)*144+x%12*12+y%12)*27+u
                for x,y,u in [(0,0,0),(61,11,0),(68,9,10),(60,11,0),(71,119,1)]})
    cases=[]
    with guide.open(encoding='ascii') as g:
        for i,s in enumerate(g):
            if i in ids:
                pair=leaf(i,s.strip())
                if pair:cases.append(pair)
    need(len(cases)>=45 and {a for a,_ in cases}=={'T','P'},'insufficient coverage')
    data=''.join(op+' '+' '.join(str(v) for v in b)+'\n' for op,b in cases)
    scores=[int(row.split()[1]) for row in invoke('check',data).splitlines() if row.startswith('margin ')]
    need(len(scores)==len(cases) and min(scores)>0,'sample acceptance')
    tests=0
    for (op,b),score in zip(cases,scores):
        for weights in [(1,1,1),(3,3,3),(2,2,2),(1,3,3),(3,1,1)]:
            p=[F(b[2*k]*(4-t)+b[2*k+1]*t,4*(12<<48 if k<2 else 1<<50)) for k,t in enumerate(weights)]
            need(at(genuine,p)>=F(score,144<<44),'lower estimate too high: '+str(p))
            tests+=1
    print(f'PASS. Ten rejection tests and {tests} exact rational comparisons on {len(cases)} leaves.')
    # Two least-slack boxes per column, one per applicable rule.
    # Bounds are recomputed by the probe before comparing with clipping.
    strict=[]
    for row in (root/'evidence/tight.txt').read_text(encoding='ascii').splitlines()[1:]:
        op,idx,lb,*coords=row.split()
        b=tuple(map(int,coords))
        rb=root_box(int(idx))
        need(all(rb[i]<=b[i]<b[i+1]<=rb[i+1] for i in (0,2,4)),'wrong parent')
        strict.append((op,int(idx),int(lb),b))
    need(len(strict)==22 and min(item[2] for item in strict)==7899,'missing margins')
    need({(idx//42768,op) for op,idx,lb,b in strict}=={(j,k) for k in ('T','P') for j in range(11)},'wrong columns')
    data=''.join(op+' '+' '.join(str(v) for v in b)+'\n' for op,idx,lb,b in strict)
    fresh=[int(row.split()[1]) for row in invoke('check',data).splitlines() if row.startswith('margin ')]
    need(fresh==[lb for op,idx,lb,b in strict],'minimum changed')
    count=0
    for op,idx,lb,b in strict:
        for j in range(9):
            ts=[F(1,2) if j==8 else F((j>>k)&1) for k in range(3)]
            p=[F(b[2*k]+t*(b[2*k+1]-b[2*k]),12<<48 if k<2 else 1<<50) for k,t in enumerate(ts)]
            need(min(p[:2])>0 and p[2]>=0 and p[2]*(2+p[2])<1,'invalid rational sample')
            value=at(genuine,p) if p[2] else upright(genuine,p[0],p[1])
            need(value>=F(lb,144<<44),'incorrect tight estimate: '+str(p))
            count+=1
    print(f'PASS. {count} further exact comparisons at all corners and centres of the 22 tightest test boxes.')
    print('These diagnostics do not run the full replay.')
