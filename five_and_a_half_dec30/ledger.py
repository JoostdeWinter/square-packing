"""Reconstruct the numerical theorem and individual comparisons from input tables."""
import csv, io, math
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Q
from pathlib import Path
from compare import scores, comparison, decimal, endpoints, pending, rows
from proofcheck import ROOT, area_table, periodic_table, require, digest

# Unused area is measured in square units. Grid cases use the alternative in the proof.
GRID=Q(49,8)
GAPS=(442,485,530,577,578,626,627,677,678,730,731,785,786,787,
      842,843,844,901,902,903,962,963,964,965)

def files(kind):
    return sorted((ROOT/kind).glob('*.txt'))

def key(path):
    return path.relative_to(ROOT).as_posix()

def display(x):
    v=decimal(x)
    return v if Q(v)==x else str(x)

def checktable(file,items,build):
    f=io.StringIO()
    csv.writer(f,lineterminator='\n').writerows(items)
    data=f.getvalue().encode('utf-8')
    path=ROOT/file
    if build:
        path.write_bytes(data)
    else:
        require(path.read_bytes()==data,'Mismatch in '+file)

@dataclass(frozen=True)
class Claim:
    side: Q
    source: str
    n0: int
    shifts: int=0
    borders: int=0
    strict: bool=False
    def score(self):
        return self.side, self.strict, -self.borders, -self.shifts
    def relation(self):
        return '>' if self.strict else '>='
    def origin(self):
        return self.n0 + math.floor(self.side)**2 - (math.floor(self.side)+self.borders)**2

def offer(d,n,v):
    if n not in d or v.score()>d[n].score():
        d[n]=v

def derive(d,n0,L,path,j=0,strict=False):
    """Integer border and monotonicity. A row is indexed by floor(sqrt(n))."""
    h=math.floor(L)
    require(h*h<n0<=(h+1)**2,'Index outside the source row')
    for k in range(min(31,h),15,-1):
        m=n0-h*h
        z=k*k+m
        if z>=(k+1)**2:
            break
        claim=Claim(L-h+k,path,n0,j,h-k,strict)
        require(claim.origin()==z and z>=257,'Border transfer')
        offer(d,z,claim)

def close(d):
    for k in range(16,32):
        for n in range(k*k+2,(k+1)**2):
            if n-1 in d:
                offer(d,n,d[n-1])
    return d

def analyse(paths,prices):
    d={}
    for path in paths:
        name=key(path)
        if path.parent.name=='area':
            n,L,M,_=area_table(path,windows=False)
            require(path.name=='A-'+str(n)+'-'+display(L)+'.txt','Area label')
            prices.append([name,digest(path),display(L),str(M),'','',0,display(L),n,str(M),str(n-M)])
            if n==50:
                require(L==Q(149,20),'Incorrect side for n=50')
                offer(d,50,Claim(L,name,n,strict=True))
            else:
                derive(d,n,L,name,strict=True)
        else:
            L,C,S,P,T=periodic_table(path)
            h=math.floor(L)
            require(16<=h<=31 and h<L and S>=h and P>=1,'Repeat range or nonmonotone excess')
            if path.parent.name=='periodic':
                require(path.name=='W-'+display(L)+'-'+digest(path)[:6]+'.txt','Period label')
            else:
                require(Q(path.stem)==L,'Historical label')
            for j in range(32-h):
                cost=C+2*j*S+j*j*P
                n=math.floor(cost)+1
                if n>=(h+j+1)**2:
                    continue
                require(cost<n and cost>=n-1,'Threshold error')
                prices.append([name,digest(path),display(L),str(C),str(S),str(P),j,
                               display(L+j),n,str(cost),str(n-cost)])
                derive(d,n,L+j,name,j)
    return close(d)

def old_support(historical):
    # Explicit numerical premises only, with no rounded square roots.
    d=historical.copy()
    for tag,col in [('1344','lower_bound'),('1290','side'),('1494','endpoint')]:
        for n,x in endpoints(tag,col).items():
            if 441<n<1024 and math.isqrt(n)<x<math.isqrt(n)+1:
                derive(d,n,x,'#'+tag)
    return close(d)

def small_rows(n):
    k=math.isqrt(n)
    K=k+1
    d=K*K-n
    if k<=8:
        if k==8 and d<=6:
            return Q(K*K),'=',str(K),'s(75) = 9 / #1309'
        if d<=5:
            return (Q(K*K),'=',str(K),{6:'s(44) = 7',7:'s(59) = 8',8:'s(76) = 9'}[k])
        r=next(r for r in rows('1325') if int(r['n'])==n)
        x=Q(r['side'])
        require(r['relation'] in ('>','>=','='),'Prior relation')
        return x*x,r['relation'],display(x),'#1325'
    if k<=20:
        if d<=6:
            return Q(K*K),'=',str(K),'six deletions / #1290 and s(190)'
        return n+GRID,'>','sqrt('+str(n+GRID)+')','#1325 and #1344'
    if d<=8:
        return Q(K*K),'=',str(K),{22:'#1416',23:'#1405'}.get(K,'#1399')
    return None

def enough(z,n,w):
    return z is not None and z.side*z.side>n+w

def targets(n):
    if n==43:
        return Q("5.21")
    if n<49:
        return Q("5.25")
    return Q("5.5")

def evaluate(build=False):
    b=comparison()
    prices=[['file','sha256','base_side','C','S','P','inserted_periods','tested_side','first_n','total_cost','strict_mass_slack']]
    history=analyse(files('historical'),prices)
    support=old_support(history)
    new=analyse(files('area')+files('periodic'),prices)
    require(all(b[n][0]>=x.side for n,x in history.items()),'Old period beyond the baseline')
    checktable('prices.csv',prices,build)
    needed=set()
    used=set()
    basefiles=set()
    prior_counts=Counter()
    ledger=[['n','k','offset','in_website_range','target_waste','relation','lower_side','lower_side_squared','proof_input','first_n','periods','borders','extra_tiles_by_monotonicity']]
    costs=Counter()
    oldfail={v:[] for v in [Q(5),Q('5.25'),Q('5.5'),Q(6)]}
    unresolved=[]
    for n in range(37,1024):
        k=math.isqrt(n)
        if k*k==n:
            continue
        K=k+1
        w=targets(n)
        require(5<w<6,'Unstated scope')
        s=None if n==50 else small_rows(n)
        # Exact grid, small integer rows and the earlier 49/8 family.
        if s:
            sq,rel,text,src=s
            rest=['']*4
            lane='prior result'
        else:
            for d,miss in oldfail.items():
                if n>441 and b[n][0]**2<=n+d:
                    miss.append(n)
            if enough(history.get(n),n,w):
                z=history[n]
                basefiles.add(z.source)
                lane='old periodic'
            elif enough(support.get(n),n,w):
                z=support[n]
                prior_counts[z.source]+=1
                lane='other prior'
            elif enough(new.get(n),n,w):
                z=new[n]
                if z.side>b[n][0]:
                    needed.add(z.source)
                lane='new certificate'
                used.add(z.source)
            else:
                unresolved.append(n)
                continue
            sq=z.side*z.side
            text=display(z.side)
            rel=z.relation()
            src=z.source
            rest=[z.n0,z.shifts,z.borders,n-z.origin()]
            require(rest[-1]>=0 and z.origin()-k*k==z.n0-(k+z.borders)**2,'Origin')
        if not (sq==K*K and rel=='='):
            require(sq>n+w,'Too little certified waste at '+str(n))
        require(sq<=K*K,'Side exceeds the grid')
        costs[lane]+=1
        ledger.append([n,k,n-k*k,int(n<=1000),display(w),rel,text,str(sq),src,*rest])
    require(not unresolved,'Insufficient supporting rows '+str(unresolved))
    require(len(ledger)==963 and sum(r[3] for r in ledger[1:])==939,'Nonsquare count')
    require(len(oldfail[Q(5)])==19 and set(oldfail[Q(5)])==set(GAPS)-{578,627,678,731,843},'Five-unit gaps')
    require(len(oldfail[Q('5.25')])==23,'Quarter-unit gaps')
    from taper_check import replay
    basefiles.update(replay({r[0]:Q(r[6]) for r in ledger[1:] if r[8]=='#1494'}))
    checktable('family.csv',ledger,build)
    # Recompare to the actual submission, including the uniform bound in #1501.
    current=scores(with1501=True)
    changes=[]
    for n in sorted(new):
        if n>1000:continue
        z=new[n]
        if z.side<=current[n][0]:continue
        gap=z.side-current[n][0]
        changes.append([n,current[n][1],display(current[n][0]),z.relation(),display(z.side),
                        decimal(gap),z.source,z.n0,z.shifts,z.borders,n-z.origin()])
    checktable('improvements.csv',[['n','prior_source','prior_side','relation','test_side',
              'gain_over_prior','proof_input','first_n','periods','borders','extra_tiles']]+changes,build)
    checktable('family-files.csv',[['proof_input']]+[[v] for v in sorted(used)],build)
    report=[['n','side_in_1290','prior_to_1501','prior_source','after_1501','after_this_update']]
    original=endpoints('1290')
    before=len([n for n in pending() if b[n][0]==original[n]])
    require(before==17,'Unexpected pre-1501 count')
    for n in sorted(pending()):
        highest=max(current[n][0],new[n].side if n in new else 0)
        require(current[n][0]>original[n],'Row still pending at #1501')
        report.append([n,display(original[n]),display(b[n][0]),b[n][1],display(current[n][0]),display(highest)])
    checktable('pending.csv',report,build)
    prev={p:h for h,p in [s.split('  ') for s in (ROOT/'baseline/1501-manifest.txt').read_text().splitlines()]}
    oldpaths={k for k in used if prev.get(k)==digest(ROOT/k)}
    revisions=used-oldpaths
    directly_used=[r[0] for r in ledger[1:] if r[8] in revisions]
    using_old=[r[0] for r in ledger[1:] if r[8] in oldpaths]
    gaps=[n for n in oldfail[Q('5.5')] if current[n][0]**2<=n+Q('5.5')]
    if current[50][0]**2<=50+Q('5.5'):gaps=[50]+gaps
    require(set(gaps)<=set(directly_used) and {new[n].source for n in gaps}==revisions,'Mismatch in changed rows')
    require(all(new[n].side>current[n][0] for n in gaps),'Non-improvement on a missing row')
    checktable('update-files.csv',[['proof_input']]+[[k] for k in sorted(revisions)],build)
    checktable('update-counts.csv',[['n','side_before','source_before','relation_after','new_test_side',
               'squared_margin_above_n_plus_5.5','proof_input']]+[
               [n,display(current[n][0]),current[n][1],new[n].relation(),display(new[n].side),
                display(new[n].side**2-n-Q('5.5')),new[n].source] for n in gaps],build)
    # Cases beyond the published range of T-550. Deduce them from the inputs.
    extra=[['n','base_table','side','j','total_mass','mass_slack','squared_margin_above_n_plus_5.5']]
    by_n={r[0]:r for r in ledger[1:]}
    for count in range(1001,1016):
        r=by_n[count]
        name=r[8]
        require(name.startswith('historical/') and name in basefiles,'Extension input')
        L,C,S,P,T=periodic_table(ROOT/name)
        mass=C+30*S+225*P
        side=L+15
        require(r[5]=='>=' and side==Q(r[6]) and count==int(r[9]),'Extension endpoint')
        require(list(map(int,r[10:13]))==[15,0,0],'Unexpected transfer')
        delta=side**2-count-Q('5.5')
        require(count-1<=mass<count and delta>0,'Missing strict inequality')
        extra.append([count,name,display(side),15,str(mass),str(count-mass),display(delta)])
    checktable('above1000.csv',extra,build)
    print('FAMILY',len(ledger)-1,'nonsquares including 939 at n <= 1000.')
    print('5.5 theorem',sum(r[0]>=49 for r in ledger[1:]),'including',
          sum(49<=r[0]<=1000 for r in ledger[1:]),'through 1000.')
    print('Inputs',dict(costs),'periodic profiles from #1461',len(basefiles))
    print('Other prior results',dict(prior_counts))
    print('Tables',len(used),'including',len(oldpaths),'from #1501 and',len(revisions),'additional tables')
    print('Counts using previous tables',using_old)
    print('Counts needing new tables for 5.5',len(gaps),gaps)
    print('Historical comparison',len(changes),'higher endpoints through n=1000 after #1501')
    print('PENDING 457 original rows. Before #1501: 17 survivors. After #1501: 0 survivors.')
    print('PASS arithmetic and stated premises. The geometry is a separate step.')
    return revisions,used,basefiles,new,ledger

if __name__=='__main__':
    evaluate()
