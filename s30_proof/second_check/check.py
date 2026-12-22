#!/usr/bin/env python3
"""Second check of the group-width result: enumerate the cases and exclude each with two separate programs."""
import argparse, itertools, os, subprocess, sys, tempfile, time
from pathlib import Path
HERE = Path(__file__).resolve().parent
class Pattern:
    def __init__(s,vac):
        s.vac=vac; col={x:y for y,x in enumerate(vac)}
        s.cells=[(x,y) for y in range(6) for x in range(6) if vac[y]!=x]
        s.dir={(x,y):((1 if x<vac[y] else -1),(1 if y<col[x] else -1)) for x,y in s.cells}
        s.opp=[]                                   # diagonal neighbours moving towards each other on both axes
        for (x,y) in s.cells:
            for dy in(1,-1):
                o=(x+1,y+dy)
                if o in s.dir and s.dir[x,y]==(1,dy) and s.dir[o]==(-1,-dy): s.opp.append(((x,y),o))
    def wallrun(s,c,a):                            # tiles from the wall up to c, c last
        r=[c];p=list(c)
        while 0<p[a]<5 or (p[a]==0 and s.dir[c][a]<0) or (p[a]==5 and s.dir[c][a]>0):
            p[a]-=s.dir[c][a]; r.append(tuple(p))
        return r[::-1]
    def chain(s,c,o,a):
        # both halves, read from their wall to the join; transverse axis points to the other half
        sigma=(1 if a==0 else -1)*((o[1-a]-c[1-a])*(o[a]-c[a]))
        halves=[]
        for me,ot in((c,o),(o,c)):
            tr=ot[1-a]-me[1-a]; run=s.wallrun(me,a)
            halves.append([(t,s.dir[t][1-a]==tr) for t in run])   # True = favourable
        assert sum(map(len,halves))==6
        return a,sigma,halves
def deduce(pat,chosen):
    rec=set();sl={}
    chains=[pat.chain(c,o,a) for (c,o),a in chosen]
    while True:
        before=(len(rec),len(sl))
        for a,sig,halves in chains:
            opts=[]
            for run in halves:
                for i,(t,fav) in enumerate(run):
                    if not fav and (t,1-a) not in rec and all(sl.get(u,sig)==sig for u,_ in run[i+1:]): opts.append(run[i+1:])
            if not opts: return None
            sure=set(opts[0]).intersection(*map(set,opts[1:])) if len(opts)>1 else set(opts[0])
            for u,fav in sure:
                sl[u]=sig
                if fav: rec.add((u,a))
        if before==(len(rec),len(sl)): return rec,sl

def line(v, ch, pat, d):
    num = lambda c: c[0] + 6*c[1]
    rec, sl = d
    out = [''.join(map(str, v)), len(ch)]
    for (c, o), a in zip(pat.opp, ch): out += [num(c), num(o), a]
    out.append(len(rec))
    for t, a in sorted(rec): out += [num(t), a]
    out.append(len(sl))
    for t, s in sorted(sl.items()): out += [num(t), s]
    return ' '.join(map(str, out))

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--jobs', type=int, default=os.cpu_count() or 1)
    jobs = ap.parse_args().jobs
    t0 = time.time(); total = 0; left = []; patterns = set()
    for v in itertools.permutations(range(6)):
        pat = Pattern(v)
        for ch in itertools.product((0, 1), repeat=len(pat.opp)):
            total += 1
            d = deduce(pat, list(zip(pat.opp, ch)))
            if d is not None: left.append(line(v, ch, pat, d)); patterns.add(v)
    print(f'{total} axis choices, {len(left)} left over {len(patterns)} vacancy patterns', flush=True)
    ok = (total, len(left), len(patterns)) == (40384, 9056, 202)
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        for name in ('small_tilt', 'groups', 'pairs', 'rows'):
            subprocess.run(['g++', '-O3', '-march=native', '-std=c++17', '-w', str(HERE/(name+'.cc')), '-o', str(tmp/name)], check=True)
        cases = tmp/'cases.txt'; cases.write_text('\n'.join(left) + '\n')
        for name in ('small_tilt', 'groups'):
            ps = [subprocess.Popen([tmp/name, str(i), str(jobs)], stdin=open(cases), stdout=subprocess.PIPE, text=True) for i in range(jobs)]
            texts = [p.communicate()[0] for p in ps]
            ok &= all(p.returncode == 0 for p in ps)
            sums = [t.strip().splitlines()[-1] for t in texts]
            n = sum(int(s.split(': ')[1].split()[0]) for s in sums); bad = sum(int(s.split('OPEN ')[1].split(',')[0]) for s in sums)
            print(f'{name}: {n} cases, {bad} open', flush=True); ok &= n == len(left) and bad == 0
        text = subprocess.check_output([tmp/'pairs'], text=True); print(text.strip(), flush=True); ok &= 'lost 0 times' in text
        text = subprocess.check_output([tmp/'rows', '1', '100'], text=True); low = min(float(l.split('smallest value ')[1].split()[0]) for l in text.splitlines())
        print(f'rows: smallest value {low:.1e} (must not be negative)', flush=True); ok &= low > -1e-9
    print(f'{time.time()-t0:.0f} s'); print('SECOND CHECK PASS' if ok else 'SECOND CHECK FAILED'); sys.exit(not ok)

if __name__ == '__main__': main()
