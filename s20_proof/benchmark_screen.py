"""Compare the two 32-bin screens on identical profiles, excluding compilation."""
import os,random,resource,subprocess,time,tempfile,statistics
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from argparse import ArgumentParser

root=Path(__file__).resolve().parent

def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('original',type=Path,help='directory containing the original src/screen.cpp')
    parser.add_argument('stage1',type=Path,help='completed stage1 directory of the new verifier')
    parser.add_argument('--pairs',type=int,default=200)
    parser.add_argument('--jobs',type=int,default=3)
    a=parser.parse_args()
    base=a.original.resolve()
    d=a.stage1.resolve()
    if a.jobs<1 or not 1<=a.pairs<=6787:parser.error('invalid jobs or sample size')
    if base==root:parser.error('supply the earlier proof directory')
    paths=sorted((d/'classes').glob('*.json'))
    if len(paths)!=6787:parser.error('expected a completed first screen')
    random.Random(20983).shuffle(paths)
    pairs=[tuple(map(int,p.stem.split('_'))) for p in paths[:a.pairs]]
    data=''.join(f'{r} {b}\n' for r,b in pairs)
    env={k:v for k,v in os.environ.items()if not k.startswith('N20_')}
    env['N20_EXTRA_RACKS']=str(root/'data/racks500.txt')
    def call(tool,mode,r,b,rounds,cycles,tail=(),inp=''):
        cmd=[tool,mode,d/'start',d/'profiles',root/'data/moves.txt',str(r),str(b),str(rounds),str(cycles),*tail]
        return subprocess.run(cmd,env=env,input=inp,text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True).stdout
    def individual(pair):
        r,b=pair
        lines=call(old,'match',r,b,5,1).splitlines()
        values=[r,b,len(lines)]
        for line in lines:
            z=call(old,'check',r,b,18,3,['-2,-2,-2,-2'],line+'\n').split()
            if z[0]not in ('OPEN','CLOSED'):raise ValueError(z)
            values.extend(map(int,line.split()))
            values.append(0 if z[0]=='OPEN' else int(z[1]))
        return values
    def original():
        with ThreadPoolExecutor(a.jobs) as pool:return list(pool.map(individual,pairs))
    def batch():
        lines=call(d/'solver','batch',0,0,a.jobs,1,inp=data).splitlines()
        return [list(map(int,l.split()))for l in lines]
    def timer():
        u=resource.getrusage(resource.RUSAGE_CHILDREN)
        return time.perf_counter(),u.ru_utime+u.ru_stime+time.process_time()
    with tempfile.TemporaryDirectory() as tmp:
        old=Path(tmp)/'solver'
        subprocess.run(['g++','-O3','-std=c++17',base/'src/screen.cpp','-o',old],check=True)
        reference=None
        times={'original':[],'batch':[]}
        for f in (original,batch,batch,original):
            t,c=timer()
            out=f()
            wall,cpu=timer()
            if reference is not None and out!=reference:raise ValueError('different results')
            reference=out
            times[f.__name__].append(wall-t)
            print(f.__name__,len(out),'pairs',sum(x[2]for x in out),'bijections',round(wall-t,3),'wall',round(cpu-c,3),'CPU',flush=True)
        print('PASS every bijection and rejection code in sample')
        print('Ratio of mean wall times',round(statistics.mean(times['original'])/statistics.mean(times['batch']),2))
if __name__=='__main__':main()
