"""Reconstruct the eleven W1 assignments carried over from the 37-case supplement."""
import argparse,csv,hashlib,os,subprocess,sys,tempfile
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
home=Path(__file__).resolve().parent

def require(test,why):
    if not test:raise ValueError(why)
def digest(b):return hashlib.sha256(b).hexdigest()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,choices=range(1,65),default=4)
    parser.add_argument('--row',type=int,help='original assignment ID from cases.csv')
    parser.add_argument('--sanitize',action='store_true')
    args=parser.parse_args()
    file=home/'assignments.txt'
    require(digest(file.read_bytes())=='4001fbd9627c11fe5c0b2a6e5f3634a89484db7c1a9462a716c5a58e0eb591ce','input mismatch')
    rows=file.read_text().splitlines()
    proofs=(home/'proofs.txt').read_text().splitlines()
    index=home/'cases.csv'
    require(digest(index.read_bytes())=='68b205bc831e4d2a2c0f23bf55cfc7bfa34b167241f550948ff4e9e19e3fca3d','case index mismatch')
    cases=list(csv.DictReader(index.open()))
    require(len(proofs)==len(set(rows))==len(rows)==len(cases)==11,'expected 11')
    ids={}
    for i,(l,p,c) in enumerate(zip(rows,proofs,cases,strict=True)):
        m,*a,z=l.split()
        require(m==c['mask_pair'] and digest(bytes(map(int,a)))[:16]==c['assignment_id'] and z=='0','assignment ID')
        require(int(c['line'])==i+1 and p.split().count('Q')==int(c['result']!='path'),'route')
        ids[int(c['original_row'])]=i
    require(len(ids)==11,'duplicate ID')
    wanted=list(ids) if args.row is None else [args.row]
    require(all(j in ids for j in wanted),'unknown row')
    subprocess.run([sys.executable,'-IB',home/'covers.py'],check=True)
    with tempfile.TemporaryDirectory() as tmp:
        binary=Path(tmp)/'replay'
        opts=['-O3'] if not args.sanitize else ['-O2','-fsanitize=undefined','-fno-sanitize-recover=all']
        subprocess.run(['g++','-std=c++17','-fopenmp',*opts,home/'check.cpp','-o',binary],check=True)
        def run(line,why=None,output=None):
            cmd=[binary] if output is None else [binary,output]
            r=subprocess.run(cmd,input=line+'\n',capture_output=True,text=True,env=dict(os.environ,OMP_NUM_THREADS='1'))
            if why:
                require(r.returncode==1 and 'REJECT record' in r.stderr and why in r.stderr,r.stderr or 'mutation accepted')
            else:require(r.returncode==0,r.stderr or 'geometric check failed')
        r=rows[0]+' '
        for bad,why in [('64 E','no contradiction'),('64 A 11 4 4 5 E','angle interval'),
                ('64 G 0 1 2 3 4 4','gap indices'),('64 P 1 0 0 0 0 1 2 3 4 4','unforced path'),
                ('120 T 2 3 20 20','partition order'),('120 T 2 2 20','missing operation'),
                ('120 B 128','rebin'),('120 Q','grid terminal'),('64 S 1 1 30000000','missing operation')]:
            run(r+bad,why)
        print('PASS nine negative certificate controls',flush=True)
        def check(j):
            i=ids[j]
            line=rows[i]+' '+proofs[i]
            route=cases[i]['result']
            if route=='path':
                run(line)
                return 'PASS path and geometry '+str(j)
            f=Path(tmp)/str(j)
            run(line,output=f)
            script=['corner.py',f] if route=='corner' else ['replay.py',f,str(j)]
            result=subprocess.run([sys.executable,'-IB',home/'grid'/script[0],*script[1:]],text=True,capture_output=True)
            require(result.returncode==0,result.stderr)
            return ('PASS corner '+str(j)+' in both frames') if route=='corner' else result.stdout.strip()
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            jobs={pool.submit(check,j):j for j in wanted}
            for job in as_completed(jobs):
                try:print(job.result(),flush=True)
                except Exception as e:raise RuntimeError('failed row '+str(jobs[job])) from e
    print('PASS',len(wanted),'assignment certificates. Enumeration and analytic lemmas require separate review.')
if __name__=='__main__':main()
