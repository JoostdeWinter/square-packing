"""Replay only the 37 assignments carried over from version 3."""
import argparse,csv,hashlib,os,subprocess,sys,tempfile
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
    require(digest(file.read_bytes())=='66f27473ca388e91b175437a1ab31151514f3b8173cc227c0727d28503aa15cd','input mismatch')
    rows=file.read_text().splitlines()
    proofs=(home/'proofs.txt').read_text().splitlines()
    cases=list(csv.DictReader((home/'cases.csv').open()))
    require(len(proofs)==len(set(rows))==len(rows)==len(cases)==37,'expected 37')
    ids={}
    for i,(l,p,c) in enumerate(zip(rows,proofs,cases,strict=True)):
        m,*a,z=l.split()
        require(m==c['mask_pair'] and digest(bytes(map(int,a)))[:16]==c['assignment_id'] and z=='0','assignment ID')
        require(int(c['line'])==i+1 and (c['result']=='open')==(p=='-'),'status')
        ids[int(c['original_row'])]=i
    require(len(ids)==37,'duplicate ID')
    wanted=[i for i,p in enumerate(proofs) if p!='-']
    print('Certificates',len(wanted),'of 37. Open rows',*[j for j,i in ids.items() if i not in wanted],flush=True)
    if args.row is not None:
        require(args.row in ids and ids[args.row] in wanted,'no proof for this row')
        wanted=[ids[args.row]]
    subprocess.run([sys.executable,'-IB',home/'covers.py'],check=True)
    with tempfile.TemporaryDirectory() as tmp:
        binary=Path(tmp)/'replay'
        opts=['-O3'] if not args.sanitize else ['-O2','-fsanitize=undefined','-fno-sanitize-recover=all']
        subprocess.run(['g++','-std=c++17','-fopenmp',*opts,home/'check.cpp','-o',binary],check=True)
        def run(lines,why=None):
            r=subprocess.run([binary],input=''.join(l+'\n' for l in lines),capture_output=True,text=True,
                env=dict(os.environ,OMP_NUM_THREADS=str(args.jobs)))
            if why:
                require(r.returncode==1 and 'REJECT record' in r.stderr and why in r.stderr,r.stderr or 'mutation accepted')
                print(r.stderr.strip())
            else:
                require(r.returncode==0,r.stderr)
                print(r.stdout.strip(),flush=True)
        run([rows[i]+' '+proofs[i] for i in wanted])
        i=ids[3102]
        r=rows[i]
        run([r+' 64 E'],'no contradiction')
        run([r+' 64 A 11 4 4 5 E'],'angle interval')
        run([r+' 64 G 0 1 2 3 4 4'],'gap indices')
        run([r+' 64 P 1 0 0 0 0 1 2 3 4 4'],'unforced path')
        run([r+' '+proofs[i].rsplit(' ',1)[0]],'missing operation')
        run([r+' '+proofs[i]+' E'],'trailing input')
        j=ids[5114]
        # Delete every child of a real, nonempty gap disjunction.
        words=proofs[j].split()
        run([rows[j]+' '+' '.join(words[:words.index('G')+7])],'missing operation')
        print('PASS seven negative certificate controls')
if __name__=='__main__':main()
