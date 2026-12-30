"""Replay asa.jp's C9 measure. This is the earlier coverage premise only."""
from pathlib import Path
import argparse,hashlib,os,re,subprocess,tempfile
base=Path(__file__).resolve().parent
def check(ok,msg):
    if not ok: raise ValueError(msg)
def read(name,expected):
    b=(base/name).read_bytes().replace(b'\r\n',b'\n')
    check(hashlib.sha256(b).hexdigest()==expected,'changed '+name)
    return b
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--threads',type=int,default=min(4,os.cpu_count() or 1))
    parser.add_argument('--cc',default=os.getenv('CC','gcc'))
    parser.add_argument('--hashes-only',action='store_true')
    arg=parser.parse_args()
    check(arg.threads>0,'nonpositive thread count')
    table=read('cover_c9.txt','21221da2e7aa658e97f1c7dca6bc50461cf09bc59fa7f1fcd4bf5d085af5d178')
    source=read('verify_exact.c','0c7ffb302cafe728286dfc5c83484355b361d5df0b5510736d095bd7c1c2faed')
    if arg.hashes_only:
        print('Pinned C9 source and table match. Skipped the geometric proof.')
        return
    with tempfile.TemporaryDirectory()as d:
        path=Path(d)
        exe=path/('v.exe' if os.name=='nt' else 'v')
        (path/'verify_exact.c').write_bytes(source)
        (path/'cover_c9.txt').write_bytes(table)
        subprocess.run([arg.cc,'-O3','-march=native','-fopenmp',
                        '-fsanitize=signed-integer-overflow,shift',
                        '-fsanitize-undefined-trap-on-error','verify_exact.c','-o',str(exe)],
                       cwd=d,check=True)
        proc=subprocess.Popen([str(exe),'cover_c9.txt'],cwd=d,stdout=subprocess.PIPE,text=True,
                              env=dict(os.environ,OMP_NUM_THREADS=str(arg.threads)))
        lines=[]
        for line in proc.stdout:
            print(line,end='',flush=True)
            lines.append(line.rstrip())
        check(proc.wait()==0,'C9 checker failed')
        check(len(lines)==23 and lines[0].startswith('K^2 - total mass = 5568134774784 / 618475290624 = '),'Unexpected transcript')
        check(lines[1].startswith('strip rows exact, (C1)-(C4) hold in every row'),'Missing strip hypotheses')
        for i in range(19):
            check(re.fullmatch(r'start column\s+'+str(i)+r' done: bounds [1-9]\d*, accepted boxes [1-9]\d*, special \d+, open 0, \d+ s',lines[i+2]),'Column '+str(i))
        check(re.fullmatch(r'smallest accepted bound: [1-9]\d* ticks of 1/\(144\*2\^44\)',lines[-2]),'No positive bound')
        check(lines[-1]=='PROVED: s(K^2-9) = K for every integer K >= 38','Incomplete conclusion')
        print('PASS. All 19 C9 columns completed with no open boxes.')
if __name__=='__main__':main()
