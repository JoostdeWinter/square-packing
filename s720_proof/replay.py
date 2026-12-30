"""Verify the finite measure for s(720) = 27. Requires 64-bit GCC with OpenMP."""
import argparse, hashlib, os, re, subprocess, tempfile
from pathlib import Path
from fractions import Fraction
ROOT = Path(__file__).resolve().parent
TABLE = '4377dbe0ab417003666fd1c30e2d3ac9feaa6eea3d8fffe5705269c684c38da9'
SOURCE = '37d5802a65dc63f04120a05d315560998800f28e775b1a694452d07b3ee8dca9'
UNIT = (1 << 32)*24*24
FLAGS = ['-O3','-march=native','-fopenmp','-fsanitize=signed-integer-overflow,shift',
         '-fsanitize-undefined-trap-on-error']
ROW = re.compile(r'start column\s+(\d+) done: bounds (\d+), accepted boxes (\d+), '
                 r'special (\d+), open (\d+), (\d+) s')
def require(test, message):
    if not test: raise ValueError(message)
def read_file(name,digest):
    data = (ROOT / name).read_bytes().replace(b'\r\n',b'\n')
    require(hashlib.sha256(data).hexdigest()==digest, 'Changed file '+name)
    return data
def mass(data):
    q=data.split()
    require(q[:4]==[b'FINITE',b'27',b'24',b'4294967296'], 'Expected side 27 on the 1/24 mesh')
    a=list(map(int,q[4:]))
    h=324
    require(len(a)==h*(h+13),'Entry count')
    require(0<=min(a) and max(a)<=16*2**32,'Density outside the allowed range')
    require(all(a[i*h+j]==a[j*h+i] for i in range(h) for j in range(i)), 'Symmetry')
    # Unfold each segment orbit. The board has no central line at an integer.
    numerator=4*sum(a[:h*h])+sum(192*sum(a[(h+j)*h:(h+j+1)*h]) for j in range(13))
    M=Fraction(numerator,UNIT)
    require(M<720,'No strict inequality')
    require(M==Fraction(445301986169899,618475290624),'Unexpected total mass')
    return M
def validate(lines):
    require(len(lines)==17, 'Incomplete or unexpected output')
    require(lines[0].startswith('K^2 - total mass = 22266002779988 / 2473901162496 = ') and
            lines[0].endswith('so c = 9'), 'Incorrect mass report')
    prev=0
    for i,line in enumerate(lines[1:15]):
        match=ROW.fullmatch(line)
        require(match is not None, 'Malformed coverage report')
        j,num,accepted,_,opened,elapsed=map(int,match.groups())
        require(i==j and num>=accepted>=prev and opened==0, 'Unproved column')
        prev=accepted
    require(re.fullmatch(r'smallest accepted bound: [1-9]\d* ticks of 1/\(576\*2\^44\)',lines[-2]),'Missing positive bound')
    require(lines[-1]=='PROVED: s(27^2-9) = s(720) = 27','Missing full conclusion')
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--threads',type=int,default=min(6,os.cpu_count() or 1))
    parser.add_argument('--cc',default=os.getenv('CC','gcc'))
    parser.add_argument('--scalar',action='store_true',help='Use the portable scalar estimates')
    parser.add_argument('--mass-only',action='store_true')
    a=parser.parse_args()
    require(a.threads>=1,'Thread count must be positive')
    tab=read_file('side27.txt',TABLE)
    src=read_file('verify.c',SOURCE)
    v=mass(tab)
    print('M =',v,'  720 - M =',720-v,flush=True)
    if a.mass_only:
        print('Files and mass checked. Coverage was skipped.')
        return
    with tempfile.TemporaryDirectory() as d:
        here=Path(d)
        exe=here/('verify.exe' if os.name=='nt' else 'verify')
        (here/'verify.c').write_bytes(src)
        (here/'side27.txt').write_bytes(tab)
        env=dict(os.environ,OMP_NUM_THREADS=str(a.threads))
        env.pop('Q24_BUDGET',None)
        flags=FLAGS+(['-DQ24_SCALAR'] if a.scalar else [])
        subprocess.run([a.cc,*flags,'verify.c','-o',str(exe)],cwd=d,check=True)
        proc=subprocess.Popen([str(exe),'side27.txt'],cwd=d,env=env,stdout=subprocess.PIPE,text=True)
        lines=[]
        for line in proc.stdout:
            print(line,end='',flush=True)
            lines.append(line.rstrip())
        require(proc.wait()==0,'Coverage process failed')
        validate(lines)
        print('PASS. All 14 columns, 3,048,192 starting boxes, no unresolved boxes.')
if __name__=='__main__':main()
