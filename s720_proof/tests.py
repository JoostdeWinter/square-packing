"""Mutation tests for the table reader and the completeness checks."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import replay as r

def reject(message,fn):
    try:
        fn()
    except ValueError as exc:
        print('Rejected',message,'-',str(exc))
        return
    raise AssertionError('Accepted malformed case '+message)

def main():
    data=r.read_file('side27.txt',r.TABLE)
    r.read_file('verify.c',r.SOURCE)
    r.mass(data)
    lines=(r.ROOT/'replay.log').read_text(encoding='ascii').splitlines()[1:-1]
    r.validate(lines)
    entries=data.split()
    def change(n,val):
        q=entries.copy()
        q[n]=str(val).encode()
        r.mass(b' '.join(q))
    reject('wrong side',lambda:change(1,41))
    reject('wrong mesh',lambda:change(2,25))
    reject('wrong density scale',lambda:change(3,2**31))
    reject('negative entry',lambda:change(4,-1))
    reject('large entry',lambda:change(-1,16*2**32+1))
    reject('missing entry',lambda:r.mass(b' '.join(entries[:-1])))
    reject('broken symmetry',lambda:change(5,int(entries[5])^1))
    reject('changed but symmetric table',lambda:change(4,int(entries[4])^1))
    reject('all densities zero',lambda:r.mass(b' '.join(entries[:4]+[b'0']*(len(entries)-4))))
    reject('wrong digest',lambda:r.read_file('side27.txt','0'*64))
    def edit(i,x):
        p=lines.copy()
        p[i]=x
        r.validate(p)
    reject('incomplete coverage',lambda:r.validate(lines[:-1]))
    reject('repeated column',lambda:edit(7,lines[6]))
    reject('unresolved region',lambda:edit(12,lines[12].replace('open 0','open 1')))
    reject('inadequate minimum',lambda:edit(-2,'smallest accepted bound: 0 ticks of 1/(576*2^44)'))
    reject('changed conclusion',lambda:edit(-1,'PROVED'))
    print('PASS 15 rejection tests. These exercises do not run the geometry.')
if __name__=='__main__':main()
