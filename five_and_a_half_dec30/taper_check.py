"""Reproduce the 16 interpolation premises using Karakuş's exact arithmetic.
The analytical theorem on tapered interpolation is cited in PROOF.md.
"""
import csv,math,sys
from fractions import Fraction as Q
from pathlib import Path
if not __debug__:
    raise SystemExit('Run with assertions enabled.')
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D))
from proofcheck import require
from taper import verify as unpacker, bound

def replay(ref):
    seen=set()
    used=set()
    historical={}
    for path in (D/'historical').glob('*.txt'):
        key=Q(path.stem)
        require(key not in historical,'Duplicate base side')
        historical[key]=path
    trials=(D/'taper'/'trials.txt').read_text(encoding='ascii').splitlines()
    profiles={}
    for line in trials:
        count,side,base,ratio=line.split()
        n=int(count)
        require(n not in seen and n in ref and Q(side)==ref[n],'Trial index or endpoint')
        seen.add(n)
        if base not in profiles:
            path=historical[Q(base)]
            rec=unpacker.unpack(path.stem,path.read_text(encoding='ascii').splitlines())
            profiles[base]=bound.Profile(rec.b,rec.c,rec.C,rec.S,rec.q,tuple((x,d,h) for (x,d),h in rec.bands))
            used.add('historical/'+path.name)
        trial=bound.Trial.make(profiles[base],math.isqrt(n),Q(int(ratio),80))
        t=Q(1,100)
        require(trial.u>n and trial.price(t)<n,'Unbracketed interpolation')
        for _ in range(4):
            t=t*(trial.u-n)/(trial.u-trial.price(t))
            require(0<t<Q(1,100) and trial.price(t)<n,'Contraction or cost')
        require(trial.side(t)>=Q(side) and Q(side)**2>n+Q(11,2),'Insufficient lower bound')
    require(set(ref)==seen and len(seen)==16,'Incomplete check for #1494')
    print('PASS 16 tapered interpolation deductions from',len(used),'raw historical profiles.')
    return used

if __name__=='__main__':
    with (D/'family.csv').open(encoding='ascii',newline='') as f:
        replay({int(r['n']):Q(r['lower_side']) for r in csv.DictReader(f) if r['proof_input']=='#1494'})
