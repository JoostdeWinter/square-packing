"""A stand-alone five-tile obstruction. Run with Python 3.10+ and spot.py."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from spot import U,initial,pair,require,red,blue

# Tenths of a unit. Each tile contains its own two anchors. The three
# additional marks are required to lie outside every one of these tiles.
anchors=[((5,17),(9,10)),((10,9),(17,15)),((20,9),(25,10)),
         ((25,17),(33,15)),((35,17),(33,25))]
outside=[(40,25),(41,20),(25,20)]
def scale(v):return tuple(x*(U//10) for x in v)
def run(extra,verbose):
    sites=[(scale(a),scale(b)) for a,b in anchors]
    marks=[p for edge in sites for p in edge]+[scale(q) for q in extra]
    marks.sort(key=(red+blue).index)
    states=[initial(24,a,b,marks) for a,b in sites]
    if verbose:print('Initial live bins:',*[sum(map(bool,t)) for t in states])
    for i in range(1,len(states)):
        states[i]=pair(states[i],states[i-1],24)
        if verbose:print('After step',i,'live bins on target:',sum(map(bool,states[i])))
    return not any(states[-1])
if __name__=='__main__':
    require(run(outside,True))
    print('PASS five-tile obstruction with three excluded points')
    for v in outside:
        require(not run([p for p in outside if p!=v],False))
    print('PASS removing any one excluded point leaves this deduction inconclusive')
