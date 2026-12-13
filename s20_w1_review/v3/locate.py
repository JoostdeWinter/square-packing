"""Find applications of the five-tile obstruction among the supplied assignments."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from five import anchors, outside, scale, red, blue, require
def transform(v,g):
    x,y=v
    if g>=4:x=50-x
    for _ in range(g%4):x,y=50-y,x
    return scale((x,y))
def pattern(g):
    edges={frozenset(transform(v,g) for v in edge) for edge in anchors}
    extras={transform(q,g) for q in outside}
    return edges,extras
if __name__=='__main__':
    patterns=list(map(pattern,range(8)))
    hits=[]
    for number,line in enumerate((Path(__file__).parent/'assignments.txt').read_text().splitlines(),1):
        m,*w=line.split()
        a,b=map(int,m.split('_'))
        R=[red[i] for i in range(22) if a>>i&1]
        B=[blue[int(i)] for i in w[:-1]]
        require(sorted(B)==sorted(blue[i] for i in range(22) if b>>i&1))
        edges={frozenset(pair) for pair in zip(R,B,strict=True)}
        if any(E<=edges and X<=set(R+B) for E,X in patterns):hits.append(number)
    print('Five-tile applications',len(hits))
    print('Rows',*hits)
