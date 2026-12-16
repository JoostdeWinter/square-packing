"""Check edge orientation, exact touching, near overlap and out-of-box errors."""
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from cornercheck import check
def cases():
    for x,y in ((F(3,5),F(4,5)),(F(-4,5),F(3,5)),(F(-3,5),F(-4,5)),(F(4,5),F(-3,5))):
        for m in (-1,0,1):
            step=1+F(m,10**90)
            yield f"2 8\n4 4 1/2\n{4+x*step} {4+y*step} 1/2\n",m>=0
    yield "2 3\n1 1 0\n1 1 0\n",False
    yield "2 3\n1 1 0\n2 1 0\n",True
    yield "1 1\n1/2 1/2 0\n",True
    yield "1 1\n1/2 1/2 1/2\n",False
    yield "1 2\n1 1 0\n1 1 0\n",False
    yield "2 2\n1 1 0\n",False
    yield "2 2\n1 1 1/2\n1 1 1/2\n",False
def regression(check):
    with TemporaryDirectory() as tmp:
        path=Path(tmp)/"test.cert"
        for count,(body,expected) in enumerate(cases(),1):
            path.write_text(body)
            try:
                check(path)
                result=True
            except ValueError:
                result=False
            if expected!=result:raise RuntimeError(f"Case {count} expected {expected} but got {result}")
    print(count,"regressions passed")
if __name__=="__main__":regression(check)
