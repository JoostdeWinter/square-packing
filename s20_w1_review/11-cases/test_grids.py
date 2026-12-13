"""Cross-check the C++ and rational Python grids. No assignment data used."""
import tempfile,subprocess,sys
from fractions import Fraction
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here/'grid'))
import chain
source=r"""
#include "geometry.hpp"
using namespace geo;
int main(){
    for(int n:{120,240,480,256,512}){
        Grid g(n);
        for(int k=0;k<n;k++){
            const Sector& b=g.bins[k];
            for(auto r:{b.a,b.m,b.b})std::cout<<n<<" "<<k<<" "<<r.v.x<<" "<<r.v.y<<" "<<r.d<<"\n";
        }
    }
}
"""
with tempfile.TemporaryDirectory() as td:
    exe=Path(td)/'grid'
    subprocess.run(['g++','-std=c++17','-O2','-fsanitize=undefined','-fno-sanitize-recover=all',
                    '-I',here,'-x','c++','-','-o',exe],input=source,text=True,check=True)
    records=iter(subprocess.check_output([exe],text=True).splitlines())
for n in (120,240,480,256,512):
    chain.g=2*n
    chain.trig.cache_clear()
    for k in range(n):
        for j in (2*k,2*k+1,2*k+2):
            size,index,x,y,d=map(int,next(records).split())
            if (size,index)!=(n,k) or d<=0 or x*x+y*y!=d*d:raise ValueError('invalid ray')
            pair=(Fraction(x,d),Fraction(y,d))
            if n%120==0:expected=chain.trig(j)
            else:
                t=Fraction(j,2*n)
                expected=((1-t*t)/(1+t*t),2*t/(1+t*t))
            if pair!=expected:raise ValueError('ray mismatch')
    print('PASS',n,'bins, all endpoint and midpoint rays')
if next(records,None) is not None:raise ValueError('trailing ray')
