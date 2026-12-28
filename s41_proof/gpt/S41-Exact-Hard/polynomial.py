"""Eliminate the coordinates to get the minimal polynomial of 7 minus the side."""
from sympy.polys.fields import field
from sympy import QQ, Poly, resultant, symbols
from pathlib import Path
import reference as r
from reference import I, require
here=Path(__file__).resolve().parent

def horner(coeff,x):
 y=I(0)
 for a in coeff:y=y*x+int(a)
 return y

def certify():
 K,H0,p0,q0=field('H,p,q',QQ)
 E,_,_=r.geometry(H0,p0,q0)
 box=r.certify_root(E)
 H,p,q,z=symbols('H p q z')
 a,b,c=[e.numer.as_expr() for e in E]
 a0=a.subs(H,0);a1=a.coeff(H)
 require((a-a0-H*a1).expand()==0 and a1.expand()==(-2*(p**2-1)**2).expand(),'first equation')
 require(horner(Poly(a1,p).all_coeffs(),box[1]).hi<0,'division')
 # Exact substitution. Multiplying by the nonzero a1 suffices for both.
 B,C=[(u.subs(H,0)*a1-u.coeff(H)*a0).expand() for u in (b,c)]
 require(all(u.expand()==(u.subs(H,0)+H*u.coeff(H)).expand() for u in (b,c)),'linearity')
 F=Poly(resultant(B,C,q),p)
 content,factors=F.factor_list()
 test=Poly(content,p)
 surviving=[]
 for f,m in factors:
  test=test*f**m
  v=horner(f.all_coeffs(),box[1])
  if v.lo<=0<=v.hi:surviving.append(f)
 require(F==test and not F.is_zero and len(surviving)==1,'elimination')
 f,=surviving
 require(f.degree()==42,'expected p factor')
 Z=Poly(resultant(f.as_expr(),a.subs(H,(7-z)/2),p),z).primitive()[1]
 if Z.LC()<0:Z=-Z
 require(Z.degree()==42 and Z.LC()==144,'side polynomial')
 # Irreducibility by the Frobenius criterion over F_7.
 g=Poly(Z.as_expr(),z,modulus=7)
 x=Poly(z,z,modulus=7)
 y=x
 for j in range(1,43):
  y=(y**7).rem(g)
  if j in (6,14,21):require((y-x).gcd(g).degree()==0,'proper factor modulo 7')
 require(y==x,'Frobenius identity')
 # Isolate z in an interval of width one millionth, including the
 # exact z known from the certified labelled contact equations.
 l,u=I('.073306'),I('.073307')
 v=7-box[0]*2
 require(l.hi<v.lo<=v.hi<u.lo,'wrong interval')
 coeff=Z.all_coeffs()
 require(horner(coeff,l).hi<0<horner(coeff,u).lo,'signs')
 require(horner(Z.diff().all_coeffs(),I(l.lo,u.hi)).lo>0,'monotonicity')
 print('PASS. The exact construction side has algebraic degree 42.')
 print('PASS. For z = 7 - L*, the primitive polynomial is irreducible modulo 7.')
 print('Its only zero in (0.073306, 0.073307) is z.')
 return list(map(int,coeff))

if __name__=='__main__':
 import sys
 out='\n'.join(map(str,certify()))+'\n'
 if '--write' in sys.argv:(here/'coefficients.txt').write_text(out)
 require(out==(here/'coefficients.txt').read_text(),'stored coefficients changed')
 print('PASS coefficients.txt, descending powers from 42 to 0.')
