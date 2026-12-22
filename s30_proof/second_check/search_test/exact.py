"""Confirm in integer arithmetic that every packing is strict."""
import sys
D=10**6;U=6*D
def sq(x,y,j,g): return x,y,g*g-j*j,2*g*j,g*g+j*j
it=iter(map(int,open(sys.argv[1]).read().split()));tot=0;from collections import Counter;C=Counter();ming=[]
for n in it:
    P=[sq(next(it),next(it),next(it),next(it)) for _ in range(n)]
    for x,y,c,s,d in P: assert 2*min(x,y,U-x,U-y)*d>D*(c+s)
    best=9
    for a in range(n):
        x,y,c,s,d=P[a]
        for b in range(a):
            X,Y,C2,S2,E=P[b];u,v=x-X,y-Y
            m=max(max(abs(u*c+v*s),abs(v*c-u*s))*E,max(abs(u*C2+v*S2),abs(v*C2-u*S2))*d)*2
            h=D*(d*E+abs(c*C2+s*S2)+abs(c*S2-s*C2)); assert m>h; best=min(best,(m-h)/(2*D*d*E))
    ming.append(best);tot+=1;C[n]+=1
ming.sort();print('exactly strict packings:',tot,dict(sorted(C.items())),'smallest gap quantiles',[f'{ming[int(q*(tot-1))]:.1e}' for q in (0,.5,1)])
