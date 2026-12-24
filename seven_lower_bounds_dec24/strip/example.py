"""One exact example of why the translation matters.
The physical tile is fixed. Compare two squares with the very same angle.
"""
from check import F,need,cases,rho
def example():
    k,j,w,d,beta,e,side,prior=next(cases())
    need(k==28 and j==1 and w==F('1.11'),'775 case')
    b=beta*e; lam=1-b-e
    c,s=F(63,65),F(16,65)
    a=c-s;t=s/c;H=F(1,2)
    need(c*c+s*s==1 and 2*w*t*H<a<w,'angle and ramp')
    z=e*H*s*a/(1-b-e*H*c*a)
    sp=s+c*z;cp=c-s*z
    # Z=12+rho+w/2 in the linear ramp and Y=5 in the flat exterior.
    # Take the physical centre (F(Z)+e*D0/2,F(5)), and angle theta+atan(z).
    # Before subtracting D0, R(v)=-t H v - v^2/(4w). Its extremal
    # values on [-a,a] are the vertex and the right endpoint.
    rmax=w*(t*H)**2
    rmin=-a*t*H-a*a/(4*w)
    D0=(rmax+rmin)/2
    gap=-e*D0/(2*lam)
    need(0<gap<(w-a)/2,'inverse centre is still in the ramp')
    # Move the comparison square back to the inverse centre X, with
    # Z-gap <= X < Z. Evaluate (6) at the vertex (x,y)=(a,c+s)
    # in the physical coordinate directions before taking the normal.
    # The upper normal is (-sp,cp). Reversing the second local axis
    # takes the offset a to -a in formula (6).
    proj=(1-b)*(1-z)+e*sp*(a*(H-gap/w)+a*a/(4*w))
    need(proj>0 and proj**2>1+z*z,'untranslated control should fail')
    # Shift to Z. For the upper and lower normals use the larger
    # of the interior residual excess and the shifted endpoint error.
    # The other two normals have the contracting coordinate first.
    delta=D0+a*a/(4*w)
    excess=(rmax-rmin)/2-a*t*H
    need(cp>=sp>0 and abs(delta)<=min(a*H,excess),'shifted balancing')
    need(sp*excess<beta and sp*a*H-cp*(a*H-abs(delta))<beta,'shifted square')
    print('n=775 example. Fixed angle, fixed physical tile. The inverse-centred square crosses the top side.')
    print('Squared projection excess exceeds',round(float(proj**2-1-z*z)-1e-8,8))
    print('The shifted square fits by (6). Upper bound on centre displacement',float(gap))
if __name__=='__main__':example()
