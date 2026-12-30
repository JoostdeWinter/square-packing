import mpmath as mp
mp.mp.dps=110
M=mp.mpf
def values(theta):
 c=mp.cos(theta);s=mp.sin(theta);r=(s+c)*.5
 f=(3-s-2*c)/(s+c)
 u=(3+s*(2+r)-c*(3+f-2*r))/s
 d=M('6.5')+f-(M('2.5')+r-s*(M('2.5')+f-r))/c
 return f,u,d,r,c,s
def eq(theta):
 f,u,d,r,c,s=values(theta)
 return c*(7+f-r-u)+s*(d-2-r)-3
theta=mp.findroot(eq,M('.68225354439'))
f,u,d,r,c,s=values(theta)
kg=M('.58089876587406785213095529811261889992291069775522')
if __name__=='__main__':
 for val in (theta,f,u,d,f-kg):print(mp.nstr(val,88))
# Exact rational bracketing of the positive root for the fractional part.
def numerator(x,den):
 return sum(a*x**i*den**(7-i) for i,a in enumerate((-1481,965,1220,468,2302,2024,523,41)))
if __name__=='__main__':
 den=10**95
 p=int(mp.floor(f*den))
 assert numerator(p,den)<0<numerator(p+1,den)
 print('Exact bracket',p,p+1,'divided by',den)
