from endpoints import *
perm=[11,1,6,16,4,14,2,9,19,7,12,0,10,17,5,15,3,13,18,8]
assert [perm[i] for i in perm]==list(range(20)) and perm[7]==9
def view(n,t,flip):
    T=[{k:v[::-1] for k,v in t[p].items()} for p in perm] if flip else t
    b=[bounds(a) for a in T]
    z=[max(slope(n,k) for k in a) for a in T]
    def offset(i,y):return F(5,2)-y if i in (2,7) else y-F(3,2)
    for i,cap,zc in [(2,520,1000),(7,92,160),(9,433,160),(14,92,130),(19,432,230)]:
        assert max(offset(i,y) for y in b[i][1])<=F(cap,1000) and z[i]<=F(zc,1000)
        for k,r in T[i].items():
            u=slope(n,k)
            if i==2 and min(offset(i,y) for y in r[1])>=F(15,100):continue
            assert u<=F(3,4)
            if u<=F(63,1000):continue
            Y=min(offset(i,y) for y in r[1])
            c,s=ray(n,k);C,S=ray(n,k+1)
            assert c<=s or C>=S
            positive=(c<=s)^flip
            p=max(c,s) if c<=s else max(C,S)
            assert p*p*(1+u*u)==1
            if positive:assert Y*u>=(1-p)*(1+u-1/p),(i,k,Y,u)
            else:assert Y>=0,(i,k,Y)
    def forced(i,j,d):
        a=max(z[i],z[j])
        lo=b[j][d][0]-b[i][d][1]
        hi=b[j][d][1]-b[i][d][0]
        width=w(b[j][1-d],b[i][1-d])
        return lo>a*width and hi>=a and (width+a*hi)**2<=1+a*a
    assert b[9][0][0]>b[7][0][1] and w(b[9][1],b[7][1])<F(101,100)
    assert forced(9,14,0) and forced(14,19,0)
    assert b[7][0][0]>b[2][0][1] and w(b[7][1],b[2][1])<=F(522,1000)
    for path in [(3,0,2),(8,5,7),(6,9),(11,14),(16,19)]:
        # Use the strip only when the last tilt is small.
        last=path[-1]
        assert max(b[i][0][1] for i in path)-min(b[i][0][0] for i in path)<=F(433,1000)
        for r,(i,j) in enumerate(zip(path,path[1:])):
            assert b[i][1][0]>b[j][1][1] if last in (2,7) else b[i][1][1]<b[j][1][0]
            if j!=last:assert z[j]<=F(23,100)
            if r:
                a=max(z[i],F(63,1000))
                assert a<=F(23,100) and w(b[i][0],b[j][0])+a*w(b[i][1],b[j][1])<1
    print('corner',flip,'max Y9',max(offset(9,y) for y in b[9][1]),'tile 2-7 forced by whole boxes',forced(2,7,0))
def checks():
    # Bound the secant of sin(x)+cos(x)-1 using alternating series.
    import math
    a,b=F(63,1000),F(454,1000)
    def phi(x,m):return sum((-1)**(j//2)*x**j/math.factorial(j) for j in range(1,m+1))
    # degree 6 for cos, degree 7 for sin below. Through 8+9 above.
    assert phi(b,7)-phi(a,9)>F(705,1000)*(b-a)
    assert F(227,1000)+F(227,1000)**3/3>F(23,100)
    assert F(1,2)-a*(1+a)/4>F(482,1000)
    tag,n,t=next(parse('out/6431.box'))
    assert tag=='Q' and n==240
    for flip in [False,True]:view(n,t,flip)
if __name__=='__main__':checks()
