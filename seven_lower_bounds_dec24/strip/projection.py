"""Small rational bounds for the horizontal translation in the proof."""
from turn import need
from math import isqrt
def guards(n=256):
    # t = tan(theta), and r an interval's relative length in [-a,a].
    # Each interval is closed. We compare after clearing positive denominators.
    for i in range(n):
        # s <= (i+1)/sqrt(n^2+(i+1)^2) <= (i+1)/d.
        d=isqrt(n*n+(i+1)**2)
        cden=isqrt(n*n+i*i)
        # a <= (n-i)/cden and D <= (n+i+1)/d.
        # Dphi <= D(theta)+0.014 and lambda >= 0.95.
        # u = a + Dphi/lambda - 2*0.82, with positive part taken.
        v=max(0,95*500*(n-i)*d+100*cden*(500*(n+i+1)+7*d)-77900*cden*d)
        den=95*500*cden*d
        need(10000*(i+1)*v*v<=108*4*d*den*den,'unshifted projection')
        # s a^2 u r^2(1-r)/(2(t+r-tr)), u=1-t.
        # t+r-tr >= r, so also bound r^2/(t+r-tr) by r.
        for j in range(n):
            num=(i+1)*(n-i)**3*(j+1)*(n-j)
            denom=2*d*cden*cden*n**3
            f=i*n+j*n-i*j
            if (j+1)*n<f:
                num*=(j+1)*n
                denom*=f
            need(10000*num<=108*denom,'translated projection')
    print(f'Projection guards passed at 0.0108 over {n*n:,} angle and length rectangles.')
if __name__=='__main__':guards()
