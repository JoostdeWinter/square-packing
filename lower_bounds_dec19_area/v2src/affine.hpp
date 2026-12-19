// An affine lower support for the area, in (center x, center y, normalized angle).
// Functions here operate only on unit-density cells no larger than G on each side.
struct Support {
  I base, x, y, t;
};
inline I floor_shift(W value, int bits) {
  return value>=0 ? I(value>>bits) : -1-I(((-1)-value)>>bits);
}
#include "corner.hpp"
inline bool plane(const Rect &r, Box b, int shift, Support &ans) {
  constexpr I K = (G/2-4)*G;
  I l=r.x0-b.x1,hx=r.x1-b.x0,d=r.y0-b.y1,hy=r.y1-b.y0;
  if(l< -2*G || hx>2*G || d< -2*G || hy>2*G)return false;
  I a=a0, bb=b0, e=e0, f=f0;
  I u0=a*l+bb*d, u1=a*hx+bb*hy,v0=a*d-bb*hx,v1=a*hy-bb*l;
  I U=e*l+f*d, V=e*hx+f*hy, P=e*d-f*hx, Q=e*hy-f*l;
  I ru=K-std::max(-U,V),rv=K-std::max(-P,Q);
  if((u1>rv)+(u0<-rv)+(v1>ru)+(v0<-ru)!=1){
    if(bb<G/6)return false;
    unsigned mask=(u1>rv)+2*(v1>ru)+4*(u0<-rv)+8*(v0<-ru);
    return corner(r,b,l,hx,d,hy,U,V,P,Q,mask,shift,ans);
  }
  I A,B,lo,hi;
  if(u1>rv)      {A= a; B=bb;lo=P;hi=Q;}
  else if(u0<-rv){A=-a; B=-bb;lo=-Q;hi=-P;}
  else if(v1>ru) {A=-bb;B=a;lo=-V;hi=-U;}
  else           {A= bb;B=-a;lo=U;hi=V;}
  I dx=b.x1-b.x0,dy=b.y1-b.y0;
  I z=K-A*(A>=0?l+dx:hx)-B*(B>=0?d+dy:hy)+lo;
  I ix=A*dx,iy=B*dy,it=-hi-lo;
  I left=z+std::min(I(0),ix)+std::min(I(0),iy)+std::min(I(0),it);
  I right=z+std::max(I(0),ix)+std::max(I(0),iy)+std::max(I(0),it);
  I w=r.x1-r.x0,h=r.y1-r.y0;
  A=std::abs(A); B=std::abs(B);
  I X=A*w, Y=B*h;
  ans={0,0,0,0};
  if(right<=0)return true;
  if(left>=X+Y){ans.base=r.inner>>shift;return true;}
  I D=right-left;
  const int bits=13+shift;
  I bot,top;
  W upper=twice(w,h,A,B,right);
  if(left>=std::min(X,Y)) {
    bot=I(twice(w,h,A,B,left)>>bits);
    top=I(upper>>bits);
  } else {
    if(!A||!B||left+right<=0)return true;
    I t=std::min(std::min(X,Y),(left+right)/2);
    if(right>std::max(X,Y)) {
      double f=double(upper)*double(A)*double(B);
      double g=f/(double(right)+std::sqrt(std::max(0.,double(right)*right-f)));
      if(g>0 && g<double(t))t=I(g);
    }
    W den=W(A)*B;
    W p=W(t)*(2*left-t);
    bot = p>=0 ? I((WideUnsigned(p)/WideUnsigned(den))>>bits) :
       -1-I((WideUnsigned(-1-p)/WideUnsigned(den))>>bits);
    W q=W(t)*(2*right-t);
    top=I(std::min(upper,W(WideUnsigned(q)/WideUnsigned(den)))>>bits);
    if(bot+top<=0)return true;
  }
  I lim=(r.inner+((I(1)<<shift)-1))>>shift;
  if(bot < -lim || top>lim || top<bot || !D)return false;
  // The slope is just a proposal. Clip the intercept against both end values.
  double slope=double(top-bot)*double(M)/double(D);
  if(!(slope>=0 && slope<0x1p61))return false;
  I k=I(slope);
  if(W(k)*D > W(M)*(2*lim+1))return false;
  I b0=std::min(bot,top+floor_shift(-W(k)*D,48));
  I value=b0+floor_shift(W(k)*(z-left),48);
  I sx=floor_shift(W(k)*ix,48),sy=floor_shift(W(k)*iy,48),st=floor_shift(W(k)*it,48);
  if(value+std::min(I(0),sx)+std::min(I(0),sy)<-lim ||
     value+std::max(I(0),sx)+std::max(I(0),sy)>lim || std::abs(st)>lim)return false;
  ans={value,sx,sy,st};return true;
}
