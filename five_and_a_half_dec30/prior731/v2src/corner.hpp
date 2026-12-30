// An affine lower bound on the intersection with two adjacent sides.
// Rotate the displacement coordinates by a multiple of pi/2. With the
// rectangle based at the origin the cuts are a*x+b*y<=z, -b*x+a*y<=s.
inline bool fit_part(I cap, I w, I t, I a, I b, I base, I ix, I iy, I it, int bits, I lim, Support &ans) {
  // For 0<=y<=t integrate min(cap,(slack-b*y)/a), a,b>0.
  // cap is w for the first term, zero for minus the lower endpoint.
  const I left=base+std::min(I(0),ix)+std::min(I(0),iy)+std::min(I(0),it);
  const I right=base+std::max(I(0),ix)+std::max(I(0),iy)+std::max(I(0),it);
  const I span=b*t, roof=cap*a;
  auto value=[&](I z)->I{
    if(z>=roof+span)return I((2*W(t)*cap)>>bits);
    if(z<=roof) {
      W v=(2*W(z)-span)*t;
      if(v<0)return -1-I((WideUnsigned(-1-v)>>bits)/a);
      return I((WideUnsigned(v)>>bits)/a);
    }
    const I d=roof+span-z;
    W v=2*W(t)*cap*a*b-W(d)*d;
    if(v<0) return -1-I((WideUnsigned(-1-v)>>bits)/(WideUnsigned(a)*b));
    return I((WideUnsigned(v)>>bits)/(WideUnsigned(a)*b));
  };
  if(left<roof && (2*W(left)-span)*t < -2*W(w)*a*t)return false;
  I bot=value(left),top=value(right),D=right-left;
  if(bot < -lim || top>lim || top<bot || !D)return false;
  double slope=double(top-bot)*double(M)/double(D);
  if(!(slope>=0 && slope<0x1p61))return false;
  I k=I(slope);
  if(W(k)*D > W(M)*(2*lim+1))return false;
  I p=std::min(bot,top+floor_shift(-W(k)*D,48));
  ans.base+=p+floor_shift(W(k)*(base-left),48);
  ans.x+=floor_shift(W(k)*ix,48);
  ans.y+=floor_shift(W(k)*iy,48);
  ans.t+=floor_shift(W(k)*it,48);
  return true;
}
inline bool corner(const Rect&r, Box box, I l, I hx, I d, I hy, I U,I V,I P,I Q, unsigned mask,int shift,Support&ans) {
  const I K=(G/2-4)*G, a=a0, b=b0;
  if(!b)return false;
  const I dx=box.x1-box.x0,dy=box.y1-box.y0;
  I w=r.x1-r.x0,h=r.y1-r.y0;
  I X,Y,sx,sy,lo1,lo2,it,jt;
  bool swap=false;
  switch(mask) {
    case 3: X=l+dx;Y=d+dy;sx=dx;sy=dy;lo1=P;lo2=-V;it=-P-Q;jt=U+V;break;
    case 6: X=d+dy;Y=-hx;sx=dy;sy=-dx;lo1=-V;lo2=-Q;it=U+V;jt=P+Q;swap=true;break;
    case 12:X=-hx;Y=-hy;sx=-dx;sy=-dy;lo1=-Q;lo2=U;it=P+Q;jt=-U-V;break;
    case 9:X=-hy;Y=l+dx;sx=-dy;sy=dx;lo1=U;lo2=P;it=-U-V;jt=-P-Q;swap=true;break;
    default:return false;
  }
  if(swap)std::swap(w,h);
  I z=K-a*X-b*Y+lo1, s=K+b*X-a*Y+lo2;
  I ix=a*sx,iy=b*sy,jx=-b*sx,jy=a*sy;
  if(swap){std::swap(ix,iy);std::swap(jx,jy);}
  I mid=z+(ix+iy+it)/2, v=s+(jx+jy+jt)/2;
  // Any cutoff in [0,h] is valid. Choose near the midpoint of the pose box.
  double A=a,B=b;
  double height=std::min({double(h),double(mid)/B,(double(v)+B*w)/A,(B*mid+A*v)/(A*A+B*B)});
  ans={0,0,0,0};
  if(height<=0)return true;
  I t=std::clamp<I>(I(height),0,h);
  I lim=(r.inner+((I(1)<<shift)-1))>>shift;
  if(!fit_part(w,w,t,a,b,z,ix,iy,it,13+shift,lim,ans) ||
     !fit_part(0,w,t,b,a,s,jx,jy,jt,13+shift,lim,ans))return false;
  if(ans.base+std::min(I(0),ans.x)+std::min(I(0),ans.y)<-lim ||
     ans.base+std::max(I(0),ans.x)+std::max(I(0),ans.y)>lim || std::abs(ans.t)>lim)return false;
  if(2*ans.base+ans.x+ans.y+ans.t<0)ans={0,0,0,0};
  return true;
}

