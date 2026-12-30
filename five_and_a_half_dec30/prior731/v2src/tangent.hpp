// An integrable lower bound for cuts where at most one side can be active.
// At the two angle endpoints, round the normalized line inwards.
struct Slopes {
  I slope[2], offset[2];
  explicit Slopes(bool enabled=true) {
    if(!enabled)return;
    constexpr I K = (G/2-4)*G;
    for(int j=0;j<2;j++){
      I A=a0+(j?-f0:f0),B=b0+(j?e0:-e0);
      if(A<G/2) std::abort();
      slope[j]=I(W(B)*G/A);
      offset[j]=I(W(K)*G/A)-2*G;
      if(slope[j]<-G/16 || slope[j]>G+G/16)std::abort();
    }
  }
};
struct Vector8 {
  I values[8];
};
inline bool tangent(const Rect&r, Box b, int shift, const Slopes&dirs, Vector8 &ans) {
  constexpr I K=(G/2-4)*G;
  I l=r.x0-b.x1,hx=r.x1-b.x0,d=r.y0-b.y1,hy=r.y1-b.y0;
  if(l< -2*G||hx>2*G||d< -2*G||hy>2*G)return false;
  I a=a0, bb=b0, e=e0, f=f0;
  I u0=a*l+bb*d, u1=a*hx+bb*hy,v0=a*d-bb*hx,v1=a*hy-bb*l;
  I U=e*l+f*d, V=e*hx+f*hy, P=e*d-f*hx, Q=e*hy-f*l;
  I ru=K-std::max(-U,V),rv=K-std::max(-P,Q);
  if((u1>rv)+(u0<-rv)+(v1>ru)+(v0<-ru)!=1)return false;
  I dx=b.x1-b.x0,dy=b.y1-b.y0;
  I w=r.x1-r.x0,h=r.y1-r.y0;
  I X,Y,sx,sy;
  bool swap=false;
  if(u1>rv)      {X=l+dx;Y=d+dy;sx=dx; sy=dy;}
  else if(u0<-rv){X=-hx; Y=-hy; sx=-dx;sy=-dy;}
  else if(v1>ru) {X=d+dy;Y=-hx; sx=dy; sy=-dx;swap=true;}
  else           {X=-hy; Y=l+dx;sx=-dy;sy=dx;swap=true;}
  if(swap)std::swap(w,h);
  I mid=K-a*X-bb*Y+(a*sx+bb*sy)/2;
  if(mid<=0){ans={};return true;}
  I L=mid>=bb*h?h:mid/bb;
  I lim=(r.inner+((I(1)<<shift)-1))>>shift;
  for(int j=0;j<2;j++){
    I m=dirs.slope[j];
    I z=dirs.offset[j]-G*X-m*Y;
    I dp=G*sx,dq=m*sy;
    if(swap)std::swap(dp,dq);
    I span=m*L, full=G*w;
    for(int t=0;t<4;t++){
      I Z=z+((t&1)?dp:0)+((t&2)?dq:0);
      I u=Z-full,v=u-span;
      W vol=(2*W(Z)-span)*L;
      if(u>=0&&v>=0) vol=W(2)*full*L;
      else if(u>0||v>0){
        I high=std::max(u,v);
        vol-=W((WideUnsigned(high)*high+std::abs(m)-1)/std::abs(m));
      }
      int bits=43+shift;
      I q=vol>=0?I(vol>>bits):-1-I((-1-vol)>>bits);
      if(q>lim||q< -lim)return false;
      ans.values[j*4+t]=q;
    }
  }
  return true;
}
