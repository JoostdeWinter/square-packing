// Separate unit test harness. No changes to the production proof traversal.
#include <cassert>
#include "../v2src/geometry.hpp"
#include "../v2src/spatial.hpp"
#include "../v2src/translations.hpp"

int main() {
  I a,b,x,y,w,h,dx,dy;
  while (std::cin>>a>>b>>x>>y>>w>>h>>dx>>dy) {
    I num=(AQ+b-1)/b;
    I t=AQ*a/b;
    W den=W(2)*AQ*AQ+W(t)*std::max(I(0),2*t-num);
    num=I((W(2)*AQ*AQ*num+den-1)/den);
    angles.clear();
    angles.push_back({b*b-a*a,2*a*b,b*b+a*a,num,0,0,G,0,0,G});
    directions.assign(1,Direction{});
    select_direction(0);
    Rect r{x,y,x+w,y+h,x,y,x+w,y+h,DS,0,0};
    periodic_cover::Element element(r);
    Box box{0,0,dx,dy};
    if (20*angles[0].H<=angles[0].E) {
      Vector8 v;
      Slopes slopes;
      if (!tangent(element.r,box,element.shift,slopes,v)) {
        std::cout<<"skip\n";
        continue;
      }
      std::cout << "T " << num << ' ' << element.shift << ' ' << a0+f0 << ' ' << a0-f0;
      for(I z:v.values)std::cout << ' ' << z;
      std::cout << '\n';
    } else {
      Support v;
      if(!plane(element.r,box,element.shift,v)){
        std::cout<<"skip\n";
        continue;
      }
      I l=x-dx,hx=x+w,p=y-dy,hy=y+h;
      I K=(G/2-4)*G;
      I A=K-std::max(-e0*l-f0*p,e0*hx+f0*hy);
      I B=K-std::max(-e0*p+f0*hx,e0*hy-f0*l);
      int sides=(a0*hx+b0*hy>B)+(a0*l+b0*p<-B)+(a0*hy-b0*l>A)+(a0*p-b0*hx<-A);
      std::cout << sides << ' ' << num << ' ' << element.shift << ' '
                << v.base << ' ' << v.x << ' ' << v.y << ' ' << v.t << '\n';
    }
  }
}
