// Separate unit test harness. No changes to the production proof traversal.
#include <cassert>
#include "../fastsrc/geometry.hpp"
#include "../fastsrc/spatial.hpp"
#include "../fastsrc/translations.hpp"

int main() {
  I a,b,x,y,w,h,dx,dy;
  while (std::cin>>a>>b>>x>>y>>w>>h>>dx>>dy) {
    I num=(AQ+b-1)/b;
    I t=AQ*a/b;
    W den=W(2)*AQ*AQ+W(t)*std::max(I(0),2*t-num);
    num=I((W(2)*AQ*AQ*num+den-1)/den);
    angles={{b*b-a*a,2*a*b,b*b+a*a,num,0,0,G,0,0,G}};
    directions.assign(1,Direction{});
    select_direction(0);
    Rect r{x,y,x+w,y+h,x,y,x+w,y+h,DS,0,0};
    periodic_cover::Element element(r);
    Support v;
    if (plane(element.r,Box{0,0,dx,dy},element.shift,v)) {
      std::cout << num << ' ' << element.shift << ' ' << v.base << ' ' << v.x << ' '
                << v.y << ' ' << v.t << '\n';
    } else std::cout<<"skip\n";
  }
}

