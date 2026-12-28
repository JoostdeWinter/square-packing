#include "eng.h"
#include "oldsend.h"
#include <cassert>
Zone poly(int k,initializer_list<int> data){
 Zone z{};z.bin=k;z.n=4;z.fresh=1;
 auto p=data.begin();for(int i=0;i<4;i++){z.x[i]=*p++;z.y[i]=*p++;}
 z.ar=area(z.x,z.y,4);return z;
}
bool inside(const Zone&z,long long x,long long y){
 for(int i=0,j=z.n-1;i<z.n;j=i++){
  long long a=z.x[i],b=z.y[i],c=z.x[j],d=z.y[j];
  if((a-c)*(y-d)<(b-d)*(x-c))return false;
 }
 return true;
}
int main(){
 assert(setup("m41.txt",6.9267,0.4944));
 Sq p{},q{};
 for(auto*s:{&p,&q}){
  fill(s->g,s->g+J,-INF);
  fill(s->hint,s->hint+K,-1);
 }
 p.z.mut().push_back(poly(1,{1,999999,1,1000001,-1,1000001,-1,999999}));
 p.z.mut().push_back(poly(10,{-20932,999999,-20932,1000001,-20934,1000001,-20934,999999}));
 q.z.mut().push_back(poly(24,{4356343,-1355250,4349702,244736,4333702,244736,4340343,-1355250}));
 box(p);box(q);
 assert(inside(*p.z.begin(),0,1000000)&&inside(*q.z.begin(),4354477,-915254));
 Cap c;cap(p,c);
 auto a=q,b=q;
 assert(oldsend(c,a)&&send(c,b));
 assert(a.z.size()==1&&b.z.size()==1);
 box(a);box(b);
 printf("old y min %.0f, repaired y min %.0f\n",a.ly,b.ly);
 assert(!inside(*a.z.begin(),4354477,-915254)&&inside(*b.z.begin(),4354477,-915254));
}
