// Random strict packings of unit squares in the open board of side six. A Monte Carlo
// walk starts from the 29-square control or a 5 by 5 grid and may be pushed to one side.
#include <bits/stdc++.h>
using namespace std; using D=double; mt19937_64 rng;
D u(){return uniform_real_distribution<D>(0,1)(rng);} D g(){return normal_distribution<D>()(rng);}
struct S{D x,y,t;}; const D M=6e-5;
bool wall(const S&s,D L){D r=(fabs(cos(s.t))+fabs(sin(s.t)))/2+M;return s.x>r&&s.y>r&&s.x<L-r&&s.y<L-r;}
bool sep(const S&a,const S&b){D dx=b.x-a.x,dy=b.y-a.y;if(dx*dx+dy*dy>2.001)return true;D d=b.t-a.t,h=0.5+(fabs(cos(d))+fabs(sin(d)))/2+M;
 for(D t:{a.t,b.t}){D c=cos(t),s=sin(t);if(fabs(c*dx+s*dy)>h||fabs(-s*dx+c*dy)>h)return true;}return false;}
int main(int c,char**v){rng.seed(atoi(v[1]));int count=atoi(v[2]);vector<S>base;{ifstream f(v[3]);D x,y,j;while(f>>x>>y>>j)base.push_back({3+x/1e6,3+y/1e6,2*atan(j/65536.)});}
 for(int z=0;z<count;z++){vector<S>p;int kind=rng()%4;
  if(kind<3){p=base;int inv=rng()%2,q=rng()%4;for(auto&s:p){D x=s.x-3,y=s.y-3,t=s.t;if(inv){x=-x;t=-t;}for(int k=0;k<q;k++){D w=x;x=-y;y=w;}s={x+3,y+3,t};}
   int rem=kind==0?0:rng()%5;for(;rem--;)p.erase(p.begin()+rng()%p.size());}
  else {for(int i=0;i<5;i++)for(int j=0;j<5;j++)p.push_back({.6+1.2*i,.6+1.2*j,0});for(int r=rng()%4;r--;)p.erase(p.begin()+rng()%p.size());}
  int n=p.size();D ga=2*M_PI*u(),grav=(rng()%3)?pow(10,1+2.5*u()):0,gx=cos(ga),gy=sin(ga);if(rng()%2){gx=rng()%2?1:-1;gy=0;if(rng()%2)swap(gx,gy);}
  D st=0.05;int sweeps=300+rng()%2500;
  for(int k=0;k<sweeps;k++){int acc=0;for(int i=0;i<n;i++){int m=rng()%n;S o=p[m],w=o;w.x+=st*g();w.y+=st*g();if(rng()%2)w.t+=st*2*g();
    D dE=-(gx*(w.x-o.x)+gy*(w.y-o.y))*grav;if(dE>0&&u()>exp(-dE))continue;if(!wall(w,6))continue;bool ok=true;for(int j=0;j<n&&ok;j++)if(j!=m)ok=sep(w,p[j]);if(ok){p[m]=w;acc++;}}
   st*=acc*4>n?1.1:0.92;st=min(max(st,1e-5),0.6);}
  printf("%d\n",n);for(auto&s:p){D t=fmod(s.t,M_PI/2);if(t<0)t+=M_PI/2;int j=lround(tan(t/2)*65536);j=min(max(j,0),65536);printf("%ld %ld %d 65536\n",lround(s.x*1e6),lround(s.y*1e6),j);}
 }}
