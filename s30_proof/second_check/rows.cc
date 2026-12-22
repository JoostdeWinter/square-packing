
// Annealing over real rows of 1-5 disjoint tiles starting at a wall, transverse span <= K.
// Each objective is a quantity the proof says stays >= 0. Print the smallest value reached.
#include <bits/stdc++.h>
using namespace std;using D=double;mt19937_64 r;D u01(){return uniform_real_distribution<D>(0,1)(r);}D gs(){return normal_distribution<D>()(r);}
const D K=sqrt(2)-1;struct S{D x,y,z;}; // z = signed slope of the normal nearest the x axis
D h(D t){return sqrt(1+t*t);}D F(D t){return h(t)-1;}D H(D z,D p){return (fabs(1+z*p)+fabs(z-p))/h(z);}D B(D t){return (1+t-h(t))/2;}D w(D t){return B(t)/h(t);}
D gap(const S&a,const S&b){D X=b.x-a.x,Y=b.y-a.y,best=-9;for(D z:{a.z,b.z})for(int k=0;k<2;k++){D n1=k?-z:1,n2=k?1:z,q=h(z);D pr=fabs(n1*X+n2*Y)/q;const S&o=(z==a.z)?b:a;D c=(1+o.z*z)/(h(o.z)*q),s=(z-o.z)/(h(o.z)*q);best=max(best,pr-(1+fabs(c)+fabs(s))/2);}return best;}
// objectives evaluated for the last tile; returns +inf when its hypotheses do not hold
D obj(int g,const vector<S>&p,D c){int m=p.size();const S&T=p[m-1];D U=T.x-(m-.5);D sg=T.z<0?-1:1,q=fabs(T.z);D V=sg*(T.y-c),Hh=0,mn=9;for(auto&s:p){D v=sg*(s.y-c);Hh=max(Hh,-v);mn=min(mn,v);}D X=U-w(q),Pg=U+q*V-B(q);
 if(g==0)return U-F(q)/2;
 if(g==1)return X-min(0.,F(q)-K*q);
 if(g==2)return X-min(0.,F(q)-q*Hh-q*V);
 if(g==3)return Pg-min(q*V-F(q)*w(q),F(q)*(1-w(q))-q*Hh);
 // backward step, transverse axis oriented so that the last tile has positive slope
 for(auto&s:p)if(fabs(s.y-c)<F(s.z)/2)return 99;
 if(q<1e-9)return 99;bool fav=V>0;if(!fav&&!(-V+q*U<B(q)))return 99; // adverse must be marked
 D E=Pg+(fav?0:F(q));
 if(m==1)return g==4?E:99;
 const S&j=p[m-2];D zj=sg*j.z,vj=sg*(j.y-c),uj=j.x-(m-1.5);bool allowed;
 if(vj>0){D Ej=uj+zj*vj-B(zj);allowed=zj>0&&Ej<0;}
 else {bool mark=zj>0&&(-vj+zj*uj<B(zj));if(!mark)allowed=true;else allowed=(uj+zj*vj-B(zj)+F(zj))<0;}
 if(allowed)return 99;return E;}
int main(int c,char**v){r.seed(atoi(v[1]));int runs=atoi(v[2]);const char*nm[]={"displacement > F/2","X bound, span form","X bound, adverse form","P bound","record needs a recorded or unmarked adverse predecessor"};
 for(int g=0;g<5;g++)for(int m=1;m<=5;m++){D best=99;long ok=0;for(int R=0;R<runs;R++){vector<S>p;for(int i=0;i<m;i++)p.push_back({.75+1.45*i,0,2*u01()-1});D c0=(u01()-.5)*.8,st=.2;D cur=obj(g,p,c0);int sw=3000;
  for(int k=0;k<sw;k++){D Tm=.3*pow(1e-7,D(k)/sw);int acc=0;for(int e=0;e<4*m;e++){int i=r()%(m+1);auto q=p;D c1=c0;if(i==m)c1+=st*gs();else{int t=r()%4;if(t!=1)q[i].x+=st*gs();if(t==1||t==3)q[i].y+=st*gs();if(t>=2){q[i].z+=2*st*gs();if(fabs(q[i].z)>1)continue;}}
    if(i<m){if(q[i].x<H(q[i].z,0)/2)continue;D lo=9,hi=-9;bool good=true;for(int j=0;j<m;j++){lo=min(lo,q[j].y);hi=max(hi,q[j].y);if(j!=i&&gap(q[i],q[j])<0)good=false;}if(!good||hi-lo>K)continue;for(int j=0;j+1<m;j++)if(q[j+1].x<q[j].x)good=false;if(!good)continue;}
    D nw=obj(g,q,c1);D dE;if(nw>50&&cur>50)dE=0;else dE=nw-cur;D pull=0;for(int j=0;j<m;j++)pull+=q[j].x-p[j].x;dE+=.05*pull;if(dE>0&&u01()>exp(-dE/Tm))continue;p=q;c0=c1;cur=nw;acc++;if(nw<50){ok++;best=min(best,nw);}}
   st*=acc>1.2*m?1.05:.96;st=min(max(st,1e-8),.4);}}
  printf("%-58s rows of %d: smallest value %.2e (%ld states)\n",nm[g],m,best>50?NAN:best,ok);}}
