
#include "groups.h"
mt19937_64 r(7);D u01(){return uniform_real_distribution<D>(0,1)(r);}
D Hw(D z,D p){return (fabs(1+z*p)+fabs(z-p))/hh(z);}
int main(){setbins(26,2);prep();long tested=0,lost=0;D tight=9;for(long it=0;it<60000000;it++){Prob p;int A=2*6+2,ty=r()%4;int B=ty==0?A+1:ty==1?A+6:ty==2?A+7:A-5;for(int c:{A,B})for(int a:{0,1})p.dir[c][a]=r()%2?1:-1;
  if(ty==0&&p.dir[A][1]!=0&&0)continue;auto fs=frames(p,A,B,3);auto f=fs[r()%fs.size()];int o=r()%2;St s[2];D U[2][2],q[2],P[2][2];int cc[2]={A,B};
  for(int t:{0,1}){q[t]=pow(u01(),1.5);s[t].s=r()%2?1:-1;s[t].k=min(25,int(26*sqrt(q[t])));auto&b=bins[s[t].k];if(q[t]<b.q.l||q[t]>b.q.h){t=-1;continue;}for(int a:{0,1})U[t][a]=FF(q[t])/2+(u01()<.5?.05:.7)*u01();
   for(int a:{0,1}){int e=elig(p,cc[t],s[t].s)==a?1:-1;P[t][a]=U[t][a]+e*q[t]*U[t][1-a]-(1+q[t]-hh(q[t]))/2;D wd=pow(10,-4+3.5*u01());s[t].U[a]={U[t][a]-wd*u01(),U[t][a]+wd*u01()};s[t].X[a]={-1,1};s[t].P[a]={P[t][a]-wd*u01(),P[t][a]+wd*u01()};}}
  // true projection in this frame with tile o as supplier
  int a=f.a,ra=1-a;D z0=f.f*s[o].s*q[o],z1=f.f*s[1-o].s*q[1-o];D adv1=f.k-f.m1[0]*U[0][a]-f.m1[1]*U[1][a],adv2=f.d-f.m2[0]*U[0][ra]-f.m2[1]*U[1][ra];
  if(f.k==0&&fabs(adv1)>K)continue;if(f.k==1&&adv1<0)continue;if(f.k==-1&&adv1>0)continue;if(f.d==0&&fabs(adv2)>K)continue;if(f.d==1&&adv2<0)continue;
  D sepn=adv1+z0*adv2-(hh(z0)+Hw(z1,z0))/2;if(sepn<=0||sepn>.3)continue;tested++;tight=min(tight,sepn);I x[6];bool ok=pairOK(p,f,o,cc[o],cc[1-o],s[o],s[1-o],x[0],x[1],x[2],x[3],x[4],x[5]);
  auto in=[](I i,D v){return i.l-1e-12<=v&&v<=i.h+1e-12;};if(!ok||!in(x[0],U[o][a])||!in(x[1],U[o][ra])||!in(x[2],P[o][a])||!in(x[3],U[1-o][a])||!in(x[4],U[1-o][ra])||!in(x[5],P[1-o][a])){lost++;if(lost<4)printf("LOST ty %d k %d d %d ok %d sep %g\n",ty,f.k,f.d,ok,sepn);}}
 printf("pair rule unit test: %ld separated pairs (closest %.1e), true position lost %ld times\n",tested,tight,lost);}
