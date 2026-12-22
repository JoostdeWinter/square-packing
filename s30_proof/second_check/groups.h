
// Second implementation of the narrow-group exclusion, written from the text of RankSpan.md.
// Double precision, every bound loosened by EPS=1e-10, far above rounding error.
#include <bits/stdc++.h>
using namespace std;using D=double;const D EPS=1e-10,K=sqrt(2.0)-1;
struct I{D l,h;bool bad()const{return l>h;}};
I neg(I a){return{-a.h,-a.l};}I sgn(int s,I a){return s>0?a:neg(a);}I add(I a,I b){return{a.l+b.l,a.h+b.h};}I sub(I a,I b){return{a.l-b.h,a.h-b.l};}
I mulp(I q,I b){return{min(q.l*b.l,q.h*b.l),max(q.l*b.h,q.h*b.h)};} // q>=0
void meet(I&a,I b){a.l=max(a.l,b.l-EPS);a.h=min(a.h,b.h+EPS);}
D hh(D t){return sqrt(1+t*t);}D ww(D t){return ((1+t)/hh(t)-1)/2;}D FF(D t){return t*t/(1+hh(t));}
struct Bin{I q,F,w,Fw,mw,pw;D cp,cm;}; // mw=(q-F)w, pw=(q+F)w, cp<=(1+q)/2h, cm<=(1-q)/2h
Bin mk(D a,D b){Bin x;x.q={a,b};x.F={FF(a),FF(b)};x.w={ww(a),ww(b)};x.Fw={FF(a)*ww(a),FF(b)*ww(b)};x.mw={(a-FF(a))*ww(a),(b-FF(b))*ww(b)};x.pw={(a+FF(a))*ww(a),(b+FF(b))*ww(b)};x.cp=(1+a)/(2*hh(a));x.cm=(1-b)/(2*hh(b));return x;}
vector<Bin> bins;void setbins(int n,D pw){bins.clear();for(int j=0;j<n;j++)bins.push_back(mk(pow(D(j)/n,pw),pow(D(j+1)/n,pw)));}
struct St{int s,k;I U[2],X[2],P[2];};
struct Prob{int dir[36][2]={};int rec[36],sl[36];vector<int>cell;map<pair<int,int>,int>mask;Prob(){fill(rec,rec+36,-1);fill(sl,sl+36,0);}};
int cx(int c,int a){return a?c/6:c%6;}int nb(int c,int a,int d){return c+(a?6*d:d);}
struct Tab{vector<St>t[36];D adv[36][2][2];}; // adv[c][a][e]: largest transverse offset against the frame, e=0 if frame's transverse axis points to c's vacancy
bool wallstart(const Prob&p,int c,int a){int x=cx(c,a);return p.dir[c][a]>0?x==0:x==5;}
int elig(const Prob&p,int c,int s){return p.dir[c][0]*p.dir[c][1]==s?0:1;}
void adverse(const Prob&p,Tab&T){D mx[36][2];for(int c:p.cell)for(int a:{0,1}){mx[c][a]=0;for(auto&z:T.t[c])mx[c][a]=max(mx[c][a],z.U[a].h);}
 for(int c:p.cell)for(int a:{0,1})for(int e:{0,1}){D m=0;for(int u=c;;u=nb(u,a,-p.dir[c][a])){bool against=(p.dir[u][1-a]==p.dir[c][1-a])==(e==1);if(against)m=max(m,mx[u][1-a]);if(wallstart(p,u,a))break;}T.adv[c][a][e]=m;}}
bool refine(const Prob&p,const Tab&T,int c,St&z){const Bin&b=bins[z.k];int e0=elig(p,c,z.s);for(int it=0;it<3;it++)for(int a:{0,1}){int r=1-a,e=e0==a?1:-1;D A=T.adv[c][a][e>0?0:1];
  meet(z.U[a],add(z.X[a],b.w));meet(z.X[a],sub(z.U[a],b.w));I qV=mulp(b.q,sgn(e,z.U[r]));I E=sub(qV,b.Fw);meet(E,sgn(e,add(mulp(b.q,z.X[r]),e>0?b.mw:b.pw)));
  z.X[a].l=max(z.X[a].l,min(0.,b.F.l-K*b.q.h-EPS));z.X[a].l=max(z.X[a].l,min(0.,b.F.l-A*b.q.h-qV.h-EPS));
  z.P[a].l=max(z.P[a].l,min(E.l,b.F.l*(1-b.w.h)-A*b.q.h)-EPS);meet(z.P[a],add(z.X[a],E));meet(z.X[a],sub(z.P[a],E));
  if(z.U[a].bad()||z.X[a].bad()||z.P[a].bad()||E.bad())return false;
  if(b.q.l>0){I n=sub(sgn(e,sub(z.P[a],z.X[a])),e>0?b.mw:b.pw);meet(z.X[r],{n.l/(n.l<0?b.q.l:b.q.h),n.h/(n.h<0?b.q.h:b.q.l)});if(z.X[r].bad())return false;}}return true;}
bool init(const Prob&p,Tab&T){for(int c:p.cell){T.t[c].clear();for(int a:{0,1})for(int e:{0,1})T.adv[c][a][e]=1;}
 for(int c:p.cell){for(int k=0;k<(int)bins.size();k++)for(int s:{1,-1}){if(p.sl[c]&&p.sl[c]!=s)continue;St z;z.s=s;z.k=k;for(int a:{0,1}){bool out=cx(c,a)==0||cx(c,a)==5;D top=out?1:K;z.U[a]={bins[k].F.l/2-EPS,top+EPS};z.X[a]={wallstart(p,c,a)?0:-K/2-EPS,top+EPS};z.P[a]={-3,3};}
   int e=elig(p,c,s);if(p.rec[c]>=0){if(p.rec[c]!=e)continue;z.P[e].h=EPS;z.X[e].h=EPS;}
   else{bool fav=true;for(int u=c;;u=nb(u,e,-p.dir[c][e])){if(p.dir[u][1-e]!=p.dir[c][1-e])fav=false;if(wallstart(p,u,e))break;}if(fav)z.P[e].l=0;}
   T.t[c].push_back(z);}}
 adverse(p,T);for(int c:p.cell){vector<St>o;for(auto z:T.t[c])if(refine(p,T,c,z))o.push_back(z);T.t[c]=o;if(o.empty())return false;}return true;}
// sup over the slope rectangle of the right side of (5) without k-1
D sup5(const Bin&u,const Bin&v,int sp,int sz,int m1u,int m1v,I vv,int d){I p=sgn(sp,u.q),z=sgn(sz,v.q);D c=d-(m1u*sp+m1v*sz)/2.0,best=-1e9;
 for(int side:{1,-1}){D M=side>0?m1v*sz/2.0-vv.l-(sz>0?v.cp:v.cm):m1v*sz/2.0-vv.h+(sz>0?v.cm:v.cp);
  auto f=[&](D x,D y){best=max(best,(c+M)*x-M*y);};for(D x:{p.l,p.h})for(D y:{z.l,z.h})if(side*(x-y)>=0)f(x,y);D lo=max(p.l,z.l),hi=min(p.h,z.h);if(lo<=hi){f(lo,lo);f(hi,hi);}}
 return best-(m1u<0?u.F.l:0)-(m1v<0?v.F.l:0);}
vector<vector<D>>rat[2];void prep(){int n=bins.size();for(int same:{0,1}){rat[same].assign(n,vector<D>(n));for(int i=0;i<n;i++)for(int j=0;j<n;j++){D m=9;for(D a:{bins[i].q.l,bins[i].q.h})for(D b:{bins[j].q.l,bins[j].q.h}){D t=same?atan(a)-atan(b):atan(a)+atan(b);m=min(m,cos(t)+fabs(sin(t)));}
   if(same&&!(bins[i].q.h<bins[j].q.l||bins[j].q.h<bins[i].q.l))m=1;rat[same][i][j]=m;}}}
struct Fr{int a,k,d,f,m1[2],m2[2];};
struct Hull{bool any=false;I U[2],P;void put(I u0,I u1,I p){if(!any){U[0]=u0;U[1]=u1;P=p;any=true;}else{for(auto x:{make_pair(&U[0],&u0),make_pair(&U[1],&u1),make_pair(&P,&p)}){x.first->l=min(x.first->l,x.second->l);x.first->h=max(x.first->h,x.second->h);}}}};
// tile i supplies the normal; returns false when impossible, else narrowed intervals
bool pairOK(const Prob&p,const Fr&f,int i,int ci,int cj,const St&u,const St&v,I&Uia,I&Uir,I&Pi,I&Uja,I&Ujr,I&Pj){int j=1-i,a=f.a,r=1-a;int sp=f.f*u.s,sz=f.f*v.s,m1=f.m1[i],n1=f.m1[j],m2=f.m2[i],n2=f.m2[j];const Bin&b=bins[u.k],&c=bins[v.k];
 if(sp<0&&(f.k<=0||(f.d&&m1>0&&n1>0)))return false;
 D Wd=(1+b.F.l)*(1+rat[u.s==v.s][u.k][v.k])/2;D L=f.k-sgn(m1,u.U[a]).l-sgn(n1,v.U[a]).l;if(f.k==0)L=min(L,K);D Q=sp*f.d-sgn(sp*m2,u.U[r]).l-sgn(sp*n2,v.U[r]).l;if(!f.d)Q=min(Q,K);D qQ=max(b.q.l*Q,b.q.h*Q);if(L+qQ<Wd-EPS)return false;
 D R=sup5(b,c,sp,sz,m1,n1,sgn(n2,v.U[r]),f.d)+f.k-1;I pu=sgn(m1,u.P[a]),pv=sgn(n1,v.P[a]);if(R<pu.l+pv.l-EPS)return false;
 auto cap=[](I x,int s,D t){if(s>0)x.h=min(x.h,t+EPS);else x.l=max(x.l,-t-EPS);return x;};
 Pi=cap(u.P[a],m1,R-pv.l);Pj=cap(v.P[a],n1,R-pu.l);D t=f.k+qQ-Wd;Uia=cap(u.U[a],m1,t-sgn(n1,v.U[a]).l);Uja=cap(v.U[a],n1,t-sgn(m1,u.U[a]).l);Uir=u.U[r];Ujr=v.U[r];
 D need=L-Wd,y=1e9;if(need<0)y=sp*f.d+need/b.q.h;else if(b.q.l>0)y=sp*f.d+need/b.q.l;if(y<1e8){Uir=cap(Uir,sp*m2,y-sgn(sp*n2,v.U[r]).l);Ujr=cap(Ujr,sp*n2,y-sgn(sp*m2,u.U[r]).l);}
 if(f.k==1&&f.d&&m2>0&&n2>0){if(m1>0&&n1<0&&p.rec[cj]==a&&u.X[a].l>=0){if(sp<0)return false;Uir.h=min(Uir.h,.5-c.cm+b.q.h*b.w.h/(1+hh(b.q.l))-v.U[r].l+EPS);}
  if(m1<0&&n1>0&&p.rec[ci]==a)Ujr.l=max(Ujr.l,.5+1.5*b.q.l/(1+hh(b.q.h))-EPS);}
 return !(Uia.bad()||Uja.bad()||Uir.bad()||Ujr.bad()||Pi.bad()||Pj.bad());}
vector<Fr> frames(const Prob&p,int A,int B,int mask){int n[2]={cx(B,0)-cx(A,0),cx(B,1)-cx(A,1)};vector<Fr>o;bool diag=n[0]&&n[1];for(int a:{0,1}){int r=1-a;if(diag&&!(mask>>a&1))continue;for(int eta:{1,-1}){if(n[a]&&!n[r]&&eta<0)continue;int e1=n[a]?eta*n[a]:eta,e2=n[r]?n[r]:1;Fr f;f.a=a;f.k=n[a]?eta:0;f.d=abs(n[r]);f.f=(a?-1:1)*e1*e2;f.m1[0]=e1*p.dir[A][a];f.m1[1]=-e1*p.dir[B][a];f.m2[0]=e2*p.dir[A][r];f.m2[1]=-e2*p.dir[B][r];if(diag&&eta<0&&(f.m2[0]>0||f.m2[1]>0))continue;o.push_back(f);}}return o;}
int edgeStep(const Prob&p,Tab&T,int A,int B,const vector<Fr>&fs){auto&ta=T.t[A];auto&tb=T.t[B];vector<array<Hull,2>>ha(ta.size()),hb(tb.size());
 for(size_t i=0;i<ta.size();i++)for(size_t j=0;j<tb.size();j++)for(auto&f:fs)for(int o:{0,1}){I x[6];bool ok=o==0?pairOK(p,f,0,A,B,ta[i],tb[j],x[0],x[1],x[2],x[3],x[4],x[5]):pairOK(p,f,1,B,A,tb[j],ta[i],x[3],x[4],x[5],x[0],x[1],x[2]);if(!ok)continue;ha[i][f.a].put(x[0],x[1],x[2]);hb[j][f.a].put(x[3],x[4],x[5]);}
 int ch=0;auto fin=[&](int c,vector<St>&t,vector<array<Hull,2>>&hl){vector<St>o;for(size_t i=0;i<t.size();i++){St z=t[i];auto&q=hl[i];if(!q[0].any&&!q[1].any){ch++;continue;}
   for(int a:{0,1}){I nu,np=z.P[a];bool first=true;for(int g:{0,1})if(q[g].any){I uu=q[g].U[a==g?0:1];if(first){nu=uu;first=false;}else{nu.l=min(nu.l,uu.l);nu.h=max(nu.h,uu.h);}}
     if(q[a].any&&!q[1-a].any)np=q[a].P;D before=(z.U[a].h-z.U[a].l)+(z.P[a].h-z.P[a].l);meet(z.U[a],nu);meet(z.P[a],np);if(before-(z.U[a].h-z.U[a].l)-(z.P[a].h-z.P[a].l)>1e-7)ch++;}
   if(refine(p,T,c,z))o.push_back(z);else ch++;}t=o;return !t.empty();};
 if(!fin(A,ta,ha)||!fin(B,tb,hb))return -1;return ch;}
int groups(const Prob&p,Tab&T){int ch=0;D mx[36][2],mn[36][2];for(int c:p.cell)for(int a:{0,1}){mx[c][a]=-9;mn[c][a]=9;for(auto&z:T.t[c])mx[c][a]=max(mx[c][a],z.U[a].h),mn[c][a]=min(mn[c][a],z.U[a].l);}adverse(p,T);
 for(int c:p.cell){D top[2]={9,9},bot[2]={-9,-9};for(int a:{0,1})for(int e:p.cell)if(e!=c&&cx(e,a)==cx(c,a)){if(p.dir[e][a]==p.dir[c][a]){top[a]=min(top[a],mx[e][a]+K);bot[a]=max(bot[a],mn[e][a]-K);}else top[a]=min(top[a],K-mn[e][a]);}
  vector<St>o;for(auto z:T.t[c]){for(int a:{0,1}){if(z.U[a].h>top[a]+1e-7||z.U[a].l<bot[a]-1e-7)ch++;meet(z.U[a],{bot[a],top[a]});}if(refine(p,T,c,z))o.push_back(z);else ch++;}T.t[c]=o;if(o.empty())return -1;}return ch;}
int chords(const Prob&p,Tab&T){int ch=0;for(int a:{0,1})for(int g=0;g<5;g++){vector<int>id[2];for(int c:p.cell)if(cx(c,a)==g||cx(c,a)==g+1)id[cx(c,a)-g].push_back(c);D lo[2][5],ub[2][5];int e[2][5];
  for(int s:{0,1})for(int i=0;i<5;i++){int c=id[s][i];e[s][i]=(s?-1:1)*p.dir[c][a];lo[s][i]=9;ub[s][i]=-9;for(auto&z:T.t[c]){D w=bins[z.k].w.h;lo[s][i]=min(lo[s][i],sgn(e[s][i],z.X[a]).l-(1-e[s][i])*w-2*w*w);}}
  int pm[5]={0,1,2,3,4};bool any=false;do{bool ok=true;for(int i=0;i<5&&ok;i++)ok=lo[0][i]+lo[1][pm[i]]<=EPS;if(!ok)continue;any=true;for(int i=0;i<5;i++){ub[0][i]=max(ub[0][i],-lo[1][pm[i]]);ub[1][pm[i]]=max(ub[1][pm[i]],-lo[0][i]);}}while(next_permutation(pm,pm+5));if(!any)return -1;
  for(int s:{0,1})for(int i=0;i<5;i++){int c=id[s][i];vector<St>o;for(auto z:T.t[c]){D w=bins[z.k].w.h,u=ub[s][i]+(1-e[s][i])*w+2*w*w;I x=sgn(e[s][i],z.X[a]);if(x.h>u+EPS){if(x.h>u+1e-7)ch++;x.h=u+EPS;z.X[a]=sgn(e[s][i],x);if(!refine(p,T,c,z)){ch++;continue;}}o.push_back(z);}T.t[c]=o;if(o.empty())return -1;}}return ch;}
struct Edge{int A,B;vector<Fr>f;};vector<Edge> edgesOf(const Prob&p){vector<Edge>o;for(int c:p.cell){for(int a:{0,1}){int e=nb(c,a,p.dir[c][a]);if(p.dir[e][0])o.push_back({c,e,frames(p,c,e,3)});}for(int d:{1,-1}){int x=c%6+1,y=c/6+d;if(x>5||y<0||y>5||!p.dir[y*6+x][0])continue;int e=y*6+x;auto it=p.mask.find({c,e});o.push_back({c,e,frames(p,c,e,it==p.mask.end()?3:it->second)});}}return o;}
D biggest(const Prob&p,const Tab&T){D m=0;for(int c:p.cell)for(auto&z:T.t[c])m=max(m,bins[z.k].q.h);return m;}
bool closes(const Prob&p,Tab&T,int rounds=40,bool useNinth=true){auto E=edgesOf(p);for(int r=0;r<rounds;r++){int a=chords(p,T);if(a<0)return true;int b=groups(p,T);if(b<0)return true;int c=a+b;for(auto&e:E){int t=edgeStep(p,T,e.A,e.B,e.f);if(t<0)return true;c+=t;}if(useNinth&&biggest(p,T)<=1./9+1e-12)return true;if(!c)break;}return false;}
