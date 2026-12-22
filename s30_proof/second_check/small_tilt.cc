
// Second implementation of the slope <= 1/9 exclusion, written from the text of ProofNinth.md (sections 2-5).
// All quantities are upper bounds in units of T. Double precision, each bound raised by EPS=1e-10.
#include <bits/stdc++.h>
using namespace std;using D=double;const D EPS=1e-10,c0=5./6;
int cx(int c,int a){return a?c/6:c%6;}int nb(int c,int a,int d){return c+(a?6*d:d);}
struct Prob{int dir[36][2]={};vector<int>cell;vector<array<int,3>>sel;set<pair<int,int>>rec;map<int,int>sl;};
struct Chain{bool ord;int a,sg;vector<int>half[2];int needB=-1,needL=-1;};
struct Diag{int kind[2];Chain ch[2];array<int,4>e[2];};
bool start(const Prob&p,int c,int a){return p.dir[c][a]>0?cx(c,a)==0:cx(c,a)==5;}
vector<int> run(const Prob&p,int c,int a){vector<int>r{c};while(!start(p,r.back(),a))r.push_back(nb(r.back(),a,-p.dir[c][a]));reverse(r.begin(),r.end());return r;}
Chain mk(const Prob&p,int c,int o,int a,bool ord){Chain x;x.ord=ord;x.a=a;x.half[0]=run(p,c,a);x.half[1]=run(p,o,a);x.sg=(a?-1:1)*(cx(o,1-a)-cx(c,1-a))*(cx(o,a)-cx(c,a));assert(x.half[0].size()+x.half[1].size()==6);return x;}
bool fav(const Prob&p,const Chain&x,int side,int c){int tr=cx(x.half[1-side].back(),1-x.a)-cx(x.half[side].back(),1-x.a);return p.dir[c][1-x.a]==tr;}
struct St{D Z[36][2],X[36][2],U[36][2],Kk[36][2][2];}; // sign index 0:+1, 1:-1
int ix(int s){return s>0?0:1;}
struct Solver{const Prob&p;vector<Diag>dg;vector<Chain>base;long nodes=0;Solver(const Prob&q):p(q){}
 D drift(const St&t,int i,int j,int a)const{int r=1-a,ca=p.dir[i][a]*(a?-1:1);D vi=p.dir[i][r]*ca*t.U[i][r],vj=p.dir[j][r]*ca*t.U[j][r];return max(max(t.Z[i][0],t.Z[j][0])*(max(vj,0.)+max(-vi,0.)),max(t.Z[i][1],t.Z[j][1])*(max(-vj,0.)+max(vi,0.)))/9;}
 D lowcoef(const St&t,int c,int a)const{auto r=run(p,c,a);if(r.size()==1)return .469;D m[2]={0,0};for(int u:r){D&x=m[ix(p.dir[u][1-a])];x=max(x,t.U[u][1-a]);}return max(.002,min(.469,.496-(m[0]+m[1])/9-EPS));}
 D area(const St&t,const Chain&x)const{D tot=0;for(int s:{0,1}){vector<pair<D,D>>ev;auto&h=x.half[s];for(size_t i=0;i<h.size();i++){int c=h[i];if(fav(p,x,s,c))continue;D cut=9;for(size_t j=i+1;j<h.size();j++)cut=min(cut,t.Z[h[j]][ix(x.sg)]);if(i+1==h.size())cut=max(t.Z[x.half[0].back()][ix(x.sg)],t.Z[x.half[1].back()][ix(x.sg)]);D q=max(t.Z[c][0],t.Z[c][1]);ev.push_back({cut,x.ord?t.X[c][1-x.a]:t.U[c][1-x.a]+q*q/36});}
   vector<D>cu{0};for(auto&e:ev)cu.push_back(min(e.first,1.));sort(cu.begin(),cu.end());for(size_t k=1;k<cu.size();k++){D m=0;for(auto&e:ev)if(e.first>=cu[k])m=max(m,e.second);tot+=m*(cu[k]-cu[k-1]);}}return tot;}
 // returns true when contradictory
 bool round(St&t,const vector<Chain>&ch,const vector<array<int,4>>&ed,D&moved){auto lowr=[&](D&x,D v){v=max(v,0.)+EPS;if(v<x){moved+=x-v;x=v;}};D Q[36],Y[36][2];for(int c:p.cell)Q[c]=max(t.Z[c][0],t.Z[c][1]);
  auto kk=[&](int c,int a){return p.dir[c][a]>0?5-cx(c,a):cx(c,a);};
  for(int c:p.cell)for(int a:{0,1}){lowr(t.U[c][a],min(1.05*kk(c,a)-.469,t.X[c][a]+Q[c]/2));Y[c][a]=start(p,c,a)?0:.498*Q[c];}
  for(int k=5;k>1;k--)for(int c:p.cell)for(int a:{0,1})if(kk(c,a)==k){int j=nb(c,a,p.dir[c][a]);if(p.dir[j][0])Y[j][a]=min(Y[j][a],Y[c][a]+drift(t,c,j,a)+EPS);}
  for(int c:p.cell)for(int a:{0,1}){D m=0;for(int u:p.cell)if(cx(u,a)==cx(c,a)+p.dir[c][a])m=max(m,p.dir[u][a]==p.dir[c][a]?t.X[u][a]+Q[u]:Y[u][a]+Q[u]*Q[u]/18);lowr(t.X[c][a],m+Q[c]*Q[c]/18);
    int j=nb(c,a,p.dir[c][a]);if(p.dir[j][0]){D d=drift(t,c,j,a);lowr(t.X[c][a],t.X[j][a]+d);for(int s:{0,1})lowr(t.Kk[c][a][s],t.Kk[j][a][s]+d);}
    for(int s:{0,1})lowr(t.X[c][a],t.Kk[c][a][s]);for(int s:{0,1}){lowr(t.Kk[c][a][s],t.X[c][a]+c0*t.Z[c][1-s]);lowr(t.Z[c][1-s],(t.Kk[c][a][s]+Y[c][a])/c0);}}
  for(auto&e:ed)lowr(t.Kk[e[0]][e[2]][ix(e[3])],t.Kk[e[1]][e[2]][ix(-e[3])]+drift(t,e[0],e[1],e[2])+.076*Q[e[0]]+.212*Q[e[1]]);
  for(auto&x:ch){if(x.needB>=0){D f=lowcoef(t,x.needB,x.a),g=lowcoef(t,x.needL,x.a);if(t.U[x.needL][x.a]/9>.49||min(f,g)<=.028||4*(f-.028)*(g-.028)<=(.528-f)*(.528-f))continue;}
   D R=area(t,x);if(R==0)return true;D span=0;for(int s:{0,1}){D m[2]={0,0};for(int c:x.half[s]){D&y=m[ix(p.dir[c][1-x.a])];y=max(y,t.U[c][1-x.a]);}span=max(span,m[0]+m[1]);}D gam=.753-min(.525,span/9+EPS),C=R/(9*gam)+EPS;int sg=ix(x.sg),op=1-sg;
   for(int s:{0,1}){auto&h=x.half[s];int n=h.size();for(int i=0;i<n;i++){int c=h[i];lowr(t.Z[c][op],C);lowr(t.X[c][x.a],R/9);lowr(t.Kk[c][x.a][sg],c0*C);D lim,yz=Y[c][1-x.a]*t.Z[c][sg];
     if(!x.ord)lim=sqrt((R+yz)/.442);else if(i==n-1){D b=n>1&&!fav(p,x,s,h[n-2])?t.Z[h[n-2]][sg]:0;lim=sqrt((R+b*b/2+yz)/.442);}else if(i==n-2&&!fav(p,x,s,c))lim=t.Z[h[n-1]][sg];else lim=sqrt(R/.49);
     lowr(t.Z[c][sg],lim+C);}}}
  D top=0;for(int c:p.cell)top=max({top,t.Z[c][0],t.Z[c][1]});return top<1-1e-7;}
 bool solve(St t,vector<Chain>ch,vector<array<int,4>>ed,set<int>left,int depth){if(++nodes>4000)return false;for(int r=0;r<60;r++){D mv=0;if(round(t,ch,ed,mv))return true;if(mv<1e-6)break;}
  if(depth>9)return false;int best=-1;D bs=0;for(int i:left){D worst=1e9;for(int o:{0,1}){St u=t;D mv=0,m2=0;auto c2=ch;auto e2=ed;if(dg[i].kind[o])e2.push_back(dg[i].e[o]);else c2.push_back(dg[i].ch[o]);bool done=round(u,c2,e2,mv)||round(u,c2,e2,m2);worst=min(worst,done?1e6:mv+m2);}if(worst>bs){bs=worst;best=i;}}
  if(best<0||bs<1e-6)return false;left.erase(best);for(int o:{0,1}){auto c2=ch;auto e2=ed;if(dg[best].kind[o])e2.push_back(dg[best].e[o]);else c2.push_back(dg[best].ch[o]);if(!solve(t,c2,e2,left,depth+1))return false;}return true;}
 bool go(){for(auto&s:p.sel)base.push_back(mk(p,s[0],s[1],s[2],true));
  for(auto&rb:p.rec){int Bc=rb.first,a=rb.second,r=1-a,dx=p.dir[Bc][a],dy=p.dir[Bc][r];int u0=cx(Bc,a)-dx,v0=cx(Bc,r)+dy;if(u0<0||u0>5||v0<0||v0>5)continue;int d=a==0?v0*6+u0:u0*6+v0;if(!p.dir[d][0]||p.dir[d][a]!=dx||p.dir[d][r]!=-dy)continue;bool ok=true;for(int u:run(p,d,a))ok&=p.dir[u][r]==-dy;if(!ok)continue;Chain x=mk(p,Bc,d,r,false);x.needB=Bc;x.needL=d;base.push_back(x);}
  for(int c:p.cell)for(int dy:{1,-1}){int x=c%6+1,y=c/6+dy;if(x>5||y<0||y>5)continue;int o=y*6+x;if(!p.dir[o][0])continue;Diag g;int real=0,used=0;for(int a:{0,1}){int st=a?dy:1,s=dy*(a?-1:1);bool h=p.dir[c][a]==st,k=p.dir[o][a]==-st;if(h&&k){g.kind[a]=0;g.ch[a]=mk(p,c,o,a,false);used++;}else if(h){g.kind[a]=1;g.e[a]={c,o,a,s};used++;real++;}else if(k){g.kind[a]=1;g.e[a]={o,c,a,s};used++;real++;}}if(used==2&&real)dg.push_back(g);}
  St t;for(int c:p.cell)for(int a:{0,1}){t.Z[c][a]=1;t.X[c][a]=5;t.U[c][a]=5;for(int s:{0,1})t.Kk[c][a][s]=6;}for(auto&z:p.sl)t.Z[z.first][ix(-z.second)]=0;for(auto&r:p.rec)t.X[r.first][r.second]=0;
  set<int>l;for(size_t i=0;i<dg.size();i++)l.insert(i);return solve(t,base,{},l,0);}};
int main(int c,char**v){int part=atoi(v[1]),of=atoi(v[2]);string w;int n,idx=0,done=0,un=0,spl=0;long mx=0;auto t0=clock();while(cin>>w>>n){Prob p;for(int y=0;y<6;y++)for(int x=0;x<6;x++){int r=w[y]-'0',q=w.find(char('0'+x));if(x!=r){p.cell.push_back(y*6+x);p.dir[y*6+x][0]=x<r?1:-1;p.dir[y*6+x][1]=y<q?1:-1;}}
  for(int i=0,a,b,m;i<n;i++){cin>>a>>b>>m;p.sel.push_back({a,b,m});}int m;cin>>m;for(int i=0,a,b;i<m;i++){cin>>a>>b;p.rec.insert({a,b});}cin>>m;for(int i=0,a,b;i<m;i++){cin>>a>>b;p.sl[a]=b;}if(idx++%of!=part)continue;done++;Solver s(p);bool ok=s.go();if(!ok){un++;printf("OPEN %s nodes %ld\n",w.c_str(),s.nodes);}spl+=s.nodes>1;mx=max(mx,s.nodes);}
 printf("part %d: %d cases, %d needed splits, largest tree %ld, OPEN %d, cpu %.0f s\n",part,done,spl,mx,un,double(clock()-t0)/CLOCKS_PER_SEC);}
