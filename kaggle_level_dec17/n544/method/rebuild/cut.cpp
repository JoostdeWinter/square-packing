#include <vector>
#include <iostream>
#include <cmath>
#include <algorithm>
#include <queue>
using namespace std;
struct Graph {
 struct Edge{int v,j;double c;};
 int N,s,t; vector<vector<Edge>> e; vector<int>b,dist;
 Graph(int n):N(n+2),s(n),t(n+1),e(N),b(N),dist(N){}
 void link(int i,int j,double c,double rev=0){
  e[i].push_back({j,(int)e[j].size(),c});
  e[j].push_back({i,(int)e[i].size()-1,rev});
 }
 bool bfs(){
  fill(dist.begin(),dist.end(),-1);
  dist[s]=0;
  queue<int> q;q.push(s);
  while(!q.empty()){
   int i=q.front();q.pop();
   for(auto a:e[i])if(a.c>1.e-15 && dist[a.v]<0){
    dist[a.v]=dist[i]+1;
    if(a.v==t)return true;
    q.push(a.v);
   }
  }
  return false;
 }
 double fwd(int i,double cap){
  if(i==t)return cap;
  for(int &j=b[i];j<(int)e[i].size();j++){
   auto &a=e[i][j];if(a.c<1.e-15||dist[a.v]!=dist[i]+1)continue;
   double f=fwd(a.v,min(cap,a.c));
   if(f>1.e-15){a.c-=f;e[a.v][a.j].c+=f;return f;}
  }
  return 0.;
 }
 void run(){
  while(bfs()){
   fill(b.begin(),b.end(),0);
   while(fwd(s,1.e9)>1.e-15){}
  }
 }
};
// Select from the union of two packings. Each cross-packing overlap has a
// penalty. Red/blue opposition makes this bipartite choice solvable by a cut.
extern "C" int mixpack(int n,int a,const double*reward,int m,const int*i,const int*j,const double*weights,signed char*res){
 Graph g(n);int count=0;
 for(int k=0;k<n;k++){
  double d=k<a?reward[k]:-reward[k];
  if(d>=0)g.link(g.s,k,d);else g.link(k,g.t,-d);
 }
 for(int r=0;r<m;r++)g.link(i[r],j[r],weights[r]);
 g.run();
 for(int k=0;k<n;k++){res[k]=(k<a)==(g.dist[k]>=0);count+=int(res[k]);}
 return count;
}
