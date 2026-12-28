#include "eng.h"
#include <cassert>
constexpr int v=45;
constexpr U allmarks=(1ULL<<45)-1;
using Arc=unsigned long long;
bool aug(int i,U*G,int*used,U&seen){
 for(U x=G[i]&~seen;x;x&=x-1){int j=__builtin_ctzll(x);seen|=1ULL<<j;if(used[j]<0||aug(used[j],G,used,seen)){used[j]=i;return true;}}
 return false;
}
int support(U S,U*G,int &count,int &fixed){
 int used[v];fill(used,used+v,-1);int nb=0;
 for(U a=S;a;a&=a-1){int i=__builtin_ctzll(a);U seen=0;nb+=aug(i,G,used,seen);}
 if(nb==41){
 int cnt=0,ones=0;U R[v]={};for(int j=0;j<v;j++)if(used[j]>=0)R[j]=G[used[j]];
 for(int j=0;j<v;j++)for(int k=0;k<v;k++)if(R[k]>>j&1)R[k]|=R[j];
 for(int j=0;j<v;j++)if(used[j]>=0){int i=used[j];U edges=0;for(U x=G[i];x;x&=x-1)if(R[__builtin_ctzll(x)]>>j&1)edges|=x&-x;
 G[i]=edges;cnt+=__builtin_popcountll(edges);if((edges&(edges-1))==0){ones++;}}
 count=cnt;fixed=ones;}
 return nb;
}
bool compat(const Zone &a,const Zone&b){
 for(int i=0;i<a.n;i++){int j=(i+1)%a.n;
 D dx=(D)a.x[j]-a.x[i],dy=(D)a.y[j]-a.y[i];bool yes=false;
 for(int k=0;k<b.n;k++)if(dx*((D)b.y[k]-a.y[i])>=dy*((D)b.x[k]-a.x[i])){yes=true;break;}
 if(!yes)return false;}
 return true;
}
bool clip(Zone&b,const Zone&a){
 if(!compat(a,b)||!compat(b,a))return false;
 Rule r;for(int u=0;u<8;u++){r.dx[u]=r.dy[u]=0;r.t[u]=INF;}
 for(int i=0;i<a.n;i++){int j=(i+1)%a.n;
 D dx=(D)a.x[j]-a.x[i],dy=(D)a.y[j]-a.y[i];bool done=false;
 r.dx[0]=-dy;r.dy[0]=dx;r.t[0]=dx*a.y[i]-dy*a.x[i];
 if(cut8(b,r,1e-4,done)==2)return false;
 }return true;
}
Board makeBoard(U S){
 Board s(v);for(int i=0;i<v;i++){auto&o=s[i];for(int j=0;j<J;j++)o.g[j]=-INF;for(int a=0;a<K;a++)o.hint[a]=-1;o.news=1;}
 return s;
}
#include <stdexcept>
#include <set>
#include <ctime>
static const U central[]={0x8101100,0x8109000,0x4501000,0x4010102000,0x1101040000,0x4000504000};
static const U other[]={0x4401200,0x4009200};
static const U extra[]={0x108021000,0x1100440000,0x1140040000,0x140440000,0x4009100,
    0x402080400,0x4200104000,0x4208004000,0x80030040,0x8005100,
    0x800d000,0x802080200,0x81000840,0x8160000,0x8401100,
    0x8401200,0x8405000,0x9120000,0xa0a0000,0xc060000};
void require(bool b,const char*s){if(!b)throw runtime_error(s);}
U reflect(U h,int a,int b){
    U r=0;
    for(U bits=h;bits;bits&=bits-1){
        int i=__builtin_ctzll(bits);
        for(int j=0;j<N;++j)if(a*MX[i]==MX[j]&&b*MY[i]==MY[j])r|=1ULL<<j;
    }
    require(__builtin_popcountll(r)==4,"not a reflected 4-hole mask");
    return r;
}
void audit(){
    require(N==v&&WALL==13853400&&OWN==1977600,"setup");
    set<U>seen;
    for(auto fam:{vector<U>(central,central+6),vector<U>(other,other+2),vector<U>(extra,extra+20)})
        for(auto h:fam){
            require((h&~allmarks)==0&&__builtin_popcountll(h)==4,"mask range");
            U c=h;
            for(int a:{-1,1})for(int b:{-1,1})c=min(c,reflect(h,a,b));
            require(seen.insert(c).second,"duplicate mask");
        }
}
map<U,Board>cache;
const Board& root(U h){
    auto it=cache.find(h);if(it!=cache.end())return it->second;
    Board a;U s=allmarks^h;
    ACC=1e-4;MINNEWS=1e-3;TOL=3e-4;
    if(!start(s,a)||!prop(s,a,4000))a.clear();
    // Refresh all angle-specific rules as in the serialized reader.
    for(auto&o:a)if(!o.z.empty())for(auto&z:o.z.mut()){
        z.live=0;
        for(size_t p=0;p<z.b->r.size();p++)
            if(z.b->peer[p]<0||bool(s>>z.b->peer[p]&1)==bool(z.b->ban[p]))z.live|=1u<<p;
        z.ar=area(z.x,z.y,z.n);z.partner=-1;z.fresh=0;
    }
    return cache.emplace(h,move(a)).first->second;
}
Board turned(const Board&source,int dir){
    Board b=source;
    for(auto&o:b)if(!o.z.empty()){
        for(auto&z:o.z.mut())for(int k=0;k<z.n;++k){
            float q=z.x[k];z.x[k]=-dir*z.y[k];z.y[k]=dir*q;
        }
        box(o);
    }
    return b;
}
Board intersect(U S,const Board&a,const Board&b){
 Board t=makeBoard(S);
 for(U m=S;m;m&=m-1){int i=__builtin_ctzll(m);auto&v0=a[i];auto&zv=t[i].z.mut();
 for(int j=0;j<v;j++){const auto&w=b[j];if(w.z.empty()||v0.hx<w.lx||v0.lx>w.hx||v0.hy<w.ly||v0.ly>w.hy)continue;
 const Zone*Z[K]={};for(auto&z:w.z) Z[z.bin]=&z;
 for(auto&z:v0.z){auto*y=Z[z.bin];if(!y)continue;
 Zone x=z;x.partner=j;x.fresh=1;
 if(clip(x,*y))zv.push_back(x);}}
 box(t[i]);}
 return t;
}
int cgraph(U S,Board&s,U*G,int&n,int&o){
 for(int i=0;i<v;i++){G[i]=0;for(auto&z:s[i].z)G[i]|=1ULL<<z.partner;}
 if(support(S,G,n,o)!=41)return -1;
 int cuts=0;
 for(U m=S;m;m&=m-1){int i=__builtin_ctzll(m);Sq&p=s[i];U X=0;for(auto&z:p.z)X|=1ULL<<z.partner;if(G[i]==X)continue;
 auto&zs=p.z.mut();auto it=remove_if(zs.begin(),zs.end(),[&](const Zone&z){return !(1ULL<<z.partner&G[i]);});
 zs.erase(it,zs.end());box(p);p.news=1;cuts++;}
 return cuts;
}
void printBoard(U S,Board&s,string file){
 FILE*g=fopen(file.c_str(),"w");require(g!=nullptr,"open leaf");
 for(int i=0;i<45;i++){auto&o=s[i];if(o.z.empty())continue;int best=0,at=0,run=0; bool us[192]={};U P=0;
 for(auto&z:o.z){us[z.bin]=1;P|=1ULL<<z.partner;}
 for(int u=0;u<384;u++){if(!us[u%192]){run++;if(run>best&&run<=192){best=run;at=u%192;}} else run=0;}
 int lo=(at+1)%192,hi=lo+192-best;if(hi>192&&lo+hi>192){lo-=192;hi-=192;}
 fprintf(g,"%d %.0f %.0f %.0f %.0f %d %d %zu ",i,o.lx,o.hx,o.ly,o.hy,lo,hi,o.z.size());
 for(U p=P;p;p&=p-1)fprintf(g,"%d,",__builtin_ctzll(p));fprintf(g,"\n");}
 require(fclose(g)==0,"write leaf");
}
double stamp(){return (double)clock()/CLOCKS_PER_SEC;}

int splitDepth=12;
long nodes=0,leaves=0;

void narrowBranch(U S,Board&s,int depth,const string &path){
  // When orientation is disconnected by a large gap, split into the two components.
  // Optional cap on depth only affects how many surviving leaves must be proved later.
  nodes++;
  if(depth>0){
    int best=2,idx=-1,k1=-1,k2=-1;
    for(U m=S;m;m&=m-1){int i=__builtin_ctzll(m);bool us[K]={};for(auto&z:s[i].z)us[z.bin]=true;
      vector<pair<int,int>> gaps;
      for(int k=0;k<K;k++)if(us[k]&&!us[(k+1)%K]){
        int j=k+1;while(!us[j%K])j++;
        gaps.emplace_back(j-k-1,(k+1)%K);
      }
      sort(gaps.rbegin(),gaps.rend());
      if(gaps.size()>1&&gaps[1].first>best){
        best=gaps[1].first;idx=i;k1=min(gaps[0].second,gaps[1].second);k2=max(gaps[0].second,gaps[1].second);
      }
    }
    if(idx>=0){
      printf("split %s at %d [%d,%d) gap %d\n",path.c_str(),idx,k1,k2,best);
      Split p{idx,4,1000*k1+k2};
      for(int k=0;k<2;k++){
        Board h=s;
        if(!part(p,k,h)||!prop(S,h,1500)){printf("closed %s%d\n",path.c_str(),k);continue;}
        narrowBranch(S,h,depth-1,path+char('0'+k));
      }
      return;
    }
  }
  leaves++;
  printBoard(S,s,path+".txt");
  if(getenv("ZONES")){
   FILE*f=fopen((path+".zones").c_str(),"wb");require(f!=nullptr,"open geometry");
   for(int i=0;i<45;i++)for(auto&z:s[i].z){int tuple[3]={i,z.bin,z.n};fwrite(tuple,4,3,f);fwrite(z.x,4,z.n,f);fwrite(z.y,4,z.n,f);}require(fclose(f)==0,"write geometry");
  }
  
  printf("leaf %s\n",path.c_str());
}
bool emit=false;
int attempts=0,unresolved=0;
void check(U x,U y,int dir){
    ++attempts;
    U S=allmarks^x;
    const auto&a=root(x);const auto&b=root(y);
    auto report=[&](const char*result,int r,int edges){
        printf("%llx %llx %2d %s %d %d\n",x,y,dir,result,r,edges);
    };
    if(a.empty()||b.empty())return report("SINGLE",0,0);
    MINNEWS=.02;TOL=.002;ACC=.001;
    Board s=intersect(S,a,turned(b,dir));
    U G[v];int edges=0,fixed=0;
    for(int round=0;round<=6;round++){
        int cuts=cgraph(S,s,G,edges,fixed);
        if(cuts<0)return report("MATCH",round,0);
        if(round>0&&cuts==0)break;
        if(round==6)break;
        if(!prop(S,s,800))return report("EMPTY",round+1,edges);
    }
    ++unresolved;
    report("OPEN",0,edges);
    if(emit){
        if(fixed!=41)printf("ambiguous %llx %llx %d\n",x,y,dir);
        char path[128];snprintf(path,sizeof(path),"mix%llx_%llx_%d_",x,y,dir);
        narrowBranch(S,s,splitDepth,path);
    }
}
void paircheck(U a,U b){
    for(int sign:{1,-1})for(int t:{1,-1})check(a,reflect(b,sign,1),t);
}
namespace second{
int option(const char*key,int val){return getenv(key)?atoi(getenv(key)):val;}
constexpr int keep=1,gap=2,depth=8;
int nodes,unresolved; double startTime;
void save(U S,Board&s,const string &path){
  ++unresolved; double w=0;
  for(U x=S;x;x&=x-1){const auto&u=s[__builtin_ctzll(x)];w+=(u.hx-u.lx+u.hy-u.ly)/ONE;}
  printf("leaf %s %.6g\n",path.c_str(),w/82);
  if(!keep)return;
  printBoard(S,s,path+".txt");
  FILE*f=fopen((path+".remain").c_str(),"wb");if(!f)exit(1);
  for(int i=0;i<45;i++)for(auto&z:s[i].z){int tuple[4]={i,z.bin,z.n,z.partner};fwrite(tuple,4,4,f);fwrite(z.x,4,z.n,f);fwrite(z.y,4,z.n,f);}
  if(fclose(f))exit(1);
}
bool maskPart(int i,int p,int side,Board&s){
  auto&u=s[i];auto&z=u.z.mut();auto it=remove_if(z.begin(),z.end(),[&](const Zone&q){return (q.partner==p)==(side==1);});
  z.erase(it,z.end());if(z.empty())return false;
  box(u);u.news=1;return true;
}
bool propagate(U S,Board&s,int rounds,int &fixed){
  U G[v];int edges=0;int changes=cgraph(S,s,G,edges,fixed);
  if(changes<0)return false;
  for(int r=0;r<6;r++){
    if(!prop(S,s,rounds))return false;
    changes=cgraph(S,s,G,edges,fixed);if(changes<=0)return changes==0;
  }
  return true;
}
Split candidate(U S,const Board&s,int fixed){
  if(fixed<41){
    double best=1e100; Split out{-1,5,0};
    for(U x=S;x;x&=x-1){
      int i=__builtin_ctzll(x);const auto&u=s[i];double weight[45]={};
      double a=total(u);for(auto&z:u.z)weight[z.partner]+=z.ar;
      for(int j=0;j<45;j++)if(weight[j]>0&&weight[j]<a){
        double cost=fabs(weight[j]/a-.5);if(cost<best){best=cost;out={i,5,j};}}
    }
    if(out.i>=0)return out;
  }
  int best=gap; Split out{-1,4,0};
  for(U x=S;x;x&=x-1){
    int i=__builtin_ctzll(x); bool us[K]={}; for(auto&z:s[i].z)us[z.bin]=true;
    vector<pair<int,int>> gaps;
    for(int k=0;k<K;k++)if(us[k]&&!us[(k+1)%K]){
      int j=k+1;while(!us[j%K])j++;
      gaps.emplace_back(j-k-1,(k+1)%K);
    }
    sort(gaps.rbegin(),gaps.rend());
    if(gaps.size()>1&&gaps[1].first>best){
      best=gaps[1].first;
      int k1=min(gaps[0].second,gaps[1].second),k2=max(gaps[0].second,gaps[1].second);
      out={i,4,1000*k1+k2};
    }
  }
  return out;
}
void branch(U S,Board&s,int left,int fixed,const string&path,int ext){
  ++nodes;
  if(left<=0){save(S,s,path);return;}
  auto p=candidate(S,s,fixed);
  if(p.i<0){save(S,s,path);return;}
  printf("split %s %d %d %lld\n",path.c_str(),p.i,p.ax,p.t);fflush(stdout);
  for(int side=0;side<2;side++){
    Board h=s;
    if(!(p.ax==5?maskPart(p.i,p.t,side,h):part(p,side,h)))continue;
    int fixed=0;
    if(propagate(S,h,1000,fixed))branch(S,h,left-1,fixed,path+char('0'+side),ext);
  }
}

void test(U x,U y,int dir){
    char label[128];snprintf(label,sizeof(label),"joint%llx_%llx_%d_",x,y,dir);
    U S=allmarks^x;
    const auto&a=root(x);const auto&b=root(y);
    MINNEWS=.02;TOL=.002;ACC=.001;
    nodes=unresolved=0;
    if(!a.empty()&&!b.empty()){
       Board s=intersect(S,a,turned(b,dir));
       int fixed=0;
       if(propagate(S,s,800,fixed))branch(S,s,depth,fixed,label,0);
    }
    printf("final %llx %llx %d %d %d\n",x,y,dir,nodes,unresolved);
}
}
int main(){
    setvbuf(stdout,nullptr,_IONBF,0);
    require(setup("m41.txt",6.9267,.4944),"bad setup");
    audit();
    emit=true;
    U a,b;int sign,mode,cnt=0;
    while(scanf("%d%llx%llx%d",&mode,&a,&b,&sign)==4){
        require(abs(sign)==1&&(mode==0||mode==1),"sign or mode");
        if(mode)second::test(a,b,sign);else check(a,b,sign);
        if(++cnt%100==0)fprintf(stderr,"# pairs %d roots %zu CPU %.3f\n",cnt,cache.size(),stamp());
    }
    fprintf(stderr,"# pairs %d roots %zu CPU %.3f\n",cnt,cache.size(),stamp());
    return 0;
}
