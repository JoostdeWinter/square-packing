// Follow the branches of the search that contain a real packing.
// No rule may remove the true center of a tile. Built by run.py against the solvers in proof/.
#define main solver_entry
#ifdef VIEWS
#define RANK_SPAN 1
#include "sight.cc"
#elif defined(EXTRA)
#include "direct.cc"
#else
#include "plus.cc"
#endif
#undef main
#include <random>
#include <map>
mt19937_64 gen(4242);
struct Ax{ll c,s,d;};
Pt loc[N];Ax ang[N];vector<int> bins[N]; map<string,ll> used; ll deepest=0,cutsMade=0,closedOther=0,paths=0; int trial=0;
[[noreturn]] void bad(const char*w){cout<<"LOST A REAL PACKING: "<<w<<" trial "<<trial<<" mode "<<searchMode<<endl;exit(3);}
bool inside(const Poly&p,Pt x){if(p.empty())return false;auto b=bbox(p);if(x.x<b.x0||x.x>b.x1||x.y<b.y0||x.y>b.y1)return false;
 for(size_t j=0;j<p.size();j++){Pt a=p[j],v=p[(j+1)%p.size()];if(det(v-a,x-a)<0)return false;}return true;}
bool has(Layer&s){each(i,mask)for(int k:bins[i])if(!inside(s.t[i]->p[k],loc[i]))return false;return true;}
wide ab(wide x){return x<0?-x:x;}
// axes (0 = mostly horizontal normal) on which i and j are strictly separated
int sepAxes(int i,int j){int r=0;Pt w=loc[i]-loc[j];for(int t:{0,1}){Ax a=ang[t?j:i],b=ang[t?i:j];
 for(int q=0;q<2;q++){wide h=ab(wide(a.c)*b.c+wide(a.s)*b.s)+ab(wide(a.c)*b.s-wide(a.s)*b.c);
  if(2*ab(wide(a.c)*w.x+wide(a.s)*w.y)*b.d>wide(D)*(wide(a.d)*b.d+h)){if(llabs(a.c)>=llabs(a.s))r|=1;if(llabs(a.s)>=llabs(a.c))r|=2;}
  ll c=a.c;a.c=-a.s;a.s=c;}}return r;}
struct Count{ll e,b,l;};
#define RULE(name,closed,s) {used[name]++; if(closed)bad(name " closes"); if(!has(s))bad(name " removes it");}
void go(int d){
 auto&par=space[d];deepest=max<ll>(deepest,d);if(!has(par))bad("entry");
 if(d>=54)return;
 #ifdef VIEWS
 RULE("four views",quad::filter(par,d),par)
 #endif
 if(d>0&&(searchMode&16)&&d%3==0)RULE("reduce",reduce(par,mask,4),par)
 if(B==64&&d>=3){bits todo=0;
  RULE("arm",armPass(par,todo),par)
  if(searchMode&8192)RULE("slab",slabs::visit(par,todo),par)
  #ifdef EXTRA
  if(searchMode&2097152){RULE("hall x",markband::hall(par,0,todo),par) RULE("hall y",markband::hall(par,1,todo),par)}
  #endif
  if(todo)RULE("reduce",reduce(par,todo,2),par)
 }
 if((searchMode&16384)&&d>=3)RULE("chain",signpath::Check{}.check(par),par)
 #if defined(EXTRA)||defined(VIEWS)
 static bends::Solver jobs[100];auto&solver=jobs[d];solver=bends::Solver{};
 if(d>=3){bits todo=0;RULE("profile",solver.check(par,todo),par) if(todo)RULE("reduce",reduce(par,todo,3),par)}
 #endif
 Target tar=linePick(par);
 if(tar.axis<0||tar.loss>((searchMode&1024)?2.17:1.75)){RULE("reduce",reduce(par,mask,5),par) tar=linePick(par);}
 bool refine=(d>=5&&(d%3==2||d>=(B==56?13:14)||tar.axis<0||tar.loss>2.55));
 if(refine&&(searchMode&256)){RULE("fine",fine::tighten(par,B==56?(d>=11?15:9):(d>=11?31:14),d>=11?(B==56?8:7):4),par) RULE("reduce",reduce(par,mask,6),par) tar=linePick(par);}
 bool wantBis=(searchMode&512)&&(d>=14||tar.axis<0||tar.loss>2.45); if(gen()%3==0)wantBis=!wantBis||tar.axis<0;
 if(wantBis){
  #ifdef EXTRA
  if(d>=3&&par.nsplit<8&&(searchMode&1048576)){int i=-1,j=-1;if(solver.choose(i,j)){int ok=sepAxes(i,j);if(!ok)bad("no axis");int a=ok==3?gen()%2:ok-1;
   auto&ch=space[d+1];ch.start(par.t);ch.inherit(par);ch.denied[1-a][i]|=bit(j);ch.denied[1-a][j]|=bit(i);ch.nsplit++;bits todo=0;
   RULE("axis choice",axischoice::trim(ch,i,j,a,todo)||axischoice::trim(ch,j,i,a,todo),ch) RULE("reduce",reduce(ch,todo|bit(i)|bit(j),rounds),ch) go(d+1);return;}}
  #endif
  double hi0=0;int best=-1,kind=-1,v=0;each(i,mask){auto&t=*par.t[i];for(int ax=0;ax<2;ax++){int l=ax?t.total.y0:t.total.x0,u=ax?t.total.y1:t.total.x1;if(u-l>hi0){hi0=u-l;best=i;kind=ax*2;v=(l+u)/2;}}}
  if(best>=0&&hi0>1000){
   #ifdef VIEWS
   if((searchMode&16777216)&&d>=12){lookahead::pick(par,best,kind,v);if(!has(par))bad("lookahead");}
   #endif
   bool any=false;int first=gen()%2;for(int q=0;q<2&&!any;q++){int b=q^first;auto&ch=space[d+1];ch.start(par.t);
    #ifdef EXTRA
    ch.inherit(par);
    #endif
    ch.cut({best,kind,v},b);if(!has(ch))continue;any=true;used["bisection"]++;RULE("reduce",reduce(ch,bit(best),rounds),ch) go(d+1);}
   if(!any)bad("bisection cover");return;}
  if(tar.axis<0)return;
 }
 if(tar.axis<0||tar.loss>4.0){return;}
 bits touched=0;
 for(int c=0;c<6;c++){auto rr=tar.rank[(searchMode&4)?5-c:c];int i=rr.i;if(rr.val==0)continue;
  int opt[3],no=0;for(int side:{-1,1}){auto&ch=space[d+1];ch.start(par.t);bandCut(ch,i,tar.axis,tar.v,side);if(has(ch))opt[no++]=side;}
  {auto&ch=space[d+1];ch.start(par.t);bandCut(ch,i,tar.axis,tar.v,0);if(has(ch))opt[no++]=0;}
  if(!no)bad("line branch cover");int side=opt[gen()%no];used["line branch"]++;
  if(side){auto&ch=space[d+1];ch.start(par.t);
   #ifdef EXTRA
   ch.inherit(par);
   #endif
   bandCut(ch,i,tar.axis,tar.v,side);RULE("reduce",reduce(ch,touched|bit(i),rounds),ch) go(d+1);return;}
  if(bandCut(par,i,tar.axis,tar.v,0))touched|=bit(i);
  if((searchMode&8)&&touched){RULE("reduce",reduce(par,touched,2),par) touched=0;}
 }
 bad("six central chords");
}
int nearest(Pt x,Ax a){ll sm=INF;int id=-1;for(int i=0;i<N;i++){auto p=x-mark[i];ll d=max(llabs(a.c*p.x+a.s*p.y),llabs(a.c*p.y-a.s*p.x));if(d<sm){sm=d;id=i;}}if(sm>D/2*a.d)bad("covering lemma");return id;}
int main(int argc,char**argv){
 vector<int> modes;for(int i=2;i<argc;i++)modes.push_back(stoi(argv[i]));double limit=stod(argv[1]);
 #ifdef EXTRA
 markband::enabled=true;
 #endif
 gap=0;init();armInit();slabs::init();signpath::init();
 #if defined(EXTRA)||defined(VIEWS)
 bends::setup();
 #endif
 #ifdef EXTRA
 axischoice::init();markband::prep();
 #endif
 rounds=6;rootRounds=13;int n;auto t0=clock();vector<bits> oldMasks;
 while(cin>>n){vector<Pt>P(n);vector<Ax>A(n);vector<ll>J(n);for(int i=0;i<n;i++){ll g;cin>>P[i].x>>P[i].y>>J[i]>>g;A[i]={g*g-J[i]*J[i],2*g*J[i],g*g+J[i]*J[i]};}
  if(double(clock()-t0)/CLOCKS_PER_SEC>limit)break;
  trial++;auto load=[&](){mask=0;for(int i=0;i<n;i++){int id=nearest(P[i],A[i]);if(mask&bit(id))bad("shared mark");mask|=bit(id);loc[id]=P[i];ang[id]=A[i];bins[id].clear();for(int k=0;k<B;k++)if(ll(cut[k])*65536<=J[i]*G&&J[i]*G<=ll(cut[k+1])*65536)bins[id].push_back(k);}};
  searchMode=modes[trial%modes.size()];passThreshold=gen()%2?5500:3000;
  #ifdef VIEWS
  // masks of the three other views Q = R^-(a+1) P, plus unrelated decoys
  vector<bits> pre0;{Pt q[40];for(int i=0;i<n;i++)q[i]=P[i];for(int a=0;a<3;a++){bits w=0;for(int i=0;i<n;i++){q[i]={q[i].y,U-q[i].x};w|=bit(nearest(q[i],A[i]));}pre0.push_back(w);}}
  for(bits w:oldMasks)if(__builtin_popcountll(w)==n&&pre0.size()<9)pre0.push_back(w);oldMasks.insert(oldMasks.begin(),pre0[gen()%3]);if(oldMasks.size()>200)oldMasks.pop_back();
  shuffle(pre0.begin(),pre0.end(),gen);sort(pre0.begin(),pre0.end());pre0.erase(unique(pre0.begin(),pre0.end()),pre0.end());
  #endif
  load();
  #ifdef VIEWS
  quad::allowed=pre0;quad::init(-1);
  #endif
  for(int rep=0;rep<3;rep++){
   State st;for(int i=0;i<N;i++)st[i]=&initial[i];auto&s=space[0];s.start(st);
   #ifdef EXTRA
   memset(s.denied,0,sizeof(s.denied));s.nsplit=0;
   #endif
   if(!has(s))bad("initial table");
   if(rep){double sc=pow(10,3.5+2.3*(gen()%1000)/1000.);int near=gen()%12;
    each(i,mask){Tile&z=s.edit(i);each(k,z.live){int dd=99;for(int b:bins[i])dd=min(dd,abs(int(k)-b));if(dd>near)z.p[k].clear();}
     for(int ax:{0,1}){int c=ax?loc[i].y:loc[i].x;crop(z.p[0],2*ax,U);for(int k=0;k<B;k++){if(z.p[k].empty())continue;crop(z.p[k],2*ax,min<ll>(U,c+ll(sc*(gen()%1000)/500)));if(!z.p[k].empty())crop(z.p[k],2*ax+1,max<ll>(0,c-ll(sc*(gen()%1000)/500)));}}
     z.refresh();}
    if(!has(s))bad("window");}
   RULE("marks",marks(s),s) RULE("reduce",reduce(s,mask,rootRounds),s)
   paths++;go(rep==0?0:gen()%2?0:12+gen()%6==0?0:0);
   if(rep){ // jump into the deep-level rules with small windows
     static Layer keep;for(int i=0;i<N;i++){keep.storage[i]=*space[0].t[i];}
     int d0=14;auto&q=space[d0];State s2;for(int i=0;i<N;i++)s2[i]=&keep.storage[i];q.start(s2);
     #ifdef EXTRA
     memset(q.denied,0,sizeof(q.denied));q.nsplit=0;
     #endif
     #ifdef VIEWS
     for(int e=1;e<=d0;e++)for(int a=0;a<3;a++)quad::candidates[e][a]=quad::candidates[0][a];
     #endif
     paths++;go(d0);}
  }
 }
 cout<<"OK packings "<<trial<<", guided paths "<<paths<<", deepest "<<deepest<<", rule calls:";for(auto&[k,v]:used)cout<<" "<<k<<"="<<v<<";";cout<<endl;
}
