// Soundness test for the S31-Chords update functions on real packings.
// Random sets of pairwise disjoint closed unit squares inside the open 6 x 6 container are built,
// pushed into near contact, and assigned to their nearest marks. The production functions
// (initial polygons, pair exclusion, five-chord sweep, line cuts, coordinate cuts) must never
// remove the true centre of a square from the polygon of its true orientation bin, and must
// never close such a state.
#define main case_entry
#include "check.cc"
#undef main
#include <random>
typedef long double ld;
struct Sq{ll x,y;double t;};
static void fr(double t,ld&ux,ld&uy){ld T=t;ux=(1-T*T)/(1+T*T);uy=2*T/(1+T*T);}
static ld supp(const Sq&s,ld nx,ld ny){ld ux,uy;fr(s.t,ux,uy);return 0.5L*(fabsl(nx*ux+ny*uy)+fabsl(-nx*uy+ny*ux));}
static ld gap(const Sq&a,const Sq&b){
 ld dx=(b.x-a.x)/1e6L,dy=(b.y-a.y)/1e6L,best=-1e9L;
 for(const Sq*s:{&a,&b}){
  ld ux,uy;fr(s->t,ux,uy);ld ax[2][2]={{ux,uy},{-uy,ux}};
  for(auto&n:ax)best=max(best,fabsl(dx*n[0]+dy*n[1])-supp(a,n[0],n[1])-supp(b,n[0],n[1]));
 }
 return best;
}
static bool inBox(const Sq&s,ld m){
 ld hx=supp(s,1,0),hy=supp(s,0,1),x=s.x/1e6L,y=s.y/1e6L;
 return x-hx>=m&&x+hx<=6-m&&y-hy>=m&&y+hy<=6-m;
}
static const ld MARGIN=2e-6L;
static bool ok(const vector<Sq>&c,size_t i,const Sq&s){
 if(!(s.t>=0&&s.t<1)||!inBox(s,MARGIN))return false;
 for(size_t j=0;j<c.size();j++)if(j!=i&&gap(s,c[j])<MARGIN)return false;
 return true;
}
static bool inPoly(const Poly&p,Pt x){
 if(p.empty())return false;
 auto b=bbox(p);if(x.x<b.x0||x.x>b.x1||x.y<b.y0||x.y>b.y1)return false;
 for(size_t j=0;j<p.size();j++){Pt a=p[j],v=p[(j+1)%p.size()];if(det(v-a,x-a)<0)return false;}
 return true;
}
int main(int argc,char**argv){
 init();
 int trials=argc>1?atoi(argv[1]):100;unsigned seed=argc>2?atoi(argv[2]):1;
 mt19937_64 rng(seed);
 auto uni=[&](double a,double b){return uniform_real_distribution<double>(a,b)(rng);};
 auto pick=[&](int n){return int(rng()%n);};
 ll bad=0,states=0,contained=0,tiles=0,skipped=0,near10=0,near100=0,cuts=0,cover=0;
 ll type[4]={};
 const int thresholds[]={0,3000,6000};
 const int modes[]={0,3733,3589,1024,2048|1024|8,16|256|512};
 for(int tr=0;tr<trials;tr++){
  vector<Sq> c;int kind=tr%4;
  if(kind==0){ // 4 x 4 grid, any orientation
   for(int i=0;i<4;i++)for(int j=0;j<4;j++)
    c.push_back({ll(750000+1500000*i+uni(-20000,20000)),ll(750000+1500000*j+uni(-20000,20000)),uni(0,1)});
  }else if(kind==1){ // random sequential placement, any orientation
   for(int a=0;a<6000&&c.size()<22;a++){Sq s{ll(uni(500000,5500000)),ll(uni(500000,5500000)),uni(0,1)};if(ok(c,c.size(),s))c.push_back(s);}
  }else{ // 5 x 5 grid, nearly axial; kind 3 drops some squares
   for(int i=0;i<5;i++)for(int j=0;j<5;j++){
    if(kind==3&&pick(4)==0)continue;
    double t=uni(0,0.04);if(pick(2))t=1-uni(1e-9,0.04);
    c.push_back({600000+1200000LL*i,600000+1200000LL*j,t});
   }
  }
  bool fine=true;for(size_t i=0;i<c.size();i++)fine&=ok(c,i,c[i]);
  if(!fine||c.size()<6){skipped++;continue;}
  // push squares into near contact
  for(int it=0;it<40*int(c.size());it++){
   size_t i=pick(c.size());Sq s=c[i];
   if(pick(10)<7){
    double phi=uni(0,6.283185307179586),L=uni(0.01,0.6)*1e6;
    double lo=0,hi=L;
    auto at=[&](double z){Sq q=s;q.x=llround(s.x+z*cos(phi));q.y=llround(s.y+z*sin(phi));return q;};
    if(ok(c,i,at(L)))lo=L;
    else for(int b=0;b<40;b++){double m=(lo+hi)/2;if(ok(c,i,at(m)))lo=m;else hi=m;}
    c[i]=at(lo);
   }else{
    double dt=uni(-0.08,0.08),lo=0,hi=1;
    auto at=[&](double z){Sq q=s;q.t=s.t+z*dt;return q;};
    if(ok(c,i,at(1)))lo=1;
    else for(int b=0;b<40;b++){double m=(lo+hi)/2;if(ok(c,i,at(m)))lo=m;else hi=m;}
    c[i]=at(lo);
   }
  }
  fine=true;for(size_t i=0;i<c.size();i++)fine&=ok(c,i,c[i]);
  if(!fine){skipped++;continue;}
  // nearest mark in the maximum norm of the square's own frame
  mask=0;Sq act[N];bool clear=true;
  for(auto&s:c){
   ld ux,uy;fr(s.t,ux,uy);ld best=1e9,second=1e9;int id=-1;
   for(int j=0;j<N;j++){
    ld dx=(mark[j].x-s.x)/1e6L,dy=(mark[j].y-s.y)/1e6L,d=max(fabsl(dx*ux+dy*uy),fabsl(-dx*uy+dy*ux));
    if(d<best){second=best;best=d;id=j;}else if(d<second)second=d;
   }
   if(best>0.5L+1e-9L){cover++;clear=false;break;}
   if(best>0.5L-1e-7L||second-best<1e-7L||(mask&bit(id))){clear=false;break;}
   mask|=bit(id);act[id]=s;
  }
  if(!clear){skipped++;continue;}
  for(size_t i=0;i<c.size();i++)for(size_t j=i+1;j<c.size();j++){ld g=gap(c[i],c[j]);near10+=g<1e-5L;near100+=g<1e-4L;}
  type[kind]++;
  searchMode=modes[pick(6)];passThreshold=thresholds[pick(3)];rounds=3+pick(4);rootRounds=12;
  State base;for(int i=0;i<N;i++)base[i]=initial+i;
  auto&s=space[0];s.start(base);
  auto test=[&](const char*stage){
   states++;
   each(j,mask){
    int k=min(B-1,int(act[j].t*B));tiles++;
    if(inPoly(s.t[j]->p[k],{int(act[j].x),int(act[j].y)}))contained++;
    else{bad++;if(bad<=10)printf("VIOLATION trial %d seed %u stage %s tile %d bin %d centre %lld %lld t %.9f\n",tr,seed,stage,int(j),k,act[j].x,act[j].y,act[j].t);}
   }
  };
  auto closed=[&](const char*stage){bad++;if(bad<=10)printf("VIOLATION trial %d seed %u: feasible state closed at %s\n",tr,seed,stage);};
  test("initial");
  if(reduce(s,mask,12)){closed("root");continue;}
  test("root");
  bool dead=false;
  for(int r=0;r<6&&!dead;r++){
   int ax=pick(2);bits dirty=0;
   int who;{vector<int> ids;each(j,mask)ids.push_back(j);who=ids[pick(ids.size())];}
   int v=int((ax?act[who].y:act[who].x)+uni(-700000,700000));v=max(1,min(U-1,v));
   each(j,mask){
    if(pick(3)==0)continue;
    int k=min(B-1,int(act[j].t*B));ll coord=ax?act[j].y:act[j].x;
    int side=(coord<=v-h[k]+1)?-1:(coord>=v+h[k]-1)?1:0;
    if(bandCut(s,j,ax,v,side))dirty|=bit(j);
    cuts++;
    if(!s.t[j]->live){closed("line cut");dead=true;break;}
   }
   if(dead)break;
   if(reduce(s,dirty,rounds)){closed("after line cut");break;}
   test("line cut");
   // one coordinate cut on a random tile, on the true side
   {vector<int> ids;each(j,mask)ids.push_back(j);int i=ids[pick(ids.size())];int a=2*pick(2);
    auto tot=s.t[i]->total;int lo=a?tot.y0:tot.x0,hi=a?tot.y1:tot.x1;int w=lo+int(uni(0,1)*(hi-lo));
    ll coord=a?act[i].y:act[i].x;int b=coord<=w?0:1;
    s.cut({i,a,w},b);cuts++;
    if(!s.t[i]->live){closed("coordinate cut");break;}
    if(reduce(s,bit(i),rounds)){closed("after coordinate cut");break;}
    test("coordinate cut");
   }
  }
 }
 printf("seed %u: packings %lld %lld %lld %lld (skipped %lld), states %lld, tile checks %lld, contained %lld, cuts %lld\n",seed,type[0],type[1],type[2],type[3],skipped,states,tiles,contained,cuts);
 printf("pairs with gap below 1e-5: %lld, below 1e-4: %lld. polygon updates %lld, five-chord trims %lld, cover misses %lld\n",near10,near100,changes,shavings,cover);
 printf("%s %lld violations\n",bad?"FAIL":"PASS",bad);
 return bad?1:0;
}
