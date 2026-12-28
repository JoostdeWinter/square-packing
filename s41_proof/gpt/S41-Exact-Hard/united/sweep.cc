#define main initialMain
#include "../joint.cc"
#undef main
int label[45];
int cfg(const char*x,int v){return getenv(x)?atoi(getenv(x)):v;}
int iters=cfg("ITERS",1800);
double width(Board&s){
 double w=0;for(int j=0;j<41;j++){auto&o=s[label[j]];w+=(o.hx-o.lx+o.hy-o.ly)/ONE;}return w;
}
bool merge(U S,Board&s,const vector<Board>&kids){
 if(kids.empty())return false;
 if(kids.size()==1){s=kids.front();return true;}
 require(kids.size()<=8,"too many children");
 for(U u=S;u;u&=u-1){
  int i=__builtin_ctzll(u);
  Sq&o=s[i];D a=total(o);
  const Zone*Z[K][8];int count[K]={};
  for(auto&kid:kids){
   bool seen[K]={}; for(auto&z:kid[i].z){
    require(!seen[z.bin],"nonunique bin");seen[z.bin]=true;
    Z[z.bin][count[z.bin]++]=&z;
   }
  }
  auto&v=o.z.mut();int m=0;
  for(Zone&z:v){
   int k=z.bin;if(!count[k])continue;
   D x[160],y[160];int n=0;
   bool same=false;
   for(int j=0;j<count[k];j++){
    auto&p=*Z[k][j];require(z.partner==p.partner,"partner");
    if(p.ar>=z.ar*.99999){same=true;break;}
    for(int t=0;t<p.n;t++){x[n]=p.x[t];y[n++]=p.y[t];}
   }
   if(!same&&rebuild(z,x,y,n,1e-5))z.fresh=1;
   v[m++]=z;
  }
  v.resize(m);if(!m)return false;
  o.news+=(a-total(o))/a;box(o);
 }
 return prop(S,s,iters);
}
vector<Board> divide(U S,const Board&s,int j,int axis,int parts){
 int i=label[j];
 auto&z=s[i].z;
 vector<Board> kids;
 if(axis==4){
  bool seen[K]={};for(auto&a:z)seen[a.bin]=true;
  int off=0,gap=0,n=0;
  for(int r=0;r<2*K;r++){if(seen[r%K])n=0;else {n++;if(n>gap){gap=n;off=(r+1)%K;}}}
  if(gap==K-1){kids.push_back(s);return kids;}
  for(int c=0;c<parts;c++){
   Board t=s;
   Sq&q=t[i];auto&v=q.z.mut();
   v.erase(remove_if(v.begin(),v.end(),[&](Zone&a){return ((a.bin+K-off)%K)*parts/(K-gap)!=c;}),v.end());
   if(v.empty())continue;
   box(q);q.news=1;
   if(prop(S,t,iters))kids.push_back(move(t));
  }
 }else{
  D a=INF,b=-INF;
  for(auto&r:z)for(int m=0;m<r.n;m++){D x=AX[axis]*r.x[m]+AY[axis]*r.y[m];a=min(a,x);b=max(b,x);}
  for(int c=0;c<parts;c++){
   Board t=s;
   if(c&&!part({i,axis,llround(a+c*(b-a)/parts)},0,t))continue;
   if(c+1<parts&&!part({i,axis,llround(a+(c+1)*(b-a)/parts)},1,t))continue;
   if(prop(S,t,iters))kids.push_back(move(t));
  }
 }
 return kids;
}
constexpr U S=(1ull<<41)-1;
bool loadall(string name,Board&s){
 s=makeBoard(0);
 FILE*f=fopen((name+".remain").c_str(),"rb");require(f!=nullptr,"open");
 int x[4];bool seen[41][K]={};
 while(fread(x,4,4,f)==4){
  Zone z{};int i=x[0];z.bin=x[1];z.n=x[2];z.partner=i;
  require(i>=0&&i<41&&z.bin>=0&&z.bin<K&&z.n<=VM&&z.n>=3&&!seen[i][z.bin],"input");
  seen[i][z.bin]=true;
  require(fread(z.x,4,z.n,f)==z.n&&fread(z.y,4,z.n,f)==z.n,"read");
  z.ar=area(z.x,z.y,z.n);require(z.ar>0,"order");z.live=z.fresh=0;
  D w=max(WALLK[z.bin],WALLK[z.bin+1]);
  bool keep=true;
  for(int j=0;j<4;j++){
   Rule r{};fill(r.t,r.t+8,INF);rot4(j,1,0,r.dx[0],r.dy[0]);r.t[0]=-w;
   bool dn=false;if(cut8(z,r,0,dn)==2){keep=false;break;}
  }
  if(keep)s[i].z.mut().push_back(z);
 }
 fclose(f);for(int i=0;i<41;i++){if(s[i].z.empty())return false;box(s[i]);}return true;
}
bool sweep(Board&s){
 bool ok=prop(S,s,4500);
 int batch=cfg("BATCH",3),loops=cfg("LOOPS",1);
 require(batch>=2&&batch<=8,"batch");
 const char*L=getenv("PIVOT");
 if(!L)L="30 29 27 31 39 34 35 38 36 26 37 40 33 32 28 24 22 14 8 25 18 5 4 9 6";
 if(ok)printf("Initial %.6f CPU %.3f\n",width(s),stamp());
 for(int l=0;l<loops&&ok;l++){
  istringstream input(L);int val;double start=width(s);
  while(input>>val){
   int j=val%100,axis=val<100?4:val/100-1;
   require(j>=0&&j<41&&axis>=0&&axis<5,"pivot");
   auto kids=divide(S,s,j,axis,batch);
   double a=width(s);
   ok=merge(S,s,kids);
   if(!ok){printf("CLOSED at %d CPU %.3f\n",val,stamp());break;}
   if(width(s)<a*.992||cfg("SHOW",0))printf("%d %d %d %.4f -> %.4f CPU %.3f\n",l,val,(int)kids.size(),a,width(s),stamp());
  }
  if(ok)printf("sweep %d %.6f -> %.6f CPU %.3f\n",l,start,width(s),stamp());
  if(ok&&width(s)>start*.999)break;
 }
 return ok;
}
int main(int argc,char**argv){
 setvbuf(stdout,nullptr,_IONBF,0);
 require(setup("m41.txt",6.9267,.4944),"setup");
 for(int k=0;k<=K;k++)WALLK[k]+=cfg("HALF",13853387)-WALL;
 for(int i=0;i<41;i++){
  label[i]=i;NEAR[i].clear();for(int j=0;j<41;j++)if(j!=i)NEAR[i].push_back(j);
 }
 ACC=.0001;MINNEWS=.001;TOL=.0003;
 for(int i=1;i<argc;i++){
  string x=argv[i];Board s;
  bool ok=loadall(x,s)&&sweep(s);
  if(ok)second::save(S,s,"surv"+to_string(i));
  printf("%s %s %.3f\n",x.c_str(),ok?"remains":"closed",stamp());
 }
}
