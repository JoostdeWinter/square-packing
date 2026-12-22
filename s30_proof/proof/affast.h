namespace bends {
using signpath::sg; using signpath::slope; using signpath::lowSlope;
constexpr int K=9,M=2*K+1;
constexpr int knot[M]={-1000,-620,-400,-260,-160,-95,-48,-24,-8,0,8,24,48,95,160,260,400,620,1000};
constexpr ll limit=2000LL*U;
ll add[M][M],single[M],baseH[B][M];
int leftK[B],rightK[B],gridlo[1001],gridhi[1001];
ll attempts=0,ended=0,trimmed=0,pruned=0,rejected=0;
void setup(){
 for(int i=0;i<=1000;i++){
  gridlo[i]=upper_bound(knot,knot+M,i)-knot-1;
  gridhi[i]=lower_bound(knot,knot+M,i)-knot;
 }
 for(int k=0;k<B;k++){
   leftK[k]=sg[k]==3?0:sg[k]==2?2*K-gridhi[slope[k]]:gridlo[lowSlope[k]];
   rightK[k]=sg[k]==3?2*K:sg[k]==2?2*K-gridlo[lowSlope[k]]:gridhi[slope[k]];
 }
 for(int k=0;k<B;k++)for(int p=0;p<M;p++){
   int u=lowSlope[k],l=knot[leftK[k]],r=knot[rightK[k]],t=knot[p];
   // Min (1-z)/h, (1+z)/h over signed z. Rationalized downward.
   int cl=int(2000LL*D*(1000-r)/(2000000+r*r));
   int cr=int(2000LL*D*(1000+l)/(2000000+l*l));
   baseH[k][p]=1000LL*D+414LL*u*u+ll(cl)*max(0,l-t)+ll(cr)*max(0,t-r);
 }
 for(int i=0;i<M;i++){
   // Piecewise affine minorant of 2D F, in ticks times 1000.
   int z=abs(knot[i]);
   int a=i==K?0:abs(knot[i+(i<K?1:-1)]);
   single[i]=828LL*a*(2*z-a);
 }
 for(int i=0;i<M;i++)for(int j=0;j<M;j++){
   int u=knot[i],v=knot[j];
   add[i][j]=2000LL*D+ll(D)*abs(v-u)+(u*v<0?1000LL*u*v:min(single[i],single[j]));
 }
}
struct Range {int l,r;};
struct Reach {
 int parent,depth;
 ll h[M];
};
struct Solver{
 bits prior[2][N]{},forced[2][N]{},possible[2][N]{};
 Range span[2][N][N];
 Reach data[2][N];
 int Y[2][N],Z[2][N],E[N];
 int ax;
 Layer *view;
 Range options(int i,int j){
   Range w{2*K+1,-1};
   for(int k0:{i,j}){
     auto &a=*view->t[k0];
     each(k,a.live){
       auto p=k0==i?a.bounds[k]:view->t[i]->total;
       auto q=k0==j?a.bounds[k]:view->t[j]->total;
       int x=hi(q,ax)-lo(p,ax),l=lowSlope[k],u=slope[k];
       int s0=(sg[k]==2)^ax;
       for(int s=sg[k]==3?0:s0;s<=(sg[k]==3?1:s0);s++){
         int y=s?(hi(p,1-ax)-lo(q,1-ax)):(hi(q,1-ax)-lo(p,1-ax));
         ll z=1000LL*(x-D)+414LL*l*l; y-=828*l;
         if(z+ll(y)*(y>=0?u:l)<=0)continue;
         int b=l,c=u;
         if(z<0&&y>0)b=max(b,int(-z/y));
         if(z>0&&y<0)c=min(c,int(min(1000LL,z/(-y)+1)));
         int L=gridlo[b],R=gridhi[c];
         w.l=min(w.l,s?2*K-R:L);w.r=max(w.r,s?2*K-L:R);
       }
     }
   }
   return w;
 }
 bool init(){
   each(i,mask){
    auto &t=*view->t[i]; E[i]=0;
    for(int a:{0,1}){
     int l=U,r=0,u=0,v=0;
     each(j,mask&~bit(i)){
       auto&o=*view->t[j];
       if(o.l[1-a]>lo(t.total,1-a)||o.r[1-a]<hi(t.total,1-a)||o.l[1-a]>=o.r[1-a])continue;
       u+=hi(o.total,a)<lo(t.total,a);
       v+=lo(o.total,a)>hi(t.total,a);
     }
     each(k,t.live){
       int e=slope[k],f=(e*e+3)/4;
       l=min(l,lo(t.bounds[k],a)-f);r=max(r,hi(t.bounds[k],a)+f); E[i]=max(E[i],e);
     }
     Y[a][i]=max(gap+u*D+D/2,l); Z[a][i]=min(U-gap-v*D-D/2,r);
     if(Y[a][i]>Z[a][i])return true;
    }
   }
   each(i,mask)each(j,nearBy[i]&mask)if(i<j){
    Box a=view->t[i]->total,b=view->t[j]->total;
    if(max({b.x0-a.x1,a.x0-b.x1,b.y0-a.y1,a.y0-b.y1})>1600000)continue;
    int count=0;
    for(ax=0;ax<2;ax++)for(int t:{0,1}){
      int u=t?j:i,v=t?i:j;
      auto p=view->t[u]->total,q=view->t[v]->total;
      int X=hi(q,ax)-lo(p,ax);
      int y=max(hi(p,ax^1)-lo(q,ax^1),hi(q,ax^1)-lo(p,ax^1));
      if(1000LL*(X-D)+ll(max(E[u],E[v]))*y<=0)continue;
      auto g=span[ax][u][v]=options(u,v);
      if(g.r<g.l)continue;
      possible[ax][u]|=bit(v);count++;
    }
    if(!count)return true;
   }
   return false;
 }
 bool update(){
   for(int a:{0,1})each(i,mask){
     forced[a][i]=prior[a][i]=0;
   }
   for(int a:{0,1})each(i,mask)each(j,possible[a][i]){
     if((possible[a][j]&bit(i))||(possible[a^1][j]&bit(i))||(possible[a^1][i]&bit(j)))continue;
     // Keep a DAG by requiring a strict order on the centre intervals.
     if(hi(view->t[i]->total,a)>=lo(view->t[j]->total,a))continue;
     forced[a][i]|=bit(j);prior[a][j]|=bit(i);
   }
   return false;
 }
 void ray(int rev,int i){
   auto &t=data[rev][i];
   if(t.depth)return;
   t.parent=-1;t.depth=1;
   each(j,rev?forced[ax][i]:prior[ax][i]){
     ray(rev,j);
     if(t.depth<=data[rev][j].depth){t.depth=data[rev][j].depth+1;t.parent=j;}
   }
   int y0=rev?U-Z[1-ax][i]:Y[1-ax][i],y1=rev?U-Y[1-ax][i]:Z[1-ax][i];
   int j=t.parent;
   Range g=j<0?Range{K,K}:(rev?span[ax][i][j]:span[ax][j][i]);
   ll local[M];
   fill_n(t.h,M,INF);
   fill_n(local,M,INF);
   auto &tile=*view->t[i];int ymin=2*U,zmax=-U;
   each(k,tile.live){
     Box box=tile.bounds[k];
     int x=rev?U-hi(box,ax):lo(box,ax);
     int l=rev?U-hi(box,ax^1):lo(box,ax^1);
     int r=rev?U-lo(box,ax^1):hi(box,ax^1);
     int f=(slope[k]*slope[k]+3)/4;
     int y=max(y0,l-f), z=min(y1,r+f);ymin=min(ymin,y);zmax=max(zmax,z);
     for(int q=0;q<M;q++){
       int u=knot[q];
       local[q]=min(local[q],2000LL*x+ll(u)*(2*(u>=0?l:r)-U)+baseH[k][ax?2*K-q:q]);
     }
   }
   // The transition depends on a live bin only through y or z.
   // For fixed p,q, minimize before the loop using their exact extrema.
   for(int q=0;q<M;q++){
       int u=knot[q];
       for(int p=g.l;p<=g.r;p++){
          int d=u-knot[p];
          ll w=(j<0?2000LL*gap:data[rev][j].h[p])+add[p][q]+ll(d)*(2*(d>0?ymin:zmax)-U);
          t.h[q]=min(t.h[q],w);
       }
   }
   // Combining alternative lower functions one segment at a time.
   ll a0=t.h[K];
   t.h[K]=max(a0,local[K]);
   for(int d:{-1,1}){
     ll ap=a0;
     for(int q=K+d;q>=0&&q<M;q+=d){
       ll aq=t.h[q];
       t.h[q]=max(ap>=t.h[q-d]?aq:-INF,local[q-d]>=t.h[q-d]?local[q]:-INF);
       ap=aq;
     }
   }
 }
 bool axial(int rev,int i,bits&todo){
   int j=data[rev][i].parent;
   if(j<0)return false;
   int t=rev?-1:1;
   Range g=rev?span[ax][i][j]:span[ax][j][i];
   auto &a=*view->t[i];
   bool diff=false;
   for(bits copy=a.live;copy;copy&=copy-1){
     int k=__builtin_ctzll(copy);
     HP h[M];int len=0;
     Box bb=a.bounds[k];
     bool ready=false;
     for(int p=g.l;p<=g.r;p++){
       Pt n={t*2000,t*2*knot[p]};if(ax)swap(n.x,n.y);
       ll c=data[rev][j].h[p]+baseH[k][ax?2*K-p:p]+ll(t)*knot[p]*U-(rev?limit:0);
       if(dot(n,Pt{n.x>0?bb.x0:bb.x1,n.y>0?bb.y0:bb.y1})>=c){ready=true;break;}
       if(dot(n,Pt{n.x>0?bb.x1:bb.x0,n.y>0?bb.y1:bb.y0})>=c)h[len++]={n,c};
     }
     if(ready)continue;
     Poly out;
     if(!len){view->edit(i).p[k].clear();diff=true;pruned++;}
     else if(Ban::apply(a.p[k],out,h,len)&&out!=a.p[k]){
        view->edit(i).p[k].swap(out);diff=true;trimmed++;
     }
   }
   if(diff){
     auto &u=*view->t[i];u.refresh();todo|=bit(i);
     if(!u.live)return true;
   }
   return false;
 }
 bool cropBins(int i,bits&todo){
   int a=data[0][i].parent,b=data[1][i].parent;
   Range p0=a<0?Range{K,K}:span[ax][a][i],q0=b<0?Range{K,K}:span[ax][i][b];
   int e=max(abs(knot[p0.l]),max(abs(knot[p0.r]),max(abs(knot[q0.l]),abs(knot[q0.r]))));
   auto &t=*view->t[i];
   bool diff=false;
   each(k,t.live){
    auto z=t.bounds[k];
    int l0=lo(z,1-ax),r0=hi(z,1-ax),l=U+1,r=-1;
    int kl=ax?2*K-rightK[k]:leftK[k],kr=ax?2*K-leftK[k]:rightK[k];
    int f=(slope[k]*slope[k]+3)/4,be=max(e,slope[k]);
    int c=be>620?0:signpath::rate[be];
    for(int p=p0.l;p<=p0.r;p++)for(int q=q0.l;q<=q0.r;q++){
      ll w=(a<0?2000LL*gap:data[0][a].h[p])+(b<0?2000LL*gap:data[1][b].h[q])+add[p][q]-limit;
      int d=knot[q]-knot[p];
      int d0=max(0,max(knot[kl]-max(knot[q],knot[p]),min(knot[q],knot[p])-knot[kr]));
      w+=ll(c)*d0;
      if(d==0){
        if(w<0){l=l0;r=r0;goto stop;}
      }else if(d>0){
        if(w+ll(d)*(2*max(l0-f,Y[1-ax][i])-U)>=0)continue;
        l=l0;
        r=max(r,int(min<ll>(r0, (ll(d)*(U+2*f)-w)/(2*d)+1)));
      }else{
        if(w+ll(d)*(2*min(r0+f,Z[1-ax][i])-U)>=0)continue;
        r=r0;
        l=min(l,int(max<ll>(l0, (w-ll(d)*(U-2*f))/(-2*d)-1)));
      }
      if(l<=l0&&r>=r0)goto stop;
    }
    stop:
    if(l>r){view->edit(i).p[k].clear();diff=true;pruned++;}
    else{
      if(l>l0){crop(view->edit(i).p[k],2*(1-ax)+1,l);diff=true;trimmed++;}
      if(r<r0){crop(view->edit(i).p[k],2*(1-ax),r);diff=true;trimmed++;}
    }
   }
   if(diff){
     auto &u=*view->t[i];u.refresh();todo|=bit(i);
     if(!u.live)return true;
   }
   return false;
 }
 bool check(Layer &s,bits&todo){
   ++attempts;
   view=&s;if(init())return true;
   for(int pass=0;pass<5;pass++){
    update();bool diff=false;
    for(ax=0;ax<2;ax++){
      for(int rev:{0,1}){
        each(i,mask)data[rev][i].depth=0;
        each(i,mask)ray(rev,i);
      }
      each(i,mask)each(j,possible[ax][i]){
        
        auto g=span[ax][i][j];
        bool ok=false;
        for(int p=g.l;p<=g.r;p++)if(data[0][i].h[p]+data[1][j].h[p]<limit){ok=true;break;}
        if(!ok){
          if(!((possible[ax][j]&bit(i))||(possible[ax^1][j]&bit(i))||(possible[ax^1][i]&bit(j))))return true;
          possible[ax][i]^=bit(j);rejected++;diff=true;
        }
      }
      each(i,mask){
        if(axial(0,i,todo)||axial(1,i,todo))return true;
        if(data[0][i].depth+data[1][i].depth<6)continue;
        if(cropBins(i,todo))return true;
      }
    }
    if(!diff)break;
   }
   return false;
 }
};
}
