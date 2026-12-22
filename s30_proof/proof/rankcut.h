namespace rankcut {
constexpr int W=414213;
ll calls=0,ended=0,trims=0;
struct Interval{int a=-1,b=U+1;};
using Pair=pair<int,int>;
// For each tile, all ranks are provably narrow if its coordinate belongs
// to the corresponding interval. Sort the other 29 endpoints by omitting it.
bool bounds(Layer&s,int ax,Interval banned[N][2]){
 Pair low[30],high[30];int n=0;
 each(i,mask){
    if(n>=30)throw runtime_error("rank population");
    auto q=s.t[i]->total;
    low[n]={lo(q,ax),int(i)};high[n]={hi(q,ax),int(i)};n++;
 }
 if(n!=30)throw runtime_error("rank population");
 sort(low,low+n);sort(high,high+n);
 int li[N],hi0[N];
 for(int j=0;j<n;j++){li[low[j].second]=j;hi0[high[j].second]=j;}
 bool narrow=true;
 for(int r=0;r<n;r+=5)if(high[r+4].first-low[r].first>W)narrow=false;
 if(narrow)return true;
 each(i,mask){
   auto l=[&](int j){return j<0?-1:low[j+(j>=li[i])].first;};
   auto h=[&](int j){return j>=29?U+1:high[j+(j>=hi0[i])].first;};
   auto&v=banned[i][ax];
   for(int r=0;r<n;r+=5){
      int a=h(r+3),b=h(r+4),c=l(r-1),d=l(r);
      if(a<d)throw runtime_error("rank order");
      if(a>d+W){v.a=U+1;break;}
      if(c<a-W)v.a=max(v.a,a-W);
      if(b>d+W)v.b=min(v.b,d+W);
   }
 }
 return false;
}
bool visit(Layer&s,bits&todo){
 ++calls;Interval box[N][2]{};
 bool u=bounds(s,0,box),v=bounds(s,1,box);
 if(u&&v){++ended;return true;}
 static Poly out;
 each(i,mask){
    auto x=box[i][0],y=box[i][1];
    if(x.a>=x.b||y.a>=y.b)continue;
    auto clear=[&](Box b){return b.x1<=x.a||b.x0>=x.b||b.y1<=y.a||b.y0>=y.b;};
    auto&t=*s.t[i];if(clear(t.total))continue;
    HP planes[]={{{1,0},x.b},{{-1,0},-x.a},{{0,1},y.b},{{0,-1},-y.a}};
    bool diff=false;
    each(k,t.live)if(!clear(t.bounds[k])){
       if(Ban::apply(t.p[k],out,planes,4)&&out!=t.p[k]){
         s.edit(i).p[k].swap(out);diff=true;++trims;
       }
    }
    if(diff){
      auto&a=*s.t[i];a.refresh();todo|=bit(i);
      if(!a.live){++ended;return true;}
    }
 }
 return false;
}
}
