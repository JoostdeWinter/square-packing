namespace markband {
struct Form {Pt v;ll value;};
Form shape[B][4];
ll calls=0,hits=0,trims=0,ended=0;
void prep(){
 for(int k=0;k<B;k++){
   auto l=frame(cut[k],G),r=frame(cut[k+1],G);
   auto v=frame(cut[k]+cut[k+1],2*G).v;
   auto sup=[&](Frame a){
     ll z=abs(dot(v,a.v))+abs(det(v,a.v));
     return (z*(D/2)+a.den-1)/a.den;
   };
   ll w=max(sup(l),sup(r));
   for(int a=0;a<4;a++){
     shape[k][a]={v,w};
     v={-v.y,v.x};
   }
 }
}
bool must(Layer&s,int i,int ax,int left,int right,int y,bits&todo){
 auto&t=*s.t[i];bool diff=false;
 static Poly out;
 each(k,t.live){
   auto p=t.bounds[k];
   if(hi(p,ax^1)+slabs::rad[k]<y||lo(p,ax^1)-slabs::rad[k]>y){
     s.edit(i).p[k].clear();diff=true;continue;
   }
   for(auto z:shape[k]){
     Pt v=z.v;
     int u=(ax?v.y:v.x)>0?right:left;
     Pt w=ax?Pt{y,u}:Pt{u,y};
     ll c=dot(v,w)-z.value;
     if(dot(v,{v.x>=0?p.x0:p.x1,v.y>=0?p.y0:p.y1})>=c)continue;
     auto&f=s.t[i]->p[k]; HP plane={v,c};
     if(Ban::apply(f,out,&plane,1)&&out!=f){
       s.edit(i).p[k].swap(out);diff=true;
       if(s.t[i]->p[k].empty())break;
     }
   }
 }
 if(diff){
   ++trims;auto&r=*s.t[i];r.refresh();todo|=bit(i);
   if(!r.live)return true;
 }
 return false;
}
struct Interval{int l=U,r=0;};
bool hall(Layer&s,int ax,bits&todo){
 ++calls;bits eligible=0,labels[N]{},before[N]{},after[N]{};
 Interval use[N][6];int L[N],R[N];
 each(i,mask){
    auto&t=*s.t[i];
    int l=L[i]=t.lm[ax],r=R[i]=t.rm[ax];
    if(l>=r)continue;
    int a=U,b=0;
    each(k,t.live){
      auto q=t.bounds[k];
      a=min(a,lo(q,1-ax)-slabs::rad[k]);b=max(b,hi(q,1-ax)+slabs::rad[k]);
    }
    for(int j=1;j<=5;j++)if(a<=j*D&&b>=j*D)labels[i]|=bit(j);
    if(!labels[i])return true;
    each(j,eligible){
      auto p=t.total,q=s.t[j]->total;
      if(hi(p,1-ax)<=lo(q,1-ax)){before[j]|=bit(i);after[i]|=bit(j);}
      if(hi(q,1-ax)<=lo(p,1-ax)){before[i]|=bit(j);after[j]|=bit(i);}
    }
    eligible|=bit(i);
 }
 each(i,eligible){
   bits around=0;
   each(j,eligible&~bit(i))if(L[j]<=L[i]&&R[j]>L[i]&&(L[j]<L[i]||j<i))around|=bit(j);
   if(__builtin_popcountll(around)>=5)return true;
   for(bits sub=around;sub;sub=(sub-1)&around){
     bits group=sub|bit(i),marks=labels[i];int l=L[i],r=R[i];
     each(j,sub){marks|=labels[j];r=min(r,R[j]);}
     int size=__builtin_popcountll(group),len=__builtin_popcountll(marks);
     if(len<size)return true;
     if(len>size)continue;
     ++hits;
     bits unsettled=marks;
     each(j,group){
        int a=__builtin_popcountll(before[j]&group),b=__builtin_popcountll(after[j]&group);
        bits poss=0;int t=0;
        each(w,marks){
          if(t>=a&&t<size-b)poss|=bit(w);++t;
        }
        poss&=labels[j];if(!poss)return true;
        if(poss&(poss-1))continue;
        int q=__builtin_ctzll(poss);unsettled&=~poss;
        auto&xy=use[j][q];xy.l=min(xy.l,l);xy.r=max(xy.r,r);
     }
     each(j,unsettled){
       int z=int(j)*D;
       if(slabs::draw(s,group,ax?Box{z,z,l,r}:Box{l,r,z,z},todo))return true;
     }
   }
 }
 each(i,eligible){
    for(int j=1;j<=5;j++){
      auto [l,r]=use[i][j];if(l>=r)continue;
      int z=j*D;
      if(must(s,i,ax,l,r,z,todo))return true;
      if(slabs::draw(s,bit(i),ax?Box{z,z,l,r}:Box{l,r,z,z},todo))return true;
    }
 }
 return false;
}
}
