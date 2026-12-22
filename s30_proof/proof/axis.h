namespace axischoice {
// Keep both endpoints of any bin that can contain a side normal with a larger
// component along axis a. Rotation in every bin spans less than pi/4.
bool keep[2][R];
long long branches=0,trims=0,now=0;
void init(){
 for(int d=0;d<R;d++)for(int a:{0,1}){
    for(int w:{d,(d+1)%R,(d+R-1)%R}){
      int x=abs(norm[w].x),y=abs(norm[w].y);
      if(a?y>=x:x>=y)keep[a][d]=true;
    }
 }
}
bool trim(Layer&s,int j,int i,int axis,bits&todo){
 const Tile&u=*s.t[j];
 auto&t=*s.t[i];
 auto&ar=tables[j];
 if(!u.id||ar.stamp!=u.id){ar.start(u);ar.coarse();}
 bool changed=false;
 static Poly out;
 ++trims;
 each(k,t.live){
  HP planes[R];int m=0;
  auto bb=t.bounds[k];
  auto tryray=[&](int d,ll c){
   if(!keep[axis][d])return true;
   Pt n=norm[d];
   if(dot(n,{n.x>=0?bb.x0:bb.x1,n.y>=0?bb.y0:bb.y1})>=c)return false;
   if(dot(n,{n.x>=0?bb.x1:bb.x0,n.y>=0?bb.y1:bb.y0})>=c)
    planes[m++]={n,c};
   return true;
  };
  auto collect=[&](){
   for(int a=0;a<8;a++){
    int d=(k+(a&1)+(a/2)*B)%R;
    ll c=min(ar.T[d]+lam[k][d],ar.A[d]+mid[k][a&1]);
    if(ar.live&bit(k))c=min(c,ar.C[k][a]);
    if(!tryray(d,c))return false;
   }
   for(int a=0;a<4;a++)each(d0,ar.sourceDir&~(bit(k)|bit((k+1)%B))){
     int d=a*B+d0;
     if(!tryray(d,ar.T[d]+lam[k][d]))return false;
   }
   return true;
  };
  if(!collect())continue;
  if(!m){s.edit(i).p[k].clear();changed=true;}
  else if(Ban::apply(t.p[k],out,planes,m)&&out!=t.p[k]){
    s.edit(i).p[k].swap(out);changed=true;
  }
 }
 if(changed){
  auto&c=*s.t[i];c.refresh();todo|=bit(i);
  if(!c.live)return true;
 }
 return false;
}
}
