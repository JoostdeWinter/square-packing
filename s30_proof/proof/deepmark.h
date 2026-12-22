namespace markband {
int table[2][B][501];
// For offsets y up to 1/2, lower-bound (.5-c*y)/s over a bin.
void init(){
 for(int a:{0,1})for(int k=0;k<B;k++){
   auto l=frame(cut[k],G),r=frame(cut[k+1],G);
   if(a){swap(l.v.x,l.v.y);swap(r.v.x,r.v.y);swap(l,r);}
   for(int i=0;i<500;i++){
      int y=1000*i;
      int b=500000;
      if(ll(D)*l.v.x>=2LL*y*l.den&&ll(D)*r.v.x<=2LL*y*r.den){
         ll q=ll(500000)*500000-ll(y)*y;
         int low=0,high=500001;
         while(high-low>1){int m=(low+high)/2;if(ll(m)*m<=q)low=m;else high=m;}
         b=low;
      }else for(auto f:{l,r})if(f.v.y)b=int(min<ll>(b,(ll(D/2)*f.den-ll(y)*f.v.x)/f.v.y));
      table[a][k][i]=i?min(table[a][k][i-1],b):b;
   }
   table[a][k][500]=0;
 }
}
inline int radius(int k,int l,int r){
 int a=l/D,b=r/D,v=500000;
 for(int j=a;j<=b;j++){
    int p=min(500,(r-j*D+999)/1000);
    int q=min(500,((j+1)*D-l+999)/1000);
    v=min(v,max(table[0][k][p],table[1][k][q]));
 }
 return max(v,h[k]);
}
}
