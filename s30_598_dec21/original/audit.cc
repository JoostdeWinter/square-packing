// Additional differential tests for the 30-square checker. MIT, see SOURCES.md.
// Compile this in the extracted directory, where check.cc is the search kernel.
#define main case_entry
#include "check.cc"
#undef main

void insist(bool ok,const char* why){if(!ok)throw runtime_error(why);}

// Sample angle values with denominator 4096. Check supports by direct products,
// without calling the endpoint or diagonal minimum or maximum functions.
void angular(){
 ll frames=0,normals=0,shifts=0;
 for(int k=0;k<B;k++){
  for(int j=16*cut[k];j<=16*cut[k+1];j++){
   ll x=4096LL*4096-ll(j)*j,y=8192LL*j,d=4096LL*4096+ll(j)*j;
   ll w=x+y,c=max(x,y),s=min(x,y);
   insist(wide(2)*radiusMin[k]*d<=wide(D)*w,"wall radius");
   insist(wide(2)*slabs::rad[k]*d>=wide(D)*w,"outer radius");
   insist(wide(2)*h[k]*d*d<=wide(D)*(d*d+w*d-w*w),"chord depth");
   for(int a:{0,1,12345,200000,499999,500000}){
    int r=reach(k,a);
    insist(wide(2)*r*d<=wide(D)*w && wide(2)*r*c<=wide(D)*d+wide(2)*s*a,"reach");
    shifts++;
   }
   for(int n=0;n<R;n++){
    Pt e=norm[n];
    ll p=x*e.x+y*e.y,q=x*e.y-y*e.x;
    insist(wide(2)*lam[k][n]*d<=wide(D)*(abs(p)+abs(q)),"support");
    normals++;
   }
   frames++;
  }
 }
 cout<<"Angle and endpoint checks "<<frames<<", supports "<<normals<<", reach bounds "<<shifts<<"\n";
}

// Construct the complete list from the rule for one ordered pair of bins.
// For a source with several bins, intersect their forbidden regions. The
// direct list has no redundant-plane filtering or vector prefilter.
void compare_removal(){
 ll n=0,ncut=0,ngone=0;
 for(int j=0;j<N;j++)for(int scenario=0;scenario<3;scenario++){
  Tile s=initial[j];
  if(scenario==2){
   for(int l=0;l<B;l++)s.p[l].clear();
   s.p[0]={mark[j]};s.refresh();
  }else if(scenario==1) {
   for(int l=0;l<B;l++)if(((l*13+j*3)%11)>=4)s.p[l].clear();
   s.refresh();
  }
  insist(s.live,"test source");
  ll m[B][R];
  each(l,s.live)for(int r=0;r<R;r++){
   m[l][r]=INF;
   for(Pt v:s.p[l])m[l][r]=min(m[l][r],dot(norm[r],v));
  }
  arcs.start(s);arcs.coarse();
  for(int k=0;k<B;k++){
   ll rhs[R];fill_n(rhs,R,INF);
   each(l,s.live)for(int a=0;a<4;a++)for(int e=0;e<2;e++){
    int u=(l+a*B+e)%R,v=(k+a*B+e)%R;
    rhs[u]=min(rhs[u],m[l][u]+mid[l][e]+lam[k][u]);
    rhs[v]=min(rhs[v],m[l][v]+mid[k][e]+lam[l][v]);
    if(int(l)==k)rhs[u]=min(rhs[u],m[l][u]+2*mid[k][e]);
   }
   HP f[R];int nf=0;
   for(int r=0;r<R;r++)if(rhs[r]<INF)f[nf++]={norm[r],rhs[r]};
   insist(nf>=8,"empty reference list");
   arcs.make(k);
   auto&op=arcs.bans[k];
   for(int i=0;i<N;i++)if(i!=j||scenario==2){
    const Poly &p=initial[i].p[k];
    if(p.empty())continue;
    Box b=bbox(p);
    Poly a,z;
    bool ref=Ban::apply(p,a,f,nf);
    bool fast=op.possible(b)&&op.remove(p,z,b);
    insist(ref==fast && (!ref||a==z),"optimized clipping disagrees");
    n++;ncut+=ref;ngone+=ref&&a.empty();
   }
  }
 }

 cout<<"Direct vs optimized clipping "<<n<<", changed "<<ncut<<", emptied "<<ngone<<"\n";
 insist(ncut>0 && ngone>0 && ncut<n,"trivial tests");
}

void slabs_and_walls(){
 // Three centres on a common line. The first two unit chords force a
 // rectangle close to x=1.6. A fourth tile at x=1.6 and disjoint from
 // that common band must be left alone. Test all four directions.
 for(int axis=0;axis<2;axis++)for(int rev=0;rev<2;rev++){
  auto pt=[&](int a,int b){if(rev)a=U-a;return axis?Pt{b,a}:Pt{a,b};};
  Tile a[4]; State q{};
  mask=15;
  for(int i=0;i<4;i++){
   a[i].p[0]={pt(i==0?550000:i==1?1600000:i==2?2700000:1600000,i<3?1400000:2900000)};
   a[i].refresh();q[i]=a+i;
  }
  Layer s{};s.start(q);bits work=0;
  insist(!armPass(s,work)&&!slabs::sweep(s,axis,rev,work),"feasible strip");
  for(int i=0;i<4;i++)insist(s.t[i]->p[0]==a[i].p[0],"feasible centre changed");
  // Move tile 4 into the rectangle, but don't include it in the band
  // group. The forced-group test acts on this deliberately impossible state.
  auto &bad=s.edit(3);bad.p[0]={pt(1620000,1400000)};bad.refresh();
  Box box;
  auto l=pt(1570000,1300000),r=pt(2000000,1500000);
  box={min(l.x,r.x),max(l.x,r.x),min(l.y,r.y),max(l.y,r.y)};
  insist(slabs::draw(s,3,box,work),"missed occupied rectangle");
  s.start(q);work=0;
  auto &t=s.edit(2);
  t.p[0]={pt(2250000,1400000),pt(2800000,1400000)};t.refresh();
  insist(!armPass(s,work)&&s.t[2]->live,"lost feasible wall interval");
  int edge=rev?U-hi(s.t[2]->total,axis):lo(s.t[2]->total,axis);
  insist(edge==2*D+gap+D/2,"wall cut position");
 }
 cout<<"Occupied rectangle and wall controls in four directions\n";
}
int main(){
 cout<<unitbuf;
 gap=10000;
 init();armInit();slabs::init();
 angular();compare_removal();slabs_and_walls();
 cout<<"PASS additional checks on mesh "<<B<<"\n";
}
